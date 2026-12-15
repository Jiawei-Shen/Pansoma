"""Class probabilities of a trained PansomaNetV2 for every tensor of merged tensor sets, and the test metrics.

    cd machine_learning
    python -m pansoma_net_v2.predict --checkpoint <run>/best.pth --tensors <set> [...] --output <dir> --chroms chr1

Writes, per <sample>.<set>.<KIND>:
- .predictions.ndjson.gz: one JSON record per tensor of the chromosomes, in index order: chrom, candidate_id,
  label (the truth label), test_label (the label the test scores, null when not in the test), in_test, reason,
  off_reference (the node is off the GRCh38 path), truth_ids (the somatic truth alleles a tensor labelled 1
  stands for: representative or partial match), p_non, p_somatic, p_germline, pred (with the somatic
  threshold: the checkpoint's, or --threshold).
- .metrics.json: metrics.report over the test tensors. These are the tensors labelled 0/1/2 inside the
  confident region, and the off-reference tensors without a truth match (as non: test-time calling meets them
  inside the BED). Tensors outside the BED (labels 1 and 2 included), below the AF floors, or without a GRCh38
  position are left out, since calling drops them without truth.
  Also `truth`: metrics.truth_report against the somatic truth VCF (the set's somatic.recall.tsv: PASS, in the
  BED, the chromosomes, this kind), at the same threshold. Every truth allele counts once: it is found when its
  best tensor (a labelled-1 tensor matching it, exactly or partially) is called somatic, so duplicate tensors of
  one truth do not count twice; truth alleles without a tensor are misses; a false positive is a somatic call on
  a tensor labelled 0 or 2. Reasons in --ignore-reasons are left out like -1; their records say ignored: true and
  keep label, reason and truth_ids. The default is the reasons the model was trained without, except that INDEL
  sets keep the partial somatic matches (residual_partial_somatic_truth, allele_partial_somatic_truth) in the test
  as 1: an INDEL tensor that partly matches a somatic truth (another length in the same homopolymer, or a residual
  edit next to a graph allele) counts that truth as found when called. SNV sets leave them out. The calls (graph_vcf)
  and so rtg vcfeval do not depend on this. A found truth allele of the other kind (an SNV tensor matching an INDEL
  truth partially) is a true call too, once. `ceiling` is the recall of a perfect model.
  `rules` scores several decision rules per tensor and against the truth: threshold_t (the threshold above), argmax
  and val_recall_0.9 (the checkpoint's validation threshold at somatic recall 0.9).

Z-score statistics: base quality is z-scored with the statistics of each predicted dataset: the checkpoint's own for
one of its training datasets (the same directory), otherwise fitted as train does, on --stats-samples tensors of all
the dataset's chromosomes whatever --chroms is (labels not used; recorded in .metrics.json "normalization"). MAPQ and
path count use the checkpoint's training statistics; a dataset whose mean of such a channel lies more than 0.5 SD (of
the nearest training dataset) from every training dataset's gets a warning (.metrics.json "normalization" "shift":
the shift to the nearest training dataset in its SDs). If any set codes channel 6 otherwise than the checkpoint's
training sets (checkpoint path_count_storage), predict exits before predicting anything (a model trained with
--drop-planes path_count never reads channel 6); a set built with another --haplotypes is predicted with a note, and
.metrics.json `path_count` gives the set's storage and H and the checkpoint's H.

Site features: a checkpoint trained with --site-features reads every predicted set's <DIR>/<SET>.<KIND>.npz
(site_features.py; DIR: the checkpoint's, or --site-features), with the transform the checkpoint records; a set without
its file, or with a stale one (another tensor order, another PoN rule), stops predict before anything is predicted.
Each record then gets pon_tag, and .metrics.json `rules` adds the rules after the PoN (tagged tensors never called):
val_recall_0.9_pon (the validation recall-0.9 threshold + PoN), threshold_t_pon (the threshold t + PoN),
val_postpon_recall (the post-PoN validation threshold at the checkpoint's call_recall of the callable positives: the
PASS rule of a checkpoint with call_rule postpon-recall) and, as reports, val_postpon (train's
somatic_threshold_postpon, the post-PoN best-F1 threshold) and val_postpon_truth (truth_threshold_postpon), each when
the checkpoint has it. The checkpoint records the sha256 of each training set's feature file (feature_files); when the
file predict reads for one of those sets differs, predict prints a warning to stderr and .metrics.json has it
(feature_files: the file, its sha256, the checkpoint's and changed; feature_file_warnings, which also name a file
built with another version of the PoN script).
--non-reasons / the checkpoint's train --non-reasons and --non-reasons-in-bed score those tensors as non inside the
benchmark, as train did; the calls (graph_vcf) do not depend on it.

An unlabelled set (no labels.manifest.json, e.g. a new sample; data.py) is predicted the same way: every record has
test_label null and reason "unlabelled", and the test metrics are empty. graph_vcf and linear_vcf need no labels.
"""
import argparse
import gzip
import json
import sys
from pathlib import Path

import numpy as np
import torch

from . import metrics
from . import site_features as sitef
from .data import CLASSES, KINDS, TENSOR_SHAPE, EpochSampler, TensorDataset, load_parts, somatic_truth
from .encode import CONTINUOUS
from .model import PansomaNetV2
from .train import dataset_stats, describe, in_somatic_bed, make_loader, predict_probs, retry_workers

PARTIAL_SOMATIC = ("residual_partial_somatic_truth", "allele_partial_somatic_truth")
POSTPON_CALL_RECALL = 0.8  # the call recall of a postpon-recall checkpoint that records none (graph_vcf)


def stat_shift(stats, references):
    """{channel: (mean - reference mean) / reference std} of every CONTINUOUS channel against the nearest of the
    reference statistics (the checkpoint's training datasets); None without references."""
    if not references:
        return None
    out = {}
    for name, _, _ in CONTINUOUS:
        d = [(stats[name]["mean"] - r[name]["mean"]) / max(r[name]["std"], 1e-6) for r in references]
        out[name] = round(min(d, key=abs), 4)
    return out


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--checkpoint", required=True)
    p.add_argument("--tensors", nargs="+", required=True)
    p.add_argument("--kinds", nargs="+", default=list(KINDS), choices=KINDS)
    p.add_argument("--chroms", nargs="+", help="default: all chromosomes of the sets")
    p.add_argument("--output", required=True)
    p.add_argument("--cache-dir", help="index cache (default: <output>/index_cache)")
    p.add_argument("--batch-size", type=int, default=256)
    p.add_argument("--num-workers", type=int, default=8)
    p.add_argument("--amp", choices=["bf16", "off"], default="bf16")
    p.add_argument("--threshold", type=float, help="somatic threshold (default: the checkpoint's)")
    p.add_argument("--stats-samples", type=int, default=20000,
                   help="tensors of each predicted dataset (all its chromosomes) used to fit its statistics (for a "
                        "dataset the checkpoint was not trained on)")
    p.add_argument("--ignore-reasons", nargs="*",
                   help="label reasons left out of the test, as if -1 (default: the checkpoint's train --ignore-reasons, "
                        "minus the partial somatic reasons for INDEL sets); their records keep label, reason and "
                        "truth_ids and get ignored: true")
    p.add_argument("--site-features", metavar="DIR",
                   help="site-feature directory of a checkpoint trained with --site-features (default: the one the "
                        "checkpoint records); <DIR>/<SET>.<KIND>.npz must exist for every predicted set")
    p.add_argument("--non-reasons", nargs="*",
                   help="label reasons scored as non (0) inside the benchmark, the confident region or the somatic "
                        "truth BED (default: the checkpoint's train --non-reasons); the calls (graph_vcf) do not "
                        "depend on it")
    return p.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    checkpoint = torch.load(args.checkpoint, map_location="cpu", weights_only=False)
    try:
        model = PansomaNetV2.from_checkpoint(checkpoint).to(device).eval()
    except ValueError as e:
        raise SystemExit(f"{args.checkpoint}: {e}") from None
    amp = args.amp == "bf16" and device.type == "cuda"
    out = Path(args.output)
    out.mkdir(parents=True, exist_ok=True)
    norm, channels = model.config["norm"], list(model.encoder.dataset_norm)
    trained_stats = {d["directory"]: d["stats"] for d in checkpoint.get("dataset_stats", [])}
    print(f"checkpoint {args.checkpoint} (epoch {checkpoint['epoch']}), statistics {json.dumps(model.encoder.stats())}"
          f"; z-score: {norm} (per dataset: {', '.join(channels)})", flush=True)

    def probs_of(dataset, what):
        """(labels, probabilities) of every sample of dataset, in order."""
        return retry_workers(
            lambda: predict_probs(model, make_loader(dataset, EpochSampler(len(dataset), shuffle=False), args.num_workers,
                                                     args.batch_size, persistent=False), device, amp),
            lambda m: print(m, flush=True), what)

    trained = checkpoint.get("path_count_storage")
    trained_haplotypes = checkpoint.get("path_count_haplotypes") or []
    reads_path_count = "path_count" not in model.config["drop_planes"]  # the only plane made from channel 6
    parts = load_parts(args.tensors, args.kinds, args.cache_dir or str(out / "index_cache"), chroms=args.chroms,
                       labelled=False)
    for index, _ in parts:  # before any prediction: every set must code channel 6 like the training sets
        if reads_path_count and index.path_count != trained:
            raise SystemExit(f"{index.dir}: channel 6 is {index.path_count}, the checkpoint was trained on {trained}")
    n_site, recorded = model.config.get("site_features", 0), checkpoint.get("site_features")
    if n_site:
        if not recorded or recorded.get("version") != sitef.VERSION or recorded.get("names") != list(sitef.SITE_FEATURES):
            raise SystemExit(f"{args.checkpoint}: site features {recorded and recorded.get('version')} "
                             f"{recorded and recorded.get('names')}; this code reads {sitef.VERSION} {list(sitef.SITE_FEATURES)}")
        site_dir = args.site_features or recorded["directory"]
    elif args.site_features:
        raise SystemExit(f"{args.checkpoint} was trained without site features")
    tagged = bool(n_site)
    recorded_files = (checkpoint.get("feature_files") or {}).get("site_features")  # train's sha256 of each file
    feature_files = {}  # index directory -> (metrics.json feature_files, warnings)
    for index, _ in parts:  # every set's file before any prediction: a missing or stale one stops predict here
        entry, warnings = None, []
        if n_site:
            try:
                d = sitef.attach(index, site_dir, True)
            except ValueError as e:
                raise SystemExit(f"site features: {e}") from None
            print(sitef.describe(index, d) + " (model input)", flush=True)
            compared, warnings = sitef.compare_files({sitef.key(index): (d["path"], d["sha256"])}, recorded_files,
                                                     "site-features")
            entry = compared[sitef.key(index)]
            warnings += [f"warning: {w}" for w in sitef.pon_check(d)]
        for w in warnings:
            print(w, file=sys.stderr, flush=True)
        feature_files[str(index.dir)] = (entry, warnings)
    for index, positions in parts:
        if reads_path_count and index.haplotypes is not None and index.haplotypes not in trained_haplotypes:
            print(f"note: {index.dir} was built with --haplotypes {index.haplotypes}, the checkpoint's training sets "
                  f"with {trained_haplotypes or 'none recorded'}", flush=True)
        dataset = TensorDataset([(index, positions)], labels="eval_label")
        trained_shape = tuple(checkpoint.get("tensor_shape") or TENSOR_SHAPE)  # not recorded: (8, 200, 101)
        if dataset.shape != trained_shape:
            raise SystemExit(f"{index.dir}: tensors of shape {dataset.shape}, the checkpoint was trained on {trained_shape}")
        # this dataset's statistics: row 0 of the encoder's table, the part of every sample here
        if str(index.dir) in trained_stats:  # a training dataset: the statistics the model was trained with
            part_stats, source = trained_stats[str(index.dir)], "checkpoint"
        else:  # fitted as train does: tensors of all the dataset's chromosomes, not only --chroms
            part_stats = dataset_stats(index, index.select(None, labelled=False), args.stats_samples, 12345,
                                       args.num_workers, lambda m: print(m, flush=True), f"statistics of {index.dir}")
            source = "fitted"
        shift = stat_shift(part_stats, list(trained_stats.values()))
        print(f"{index.dir}: statistics ({source}, {part_stats['tensors']:,} tensors) "
              + json.dumps({k: part_stats[k] for k in channels})
              + (f"; shift to the nearest training dataset (SD): {json.dumps(shift)}" if shift else ""), flush=True)
        for name, d in (shift or {}).items():
            if name not in channels and abs(d) > 0.5:
                print(f"warning: {index.dir}: {name} mean {d:+.2f} SD from every training dataset's, and {name} "
                      f"uses the training statistics", flush=True)
        model.encoder.set_part_stats([part_stats])
        if args.ignore_reasons is not None:
            ignore = args.ignore_reasons
        else:  # the training's; INDEL tests count the partial somatic matches as found truth (see above)
            ignore = checkpoint.get("args", {}).get("ignore_reasons", [])
            if index.kind == "INDEL":
                ignore = [r for r in ignore if r not in PARTIAL_SOMATIC]
        ignored = np.isin(index.arrays["reason"][positions],
                          [k for k, r in enumerate(index.meta["reasons"]) if r in set(ignore)])
        dataset.label[ignored] = -1  # out of the test like the other -1; the record keeps its label and reason
        non = args.non_reasons if args.non_reasons is not None else checkpoint.get("args", {}).get("non_reasons") or []
        as_non = (np.isin(index.arrays["reason"][positions],
                          [k for k, r in enumerate(index.meta["reasons"]) if r in set(non)])
                  & (index.arrays["in_region"] | in_somatic_bed(index))[positions] & ~ignored)
        dataset.label[as_non] = 0  # e.g. repeat INDELs without truth: test-time calling meets them inside the BED
        bed_non = checkpoint.get("args", {}).get("non_reasons_in_bed") or []
        if bed_non:  # e.g. outside_confident_region inside the somatic BED (train --non-reasons-in-bed)
            in_bed = (np.isin(index.arrays["reason"][positions],
                              [k for k, r in enumerate(index.meta["reasons"]) if r in set(bed_non)])
                      & in_somatic_bed(index)[positions] & ~ignored)
            dataset.label[in_bed] = 0
            as_non = as_non | in_bed
        labels, probs = probs_of(dataset, f"{index.dir}")
        threshold = args.threshold if args.threshold is not None else checkpoint.get("somatic_threshold")
        pred = metrics.call(probs, threshold)
        name = f"{index.dir.parent.parent.name}.{index.dir.parent.name}.{index.kind}"
        a, chroms, candidates = index.arrays, index.meta["chroms"], index.candidates()
        with gzip.open(out / f"{name}.predictions.ndjson.gz", "wt") as f:
            for k, pos in enumerate(positions):
                f.write(json.dumps(dict(
                    chrom=chroms[a["chrom"][pos]], candidate_id=candidates[pos], label=int(a["label"][pos]),
                    test_label=int(labels[k]) if labels[k] >= 0 else None, in_test=bool(labels[k] >= 0),
                    reason=index.reason(pos), ignored=bool(ignored[k]),
                    off_reference=bool(a["off_reference"][pos]),
                    **({"pon_tag": int(a["pon_tag"][pos])} if tagged else {}),
                    truth_ids=index.truth_of(pos).tolist(),
                    **{f"p_{c}": round(float(probs[k][j]), 5) for j, c in enumerate(CLASSES)},
                    pred=CLASSES[pred[k]])) + "\n")
        report = metrics.report(labels, probs, threshold)
        on = {index.meta["chroms"][c] for c in set(index.arrays["chrom"][positions].tolist())}
        truth = somatic_truth(index, chroms=on)
        truth_args = None
        if truth is not None:  # every truth allele of the chromosomes counts once; see metrics.truth_report
            truth_args = (set(truth), [set(index.truth_of(p).tolist()) for p in positions], somatic_truth(index, on, True))
            report["truth"] = metrics.truth_report(truth_args[0], truth_args[1], labels, probs, threshold,
                                                   other=truth_args[2])
        # decision rules: the threshold t above, argmax, and the checkpoint's validation recall-0.9 threshold
        r09 = ((checkpoint.get("val") or {}).get("somatic_at_recall") or {}).get("0.9")
        rules, preds = {"threshold_t": threshold, "argmax": None, "val_recall_0.9": r09["threshold"] if r09 else None}, {}
        if tagged:  # after the PoN: tagged tensors are never called (their calls go to non / germline)
            pon = a["pon_tag"][positions] == 1
            val = checkpoint.get("val") or {}
            call_recall = checkpoint.get("call_recall") or POSTPON_CALL_RECALL  # graph_vcf's postpon-recall call rule
            ppr = ((val.get("somatic_at_recall_postpon_callable") or {}).get(f"{call_recall:g}") or {}).get("threshold")
            for rule, t in (("val_recall_0.9_pon", r09["threshold"] if r09 else None),
                            ("threshold_t_pon", threshold),
                            ("val_postpon_recall", ppr),
                            ("val_postpon", val.get("somatic_threshold_postpon")),
                            ("val_postpon_truth", val.get("truth_threshold_postpon"))):
                if t is None:
                    continue
                pred_pon = metrics.call(probs, t)
                pred_pon[pon] = np.where(probs[pon, 2] > probs[pon, 0], 2, 0)
                rules[rule], preds[rule] = t, pred_pon
            report["pon_tagged"] = int(pon.sum())
        report["rules"] = metrics.decision_rules(labels, probs, rules, truth_args, preds)
        in_test = labels >= 0
        off = a["off_reference"][positions]
        report.update(all_tensors=int(len(labels)), left_out=int((~in_test).sum()),
                      off_reference_in_test=int((in_test & off).sum()),
                      off_reference_somatic_in_test=int((in_test & off & (labels == 1)).sum()),
                      ignored_reasons=list(ignore), ignored=int(ignored.sum()),
                      non_reasons=list(non), as_non=int(as_non.sum()),
                      directory=str(index.dir), labels=index.meta["labels"],
                      path_count=dict(storage=index.path_count, haplotypes=index.haplotypes,
                                      checkpoint_haplotypes=trained_haplotypes),
                      checkpoint=str(Path(args.checkpoint).resolve()), chroms=args.chroms,
                      site_features=dict(directory=str(Path(site_dir).resolve()), version=sitef.VERSION) if n_site else None,
                      feature_files=feature_files[str(index.dir)][0],
                      feature_file_warnings=feature_files[str(index.dir)][1],
                      normalization=dict(norm=norm, channels=channels, source=source, dataset_stats=part_stats,
                                         shift=shift, checkpoint_stats=model.encoder.stats()))
        (out / f"{name}.metrics.json").write_text(json.dumps(report, indent=2) + "\n")
        print(f"{name}: {len(labels):,} tensors, {report['tensors']:,} in the test "
              f"({report['off_reference_in_test']:,} off-reference) | {describe(report)}", flush=True)
        for rule, r in report["rules"].items():
            t, tr = r["per_tensor"], r.get("truth")
            at = "" if r["threshold"] is None else f"p>={r['threshold']:.3f}"
            line = f"  {rule:<18} {at:<9} per tensor P {t['precision']:.3f} R {t['recall']:.3f} F1 {t['f1']:.3f} ({t['calls']:,} calls)"
            if tr:
                line += (f" | vs truth P {tr['precision']:.3f} R {tr['recall']:.3f} F1 {tr['f1']:.3f} "
                         f"({tr['tp']} of {tr['truth_alleles']}, {tr['fp']:,} false calls)")
            print(line, flush=True)


if __name__ == "__main__":
    main()
