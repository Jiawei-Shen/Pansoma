"""Per-epoch table of training runs and their test results.

    cd machine_learning
    python -m pansoma_net_v2.summary /path/to/run_dir [...]
    python -m pansoma_net_v2.summary NAME [...]          # run directories $PANSOMA_RUNS/NAME

A run directory is train's --output. Columns: training loss, speed and minutes of the epoch, GPU peak (allocated
GiB); validation per tensor: somatic AP, F1 / precision / recall at the best-F1 threshold t (s.*), t itself, the
precision where the somatic recall reaches 0.9 (P@R.9); against the truth VCF at the same t (t.*,
metrics.truth_report: every truth allele once, truth alleles without a tensor are misses, found truth of the other
kind are true calls) and its ceiling; germline argmax F1; "*" marks the best epoch so far (by s.F1, the criterion of
best.pth; by the post-PoN F1 for a run with train --best-by postpon). Below it, what lies under the run directory:
the test metrics of predict (<run>/*/*.metrics.json) and every rtg vcfeval report (report.json of vcfeval.py), raw and
after the PoN: the PASS result and the best point of the curve (its p_somatic; chosen on the test chromosomes, so
for reference only).
"""
import argparse
import json
import os
from pathlib import Path


def run_dir(name):
    p = Path(name)
    if p.is_dir() or "PANSOMA_RUNS" not in os.environ:
        return p
    return Path(os.environ["PANSOMA_RUNS"]) / name


def show(d):
    print(f"== {d.name}  ({d})")
    rows = [json.loads(line) for line in open(d / "metrics.jsonl")] if (d / "metrics.jsonl").exists() else []
    if rows:
        print(f"{'epoch':>5} {'loss':>7} {'t/s':>6} {'min':>5} {'GPU':>5} | {'s.AP':>6} {'s.F1':>6} {'s.P':>6} {'s.R':>6} "
              f"{'t':>6} {'P@R.9':>6} | {'t.AP':>6} {'t.F1':>6} {'t.P':>6} {'t.R':>6} {'ceil':>6} | {'g.F1':>6}")
        best = -1.0
        args = json.loads((d / "args.json").read_text()) if (d / "args.json").exists() else {}
        by_postpon = args.get("best_by") == "postpon"
        for r in rows:
            v = r["val"]
            s = v["thresholded"]["somatic"]
            tr = v.get("truth")
            score = v["postpon"]["f1"] if by_postpon and v.get("postpon") else s["f1"]
            mark = "*" if score > best else " "
            best = max(best, score)
            gpu = (r.get("gpu_peak_gib") or {}).get("allocated")
            truth = (f"{tr['ap']:>6.3f} {tr['at_threshold']['f1']:>6.3f} {tr['at_threshold']['precision']:>6.3f} "
                     f"{tr['at_threshold']['recall']:>6.3f} {tr['ceiling']:>6.3f}") if tr else f"{'-':>6} " * 4 + f"{'-':>6}"
            print(f"{r['epoch']:>5} {r['train_loss']:>7.4f} {r['tensors_per_second']:>6.0f} {r['train_seconds'] / 60:>5.1f} "
                  f"{gpu if gpu is not None else '-':>5} | {v['somatic_ap']:>6.3f} {s['f1']:>6.3f} {s['precision']:>6.3f} "
                  f"{s['recall']:>6.3f} {v['threshold']:>6.3f} {_p_at(v, '0.9'):>6} | {truth} | {v['argmax']['germline']['f1']:>6.3f} {mark}"
                  + (f" | post-PoN F1 {v['postpon']['f1']:.3f} t {v['postpon']['threshold']:.3f}" if v.get("postpon") else ""))
    else:
        print("  no finished epoch yet")
    for m in sorted(d.glob("*/*.metrics.json")):
        t = json.loads(m.read_text())
        if not t.get("thresholded"):  # an unlabelled set: nothing to score
            continue
        s = t["thresholded"]["somatic"]
        print(f"  test {m.parent.name}/{m.name.replace('.metrics.json', '')}: {t['tensors']:,} tensors "
              f"({t['off_reference_in_test']:,} off-reference), t {t['threshold']:.3f}")
        print(f"    per tensor:    somatic AP {t['somatic_ap']:.3f} F1 {s['f1']:.3f} P {s['precision']:.3f} "
              f"R {s['recall']:.3f} (support {s['support']:,}) | germline F1 {t['argmax']['germline']['f1']:.3f}")
        for rule, r in (t.get("rules") or {}).items():  # threshold t, argmax, validation recall 0.9, post-PoN rules
            pt, tr = r["per_tensor"], r.get("truth")
            at_ = "" if r["threshold"] is None else f"p>={r['threshold']:.3f}"
            print(f"    rule {rule:<18} {at_:<9} per tensor P {pt['precision']:.3f} R {pt['recall']:.3f} F1 {pt['f1']:.3f}"
                  + (f" | vs truth P {tr['precision']:.3f} R {tr['recall']:.3f} F1 {tr['f1']:.3f} ({tr['tp']:,} of "
                     f"{tr['truth_alleles']:,}, {tr['fp']:,} false calls)" if tr else ""))
        at = t.get("somatic_at_recall") or {}
        if at:
            print("    at a recall:   " + " | ".join(f"R {r}: P {v['precision']:.3f} (F1 {v['f1']:.3f}, p>={v['threshold']:.3f})"
                                              for r, v in at.items() if v))
        tr = t.get("truth")
        if tr:
            at = tr["at_threshold"]
            print(f"    vs truth VCF:  somatic AP {tr['ap']:.3f} F1 {at['f1']:.3f} P {at['precision']:.3f} "
                  f"R {at['recall']:.3f} ({at['tp']:,} of {tr['truth_alleles']:,} truth found, {at['fp']:,} false calls; "
                  f"ceiling {tr['ceiling']:.3f})")
            if "other_kind_tensors" in tr:
                print(f"                   + {at['other_tp']:,} truth of the other kind found (true calls, each once; "
                      f"{tr['other_kind_tensors']:,} tensors of {tr['other_kind_truth_with_tensor']:,} such truth)")
    for path in sorted(d.rglob("report.json")):
        if "raw" in json.loads(path.read_text()):  # a vcfeval.py report
            _rtg(d, path)


def _rtg(d, path):
    """One vcfeval report: PASS P/R/F1 and the curve's best point, raw and after the PoN."""
    r = json.loads(path.read_text())
    where = "in the BED" if r.get("bed") else "whole chromosomes"
    print(f"  rtg {path.parent.relative_to(d)}: {r['kind']} {','.join(r['chromosomes'])}, {where}, "
          f"{r['raw']['baseline']:,} truth, PASS p>={r['threshold']:.3f}")
    count = lambda x: f"TP {x['tp_baseline']:,} FP {x['fp']:,} FN {x['fn']:,}"  # noqa: E731
    for name in ("raw", "pon"):
        if name not in r:
            continue
        a, b = r[name]["at_threshold"], r[name]["best"]
        best = (f"curve best F1 {b['f1']:.3f} at p>={b['p_somatic']:.3f}: P {b['precision']:.3f} R {b['recall']:.3f} "
                f"({count(b)})") if b else "no curve"
        print(f"    {name:<4} PASS P {a['precision']:.3f} R {a['recall']:.3f} F1 {a['f1']:.3f} ({count(a)}) | {best}; "
              f"ceiling {r[name]['ceiling']:.3f}")


def _p_at(v, recall):
    """Somatic precision at the lowest threshold with recall >= `recall` (metrics.somatic_at_recall), or '-'."""
    x = (v.get("somatic_at_recall") or {}).get(recall)
    return f"{x['precision']:.3f}" if x else "-"


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("runs", nargs="+", help="run directories (train --output), or names under $PANSOMA_RUNS")
    args = p.parse_args(argv)
    for name in args.runs:
        show(run_dir(name))
        print()


if __name__ == "__main__":
    main()
