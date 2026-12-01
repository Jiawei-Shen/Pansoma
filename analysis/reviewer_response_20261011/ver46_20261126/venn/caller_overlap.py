#!/usr/bin/env python3
"""Overlap of the PASS calls of Pansoma, DeepSomatic-TO and ClairS-TO with each other and with the truth set, on the
current pipeline (data of the Venn diagrams; replaces the original Supplementary Tables 4 / 5). 2026-11-27.

chr1, benchmark regions, PASS calls after the same population filter for every caller (the call sets of the caller
comparison in the letter), HG008T / COLO829T / HCC1395T x three platforms, SNV and INDEL. Reads the existing rtg vcfeval
directories only:
  Pansoma         six-tumor release models on HPRC v2.1, seed 0: SNV R/snv_newpipe_20261109/multicancer6_<P>_SNV_newpipe/
                  vcf_chr1_<DS>_d46, INDEL R/release_s0_<P>_INDEL/vcf_{ppr8,pp}_chr1_<DS>_d46 (eval_bed/vcfeval/pon_calls)
  DeepSomatic-TO, ClairS-TO   E8_comparators/score/<caller>/<DS>/<KIND>/eval_bed/pass_pon
A record is keyed by (POS, REF, first ALT) as written in the rtg output (normalised calls). Calls of a caller = its tp +
fp records (calls inside the benchmark BED); truth = tp-baseline + fn records. A call is "in the truth" when rtg scored
it as a true positive (so each caller's overlap with the truth is exactly its TP of the reported P / R / F1); the truth
allele it stands for is found by the same key, and the few true positives whose key is not a truth key (another
representation of the truth allele) are listed in the checks and placed in the region by the truth alleles each caller
found (tp-baseline keys).
Regions: 15 non-empty combinations of truth (T), Pansoma (P), DeepSomatic-TO (D), ClairS-TO (C).
Truth side of a region = truth alleles found by exactly these callers; call side (regions without T) = calls not scored
as true positives, shared by key.

usage: /wanglab/jshen/anaconda3/bin/python caller_overlap.py
Writes caller_overlap.md / .tsv / .json next to this script.
"""
import csv
import json
import os
import sys
from itertools import product
from pathlib import Path

HERE = Path(__file__).resolve().parent
EXP = Path("/scratch/jshen/Github/Pansoma/analysis/reviewer_response_20261011/experiments")
sys.path.insert(0, str(EXP / "E16_bootstrap"))
import callsets as C  # noqa: E402

E8 = Path("/scratch/jshen/data/reviewer_experiments_20261013/E8_comparators/score")
RUNS = Path("/scratch/jshen/data/pansoma_net_v2_runs")
SETS = [(t, p) for t in ("HG008T", "COLO829T", "HCC1395T") for p in ("Illumina", "PacBio", "ONT")]
CALLERS = ("Pansoma", "DeepSomatic-TO", "ClairS-TO")
LET = {"Pansoma": "P", "DeepSomatic-TO": "D", "ClairS-TO": "C"}


def ds(t, p):
    return "COLO829T_fiberseq" if (t, p) == ("COLO829T", "PacBio") else f"{t}_{p}"


def lab(t, p):
    return f"{t} " + {"Illumina": "Illumina", "ONT": "ONT", "PacBio": "Fiber-seq" if t == "COLO829T" else "PacBio HiFi"}[p]


def source(caller, kind, t, p):
    if caller == "Pansoma":
        r = "" if kind == "SNV" else ("pp_" if p == "ONT" else "ppr8_")
        d = (RUNS / f"snv_newpipe_20261109/multicancer6_{p}_SNV_newpipe" if kind == "SNV" else RUNS / f"release_s0_{p}_INDEL") / f"vcf_{r}chr1_{ds(t, p)}_d46"
        rep = json.loads((d / "eval_bed/report.json").read_text())
        return d / "eval_bed/vcfeval/pon_calls", rep, rep["pon"]["at_threshold"]
    d = E8 / ("deepsomatic" if caller == "DeepSomatic-TO" else "clairs_to") / ds(t, p) / kind
    rep = json.loads((d / "report.json").read_text())
    return d / "eval_bed/pass_pon", rep, rep["eval_bed"]["pass_pon"]["at_threshold"]


def keys(w, part):
    recs = C.read_records(w / f"{part}.vcf.gz")
    assert all(r[0] == "chr1" for r in recs), w
    k = [(r[1], r[2], r[3]) for r in recs]
    assert len(k) == len(set(k)), (w, part)
    return set(k)


rows, J, checks = [], {}, []
for kind in ("SNV", "INDEL"):
    for t, p in SETS:
        truth, found, tpc, fpc, meta, ref = None, {}, {}, {}, {}, None
        for c in CALLERS:
            w, rep, a = source(c, kind, t, p)
            assert C._rtg_complete(w), w
            tb, fn, tp, fp = (keys(w, x) for x in ("tp-baseline", "fn", "tp", "fp"))
            assert (len(tb), len(fn), len(tp), len(fp)) == (a["tp_baseline"], a["fn"], a["tp_call"], a["fp"]), (w, a)
            assert not tb & fn and not tp & fp, w
            ref = ref or (rep["bed"], rep["truth"])
            assert os.path.samefile(ref[0], rep["bed"]) and os.path.samefile(ref[1], rep["truth"]), w
            if truth is None:
                truth = tb | fn
            assert truth == tb | fn, (w, len(truth), len(tb | fn))      # the same truth alleles for every caller
            found[c], tpc[c], fpc[c] = tb, tp, fp
            meta[c] = {"dir": str(w), "calls": len(tp) + len(fp), "tp_call": len(tp), "fp": len(fp), "tp_baseline": len(tb), "fn": len(fn),
                       "precision": a["precision"], "recall": a["recall"], "f1": a["f1"],
                       "tp_calls_with_a_truth_key": len(tp & truth), "fp_calls_with_a_truth_key": len(fp & truth)}
        reg = {}
        for bits in product((0, 1), repeat=3):                      # truth side: found by exactly these callers
            name = "T" + "".join(LET[c] for c, b in zip(CALLERS, bits) if b)
            s = set(truth)
            for c, b in zip(CALLERS, bits):
                s = s & found[c] if b else s - found[c]
            reg[name] = len(s)
        allfp = set().union(*fpc.values())
        for bits in product((0, 1), repeat=3):                      # call side: not true positives, shared by key
            if not any(bits):
                continue
            name = "".join(LET[c] for c, b in zip(CALLERS, bits) if b)
            s = set(allfp)
            for c, b in zip(CALLERS, bits):
                s = s & fpc[c] if b else s - fpc[c]
            reg[name] = len(s)
        assert sum(v for k, v in reg.items() if k[0] == "T") == len(truth)
        for c in CALLERS:
            assert sum(v for k, v in reg.items() if k[0] == "T" and LET[c] in k) == len(found[c])
            assert sum(v for k, v in reg.items() if k[0] != "T" and LET[c] in k) == len(fpc[c])
        # a false-positive key that another caller has as a true positive (rtg scored the same record differently)
        mixed = {c: sum(len(fpc[c] & tpc[o]) for o in CALLERS if o != c) for c in CALLERS}
        J[f"{kind}|{ds(t, p)}"] = {"label": lab(t, p), "truth": len(truth), "callers": meta, "regions": reg, "fp_key_tp_in_another_caller": mixed}
        checks.append((kind, lab(t, p), {c: (meta[c]["tp_call"] - meta[c]["tp_calls_with_a_truth_key"], meta[c]["fp_calls_with_a_truth_key"], mixed[c]) for c in CALLERS}))
        for k, v in reg.items():
            rows.append({"kind": kind, "tumor": t, "platform": lab(t, p).split(" ", 1)[1], "region": k, "in_truth": int(k[0] == "T"),
                         "Pansoma": int("P" in k), "DeepSomatic-TO": int("D" in k), "ClairS-TO": int("C" in k), "count": v})

with open(HERE / "caller_overlap.tsv", "w", newline="") as f:
    wr = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t")
    wr.writeheader()
    wr.writerows(rows)
(HERE / "caller_overlap.json").write_text(json.dumps(J, indent=1) + "\n")

ORDER = ["TPDC", "TPD", "TPC", "TDC", "TP", "TD", "TC", "T", "PDC", "PD", "PC", "DC", "P", "D", "C"]
DESC = {"TPDC": "truth, all three callers", "TPD": "truth, Pansoma + DeepSomatic-TO", "TPC": "truth, Pansoma + ClairS-TO", "TDC": "truth, DeepSomatic-TO + ClairS-TO",
        "TP": "truth, Pansoma only", "TD": "truth, DeepSomatic-TO only", "TC": "truth, ClairS-TO only", "T": "truth, no caller",
        "PDC": "not truth, all three callers", "PD": "not truth, Pansoma + DeepSomatic-TO", "PC": "not truth, Pansoma + ClairS-TO",
        "DC": "not truth, DeepSomatic-TO + ClairS-TO", "P": "not truth, Pansoma only", "D": "not truth, DeepSomatic-TO only", "C": "not truth, ClairS-TO only"}
L = ["# Caller overlap on chr1 (data of the Venn diagrams), current pipeline", "",
     "Generated by `caller_overlap.py`. chr1, benchmark regions, PASS calls after the same population filter for every caller. Pansoma: six-tumor "
     "release models on HPRC v2.1 (seed 0); DeepSomatic-TO 1.9.0 and ClairS-TO 0.4.1 / 0.4.2 in their default configuration. Truth rows count truth "
     "alleles by the callers that found them (rtg true positives); the other rows count calls that are not true positives, shared by POS / REF / ALT.", ""]
for kind in ("SNV", "INDEL"):
    L += [f"## chr1 {kind}", "", "| chr1 region | " + " | ".join(lab(t, p) for t, p in SETS) + " |", "|---|" + "---|" * len(SETS)]
    for k in ORDER:
        L.append(f"| {DESC[k]} | " + " | ".join(f"{J[f'{kind}|{ds(t, p)}']['regions'][k]:,}" for t, p in SETS) + " |")
    L.append("| **chr1 truth** | " + " | ".join(f"{J[f'{kind}|{ds(t, p)}']['truth']:,}" for t, p in SETS) + " |")
    for c in CALLERS:
        L.append(f"| {c}: PASS calls (TP) | " + " | ".join("{calls:,} ({tp_call:,})".format(**J[f"{kind}|{ds(t, p)}"]["callers"][c]) for t, p in SETS) + " |")
    L += ["", f"### chr1 {kind}: shares", "", "| chr1 | " + " | ".join(lab(t, p) for t, p in SETS) + " |", "|---|" + "---|" * len(SETS)]
    g = lambda t, p: J[f"{kind}|{ds(t, p)}"]
    L.append("| truth found by all three callers | " + " | ".join(f"{100 * g(t, p)['regions']['TPDC'] / g(t, p)['truth']:.1f}%" for t, p in SETS) + " |")
    L.append("| truth found by at least one caller | " + " | ".join(f"{100 * (1 - g(t, p)['regions']['T'] / g(t, p)['truth']):.1f}%" for t, p in SETS) + " |")
    for c in CALLERS:
        own = LET[c]
        L.append(f"| {c}: false calls made by this caller only | " + " | ".join(
            "{} of {} ({:.1f}%)".format(g(t, p)["regions"][own], g(t, p)["callers"][c]["fp"], 100 * g(t, p)["regions"][own] / max(1, g(t, p)["callers"][c]["fp"])) for t, p in SETS) + " |")
    L.append("")
L += ["## Checks", "", "- Every call set: tp-baseline / fn / tp / fp = report.json; the truth alleles (tp-baseline + fn) are the same set for the three callers; the regions "
      "of each caller sum to its TP (truth side) and FP (call side).",
      "- Per dataset and caller: true-positive calls whose POS / REF / ALT is not a truth key, false-positive calls whose key is a truth key, false-positive keys that are a true positive of another caller:", ""]
for kind, lb, d in checks:
    if any(any(v) for v in d.values()):
        L.append(f"  - {kind} {lb}: " + "; ".join(f"{c} {v[0]} / {v[1]} / {v[2]}" for c, v in d.items()))
(HERE / "caller_overlap.md").write_text("\n".join(L) + "\n")
