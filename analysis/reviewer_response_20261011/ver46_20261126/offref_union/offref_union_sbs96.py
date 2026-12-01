#!/usr/bin/env python3
"""SBS96 spectrum of Pansoma's graph-coordinate SNV PASS calls per tumor, over the UNION of the three platforms
(a call PASS on two or three platforms counted once). 2026-11-28, for the merged panel of the graph-coordinate figure.

Calls: the 935 chr1 graph-coordinate SNV PASS calls of Response Table 3.10 / Response Figure 3.3 (six-tumor release
models, HPRC v2.1, default output), read from the E9c runs of ver4_20261123/offref
(DATA/runs/m6np__<SET>__vcf_chr1/calls.tsv, group unplaced_pass, SNP). A call is identified by its candidate id
(graph node : offset : SNP : REF>ALT in node-forward orientation), as in the cross-platform column of Response Table
3.10. Channel of a call: fig_3_3_sbs96.py's rule, unchanged (the bases flanking the site in the REF graph-path
context; pyrimidine strand).
Checks (asserted): the per-call-set counts per channel equal ver4_20261123/offref/fig_3.3_sbs96.tsv; a call seen on
several platforms has the same channel on each; no call without a usable context.

usage: /wanglab/jshen/anaconda3/bin/python offref_union_sbs96.py
Writes offref_union_sbs96.tsv (same columns as fig_3.3_sbs96.tsv: nine call sets, three unions, three platform sums),
offref_union_cosine.tsv, offref_union_calls.tsv (one row per distinct call), offref_union_sbs96.md.
"""
import csv
import math
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
A = HERE.parents[1]
V4 = A / "ver4_20261123" / "offref"
E18 = A / "experiments" / "E18_sbs96" / "sbs96.tsv"
RUNS = Path("/scratch/jshen/data/reviewer_experiments_20261013/ver4_20261123/offref/DATA/runs")
COMP = str.maketrans("ACGT", "TGCA")
CLASSES = ("C>A", "C>G", "C>T", "T>A", "T>C", "T>G")
CHANNELS = [f"{a}[{s}]{b}" for s in CLASSES for a in "ACGT" for b in "ACGT"]
TUMORS = {"HG008T": [("Illumina", "m6np__HG008T_Illumina__vcf_chr1"), ("PacBio HiFi", "m6np__HG008T_PacBio__vcf_chr1"), ("ONT", "m6np__HG008T_ONT__vcf_chr1")],
          "COLO829T": [("Illumina", "m6np__COLO829T_Illumina__vcf_chr1"), ("Fiber-seq", "m6np__COLO829T_fiberseq__vcf_chr1"), ("ONT", "m6np__COLO829T_ONT__vcf_chr1")],
          "HCC1395T": [("Illumina", "m6np__HCC1395T_Illumina__vcf_chr1"), ("PacBio HiFi", "m6np__HCC1395T_PacBio__vcf_chr1"), ("ONT", "m6np__HCC1395T_ONT__vcf_chr1")]}
csv.field_size_limit(sys.maxsize)


def cosine(a, b):
    dot = sum(a.get(k, 0) * b.get(k, 0) for k in CHANNELS)
    na, nb = math.sqrt(sum(a.get(k, 0) ** 2 for k in CHANNELS)), math.sqrt(sum(b.get(k, 0) ** 2 for k in CHANNELS))
    return dot / (na * nb) if na and nb else float("nan")


def uv(c):
    n = sum(c.values())
    return sum(v for k, v in c.items() if k[2:5] == "C>T" and k[0] in "CT") / n if n else float("nan")


def channel(row):
    """fig_3_3_sbs96.graph_coordinate's rule for one call; None when there is no usable context."""
    ref, alt = row["evref"], row["evalt"]
    for src in ("ref_graph", "alt_graph"):
        ctx, site = row.get(src) or "", row.get(f"{src}_site") or ""
        if not ctx or "-" not in site:
            continue
        s = int(site.split("-")[0])
        if s < 1 or s + 1 >= len(ctx) or (src == "ref_graph" and ctx[s].upper() != ref):
            continue
        tri = (ctx[s - 1] + ref + ctx[s + 1]).upper()
        if any(b not in "ACGT" for b in tri) or alt not in "ACGT" or alt == ref:
            continue
        if ref in "GA":
            tri, ref2, alt2 = tri.translate(COMP)[::-1], ref.translate(COMP), alt.translate(COMP)
        else:
            ref2, alt2 = ref, alt
        return f"{tri[0]}[{ref2}>{alt2}]{tri[2]}"
    return None


e18 = {}
for row in csv.DictReader(open(E18), delimiter="\t"):
    kind, _, tumor = row["spectrum"].partition(" ")
    if kind in ("truth", "germline") and tumor in TUMORS and row["kind"] == kind:
        e18.setdefault(tumor, {})[kind] = Counter({k: int(row[k]) for k in CHANNELS if int(row[k])})
old = {r["run"]: r for r in csv.DictReader(open(V4 / "fig_3.3_sbs96.tsv"), delimiter="\t")}

spec, cos, calls, md_n = [], [], [], {}
for tumor, plats in TUMORS.items():
    seen = {}                                  # candidate id -> (channel, [platforms])
    summed = Counter()
    for plat, run in plats:
        c, ids = Counter(), set()
        for row in csv.DictReader(open(RUNS / run / "calls.tsv"), delimiter="\t"):
            if row["group"] != "unplaced_pass" or row["kind_event"] != "SNP":
                continue
            k, cid = channel(row), row["candidate_id"]
            assert k is not None, (run, cid)              # every call has a usable context
            assert cid not in ids, (run, cid)
            ids.add(cid)
            c[k] += 1
            if cid in seen:
                assert seen[cid][0] == k, (cid, seen[cid], k)   # same channel on every platform
                seen[cid][1].append(plat)
            else:
                seen[cid] = (k, [plat])
        o = old[run]
        assert int(o["n"]) == sum(c.values()) and all(int(o[k]) == c.get(k, 0) for k in CHANNELS), run   # = fig_3.3_sbs96.tsv
        summed.update(c)
        spec.append([tumor, plat, run, sum(c.values()), 0] + [c.get(k, 0) for k in CHANNELS])
        cos.append([tumor, plat, sum(c.values()), f"{cosine(c, e18[tumor]['truth']):.3f}", f"{cosine(c, e18[tumor]['germline']):.3f}", f"{uv(c):.3f}"])
    u = Counter(v[0] for v in seen.values())
    nplat = Counter(len(v[1]) for v in seen.values())
    assert sum(u.values()) == len(seen) and sum(n * k for k, n in nplat.items()) == sum(summed.values())
    spec.append([tumor, "union of three platforms", "union", len(seen), 0] + [u.get(k, 0) for k in CHANNELS])
    spec.append([tumor, "sum of three platforms", "sum", sum(summed.values()), 0] + [summed.get(k, 0) for k in CHANNELS])
    for name, c in (("union of three platforms", u), ("sum of three platforms", summed)):
        cos.append([tumor, name, sum(c.values()), f"{cosine(c, e18[tumor]['truth']):.3f}", f"{cosine(c, e18[tumor]['germline']):.3f}", f"{uv(c):.3f}"])
    t, g = e18[tumor]["truth"], e18[tumor]["germline"]
    cos.append([tumor, "reference: chr1 somatic truth", sum(t.values()), "1.000", f"{cosine(t, g):.3f}", f"{uv(t):.3f}"])
    cos.append([tumor, "reference: matched-normal germline", sum(g.values()), f"{cosine(g, t):.3f}", "1.000", f"{uv(g):.3f}"])
    md_n[tumor] = (len(seen), sum(summed.values()), nplat, u, summed)
    for cid, (k, ps) in sorted(seen.items(), key=lambda x: (int(x[0].split(":")[0]), int(x[0].split(":")[1]), x[0])):
        calls.append([tumor, cid, k, len(ps), ",".join(ps)])


def write(name, head, rows):
    with open(HERE / name, "w") as fo:
        w = csv.writer(fo, delimiter="\t", lineterminator="\n")
        w.writerow(head)
        w.writerows(rows)


write("offref_union_sbs96.tsv", ["tumor", "platform", "run", "n", "no_usable_context"] + CHANNELS, spec)
write("offref_union_cosine.tsv", ["tumor", "set", "n", "cosine_to_truth", "cosine_to_normal_germline", "uv_type_ct_share"], cos)
write("offref_union_calls.tsv", ["tumor", "candidate_id", "sbs96_channel", "n_platforms", "platforms"], calls)

L = ["# Graph-coordinate SNV PASS calls on chr1: SBS96 over the union of the three platforms", "",
     "Generated by `offref_union_sbs96.py`. Six-tumor release models, HPRC v2.1, default output; the 935 calls of Response Table 3.10. A call is "
     "identified by graph node, offset and allele; a call PASS on two or three platforms is counted once in the union.", "",
     "| chr1 | distinct calls (union) | calls summed over platforms | on 1 / 2 / 3 platforms | cosine to chr1 truth, union (sum) | cosine to normal germline, union (sum) | UV-type C>T share, union (sum) |", "|---|---|---|---|---|---|---|"]
for tumor, (n, s, nplat, u, sm) in md_n.items():
    t, g = e18[tumor]["truth"], e18[tumor]["germline"]
    L.append(f"| {tumor} | {n} | {s} | {nplat.get(1, 0)} / {nplat.get(2, 0)} / {nplat.get(3, 0)} | {cosine(u, t):.3f} ({cosine(sm, t):.3f}) | {cosine(u, g):.3f} ({cosine(sm, g):.3f}) | {uv(u):.3f} ({uv(sm):.3f}) |")
L += ["", "## chr1 SBS96 counts, union of three platforms", "", "| channel | " + " | ".join(TUMORS) + " |", "|---|---|---|---|"]
for k in CHANNELS:
    L.append(f"| {k} | " + " | ".join(str(md_n[t][3].get(k, 0)) for t in TUMORS) + " |")
L.append("| **total** | " + " | ".join(str(md_n[t][0]) for t in TUMORS) + " |")
L += ["", "## chr1 counts by substitution class, union (sum over platforms)", "", "| class | " + " | ".join(TUMORS) + " |", "|---|---|---|---|"]
for cl in CLASSES:
    L.append(f"| {cl} | " + " | ".join(f"{sum(v for k, v in md_n[t][3].items() if k[2:5] == cl)} ({sum(v for k, v in md_n[t][4].items() if k[2:5] == cl)})" for t in TUMORS) + " |")
L += ["", "## Checks", "", "- The nine call sets' counts per channel equal `ver4_20261123/offref/fig_3.3_sbs96.tsv`.",
      "- A call seen on several platforms has the same channel on each; every call has a usable context."]
(HERE / "offref_union_sbs96.md").write_text("\n".join(L) + "\n")
print("\n".join(L[:9]))
