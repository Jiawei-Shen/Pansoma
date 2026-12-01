#!/usr/bin/env python3
"""Every graph-coordinate INDEL PASS call of the three tumors by node class and assembly class, and the calls on nodes
off the GRCh38 path that the assemblies place in the tumor only (no read criterion). 2026-11-29.
Node class: offref_examples/node_class.json (node on the GRCh38 path or not; for a node off the path, the GRCh38 bases
between its nearest GRCh38 nodes on either side and the length of the branch between them).
Writes indel_offref_all.md, indel_offref_all.tsv."""
import csv
import glob
import gzip
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
csv.field_size_limit(sys.maxsize)
nc = json.load(open(HERE.parent / "offref_examples/node_class.json"))["INDEL"]
B = Path("/scratch/jshen/data/reviewer_experiments_20261013/ver46_20261126/offref_indel")
RUNS = [l.split() for l in open(HERE / "runs.txt")]
ORDER = {"HG008T": ["Illumina", "PacBio_HiFi", "ONT"], "COLO829T": ["Illumina", "Fiber-seq", "ONT"], "HCC1395T": ["Illumina", "PacBio_HiFi", "ONT"]}
asm = defaultdict(dict)
for r in csv.DictReader(gzip.open(HERE / "EXP/per_call.tsv.gz", "rt"), delimiter="\t"):
    if r["group"] == "unplaced_pass":
        asm[r["run"]][r["candidate_id"]] = r
rd = defaultdict(dict)
for f in sorted(glob.glob(str(B / "e9i/out/*.tsv"))):
    run = Path(f).name.split(".")[0]
    for r in csv.DictReader(open(f), delimiter="\t"):
        if r["group"] == "unplaced_pass":
            rd[run][r["candidate_id"]] = r
per = defaultdict(dict)
for name, vdir, t, pl in RUNS:
    for c in csv.DictReader(open(B / "DATA/runs" / name / "calls.tsv"), delimiter="\t"):
        if c["group"] == "unplaced_pass" and c["kind_event"] in ("INS", "DEL"):
            per[(t, c["candidate_id"])][pl] = dict(c=c, a=asm[name][c["candidate_id"]]["asm"], r=rd[name].get(c["candidate_id"]))


def node_class(cls, br):
    if cls == "on GRCh38 node":
        return "on the GRCh38 path"
    if cls.startswith("off GRCh38: inserted"):
        return "inserted sequence, 1-2 bp" if br <= 2 else "inserted sequence, 3-19 bp" if br < 20 else "inserted sequence, >= 20 bp"
    if "1-bp alternative" in cls:
        return "1-bp alternative base"
    return "other alternative sequence"


def asm_class(p):
    a = {x["a"] for x in p.values()}
    return "normal" if "germline" in a else "tumor-only" if "tumor_only" in a else "neither"


CL = ["inserted sequence, >= 20 bp", "inserted sequence, 3-19 bp", "inserted sequence, 1-2 bp", "other alternative sequence", "1-bp alternative base", "on the GRCh38 path"]
tab, rows = defaultdict(Counter), []
for (t, cid), p in per.items():
    cls, gap, br, pc = nc[f"{t}|{cid}"]
    k, a = node_class(cls, br), asm_class(p)
    tab[(t, k)][a] += 1
    tab[("all", k)][a] += 1
    x = next((v for v in p.values() if v["a"] == "tumor_only"), next(iter(p.values())))
    c, r = x["c"], x["r"] or {}
    ev = c["evref"] or c["evalt"]
    na, nr, ta, tr = (int(r.get(q) or 0) for q in ("normal_alt", "normal_ref", "tumor_alt", "tumor_ref"))
    rows.append(dict(tumor=t, call=":".join(cid.split(":")[:2]), event=f"{c['kind_event']} {len(ev)} bp" + (f" ({ev})" if len(ev) <= 6 else ""), node_class=k,
                     inserted_or_branch_bp="" if br is None else br, grch38_bp_between_anchors="" if gap is None else gap, assembly=a,
                     platforms="+".join(pl.replace("_", " ") for pl in ORDER[t] if pl in p), af=" / ".join(f"{float(p[pl]['c']['af']):.2f}" for pl in ORDER[t] if pl in p),
                     p_somatic=" / ".join(f"{float(p[pl]['c']['p_somatic']):.2f}" for pl in ORDER[t] if pl in p),
                     normal_alt=na, normal_ref=nr, tumor_alt=ta, tumor_ref=tr,
                     normal_alt_fraction=f"{na / (na + nr):.2f}" if na + nr else "", tumor_alt_fraction=f"{ta / (ta + tr):.2f}" if ta + tr else "",
                     homopolymer=c["homopolymer"], str_unit=c["str_unit"], haplotypes_through_node=pc, grch38_locus=f"{c['locus_chrom']}:{c['locus_lo']}-{c['locus_hi']}", candidate_id=cid))
rows.sort(key=lambda r: (CL.index(r["node_class"]), r["assembly"] != "tumor-only", r["tumor"], float(r["normal_alt_fraction"] or 9)))
with open(HERE / "indel_offref_all.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t")
    w.writeheader()
    w.writerows(rows)
L = ["# Graph-coordinate INDEL PASS calls on chr1 by node class and assembly class (distinct calls; no read criterion)", "",
     "| chr1 node class | HG008T: normal / tumor-only / neither | COLO829T | HCC1395T | all three |", "|---|---|---|---|---|"]
for k in CL:
    L.append(f"| {k} | " + " | ".join(" / ".join(str(tab[(t, k)][a]) for a in ("normal", "tumor-only", "neither")) for t in ("HG008T", "COLO829T", "HCC1395T", "all")) + " |")
L.append("| total | " + " | ".join(" / ".join(str(sum(tab[(t, k)][a] for k in CL)) for a in ("normal", "tumor-only", "neither")) for t in ("HG008T", "COLO829T", "HCC1395T", "all")) + " |")
sel = [r for r in rows if r["assembly"] == "tumor-only" and r["node_class"] != "on the GRCh38 path"]
L += ["", f"## Calls on nodes off the GRCh38 path with tumor-only assembly support ({len(sel)})", "",
      "| chr1 tumor | call | event | node class (bp) | platforms | AF | normal ALT / REF (fraction) | tumor ALT / REF (fraction) | homopolymer | GRCh38 locus |", "|---|" + "---|" * 9]
for r in sel:
    L.append(f"| {r['tumor']} | {r['call']} | {r['event']} | {r['node_class']} ({r['inserted_or_branch_bp']}) | {r['platforms']} | {r['af']} | {r['normal_alt']} / {r['normal_ref']} ({r['normal_alt_fraction']}) | "
             f"{r['tumor_alt']} / {r['tumor_ref']} ({r['tumor_alt_fraction']}) | {r['homopolymer']} | {r['grch38_locus']} |")
(HERE / "indel_offref_all.md").write_text("\n".join(L) + "\n")
print("\n".join(L))
