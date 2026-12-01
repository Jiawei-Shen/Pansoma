"""Merged GRCh38 regions (locus +- 600 bp) of every INDEL call (unplaced PASS, ctrl_tp, ctrl_fp) of the three HG008T
INDEL call sets (m6indel__HG008T_*), for the remote HG008-N-D fetch (copy of ver4 offref e9i/regions.py)."""
import csv
import os
import sys
from pathlib import Path
csv.field_size_limit(sys.maxsize)
D = Path(os.environ["E9C_RUNS"])
iv = []
for run in sorted(D.glob("m6indel__HG008T_*")):
    for r in csv.DictReader(open(run / "calls.tsv"), delimiter="\t"):
        if r["group"] in ("unplaced_pass", "ctrl_tp", "ctrl_fp") and r["kind_event"] in ("INS", "DEL") and r.get("locus_chrom"):
            iv.append((r["locus_chrom"], max(0, int(r["locus_lo"]) - 600), int(r["locus_hi"]) + 600))
iv.sort()
m = []
for c, a, b in iv:
    if m and m[-1][0] == c and a <= m[-1][2]:
        m[-1][2] = max(m[-1][2], b)
    else:
        m.append([c, a, b])
Path(os.environ["WORK"], "regions.bed").write_text("".join(f"{c}\t{a}\t{b}\n" for c, a, b in m))
print(len(iv), "loci ->", len(m), "regions")
