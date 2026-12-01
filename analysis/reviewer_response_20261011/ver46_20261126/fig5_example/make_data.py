#!/usr/bin/env python3
"""Data of the graph-coordinate example for main Figure 5 (2026-11-29): HCC1395T call 4379492:231:SNP:G>A (HPRC v2.1).

The call (Response Table 3.10; PASS on Illumina, PacBio HiFi and ONT; tumor-only assembly support and no matched-normal
ALT read on all three) lies in a 2,111-bp sequence that 463 of 464 graph haplotypes carry and GRCh38 lacks, between
GRCh38 nodes 4379444 (chr1:87,046,710-87,046,755) and 4379564 (chr1:87,046,756-87,046,757).
Three views of the same site, as in the original figure (GRCh38 / matched-normal haplotype / graph node):
  1 GRCh38      HCC1395 and HCC1395-BL PacBio HiFi reads as aligned to GRCh38 by the data provider, around the
                insertion point (the branch is a 2,111-bp insertion at chr1:87,046,752 in half of the reads and a soft clip at
                chr1:87,046,719 / 87,046,987 in the others; the SNV has no GRCh38 coordinate)
  2 haplotype   the same reads (all primary reads over chr1:87,046,255-87,047,255) realigned with minimap2 2.28
                -ax map-hifi to the matched-normal haplotype HCC1395-BL hifiasm hap1 (h1tg000018l, site +- 6 kb)
  3 graph       the reads vg Giraffe aligned through node 4379492 (sorted GAM of the three platforms, the alignments
                Pansoma's tensors are built from), drawn from the alignment edits against the node sequences
Writes (next to this script) graph_nodes.tsv, branch.fa, pileups.json, counts.md; reads, local references and BAMs
(also usable in IGV-Web) under OUT.

usage (from the repository root): /wanglab/jshen/anaconda3/bin/python analysis/.../fig5_example/make_data.py
"""
import json
import os
import subprocess
import sys
from collections import Counter
from pathlib import Path

import pysam

HERE = Path(__file__).resolve().parent
REPO = Path("/scratch/jshen/Github/Pansoma")
sys.path.insert(0, str(REPO))
sys.path.insert(0, str(REPO / "analysis/reviewer_response_20261011/ver4_20261123/offref/code"))
import e9c_lib as L  # noqa: E402
from indexed_gam_pipeline_v4 import gam_reader as G  # noqa: E402

OUT = Path("/scratch/jshen/data/reviewer_experiments_20261013/ver46_20261126/fig5_example")
MINIMAP2 = "/opt/apps/minimap2/2.28/minimap2"
GRCH38 = "/scratch/jshen/data/HapMap/GCA_000001405.15_GRCh38_no_alt_analysis_set.fasta"
NODE, OFFSET, REF, ALT = 4379492, 231, "G", "A"
LEFT, RIGHT = 4379444, 4379564            # GRCh38 nodes on either side of the branch
INS1 = 87046755                           # last GRCh38 base (1-based) before the branch
HALF = 34                                 # bases shown on either side
C = "/scratch/jshen/data/CASTLE"
BAMS = {"tumor": (f"{C}/HCC1395/PacBio/HCC1395.GRCh38.bam", str(REPO / "tmp/r33_hcc1395_20261104/e9i/idx/HCC1395.GRCh38.bam.bai")),
        "normal": (f"{C}/HCC1395-BL/PacBio/HCC1395-BL.GRCh38.bam", None)}
GAMS = {"Illumina": f"{C}/HCC1395/Illumina/vg_hprc_v2.1_d46/HCC1395T_Illumina_hprc-v2.1-d46_vg.sorted.gam",
        "PacBio HiFi": f"{C}/HCC1395/PacBio/vg_hprc_v2.1_d46/HCC1395T_PacBio_hprc-v2.1-d46_vg.sorted.gam",
        "ONT": f"{C}/HCC1395/ONT/vg_hprc_v2.1_d46/HCC1395T_ONT_hprc-v2.1-d46_vg.sorted.gam"}
HAP = (f"{C}/HCC1395-BL/PacBio_hifiasm/HCC1395BL_hifiasm_hap1.fa.gz", "h1tg000018l", 35133544)   # 0-based site (E9d PAF hit + 50)
COMP = str.maketrans("ACGTN", "TGCAN")


def rc(s):
    return s.translate(COMP)[::-1]


# ---- graph neighbourhood ------------------------------------------------------------------------------------------
g = L.Graph("d46")
g.focus("chr1")
ids = list(range(4379430, 4379581))
seqs = {n: s for n, s in g.seqs(ids).items() if s}
rows, succ = [], {}
for n in sorted(seqs):
    succ[n] = [y >> 1 for y in g.succ(2 * n) if not y & 1]
    c = g.ref_coord(n) if g.on_ref(n) else None
    rows.append([n, len(seqs[n]), g.path_count(n), int(g.on_ref(n)), f"{c[0]}:{c[1] + 1}-{c[2]}" if c else "", ",".join(map(str, succ[n])), seqs[n]])
with open(HERE / "graph_nodes.tsv", "w") as f:
    f.write("node\tlength\thaplotypes_of_464\ton_GRCh38\tGRCh38_1based\tsuccessors\tsequence\n")
    f.writelines("\t".join(map(str, r)) + "\n" for r in rows)
assert seqs[NODE][OFFSET] == REF and RIGHT in succ[LEFT]          # GRCh38 skips the branch


def major_walk(a, b):
    """Nodes from a to b following, at every fork, the successor carried by most haplotypes (not the GRCh38 shortcut)."""
    walk, n = [a], a
    while n != b:
        nxt = [x for x in succ[n] if not (n == LEFT and x == RIGHT)]
        n = max(nxt, key=lambda x: g.path_count(x))
        walk.append(n)
    return walk


walk = major_walk(4379438, 4379568)
start, pos = {}, 0
for n in walk:
    start[n] = pos
    pos += len(seqs[n])
branch = "".join(seqs[n] for n in walk)
branch_len = start[RIGHT] - (start[LEFT] + len(seqs[LEFT]))
assert NODE in start and branch_len == 2111, branch_len
site_b = start[NODE] + OFFSET
OUT.mkdir(parents=True, exist_ok=True)
(HERE / "branch.fa").write_text(f">HPRCv2.1_chr1_branch_nodes_{walk[0]}_{walk[-1]} major-allele walk; site {NODE}:{OFFSET} at {site_b + 1} (1-based)\n"
                                + "\n".join(branch[i:i + 80] for i in range(0, len(branch), 80)) + "\n")
with open(HERE / "branch_nodes.tsv", "w") as f:
    f.write("node\tbranch_start_1based\tbranch_end\tlength\thaplotypes_of_464\ton_GRCh38\n")
    f.writelines(f"{n}\t{start[n] + 1}\t{start[n] + len(seqs[n])}\t{len(seqs[n])}\t{g.path_count(n)}\t{int(g.on_ref(n))}\n" for n in walk)


# ---- pile-ups -----------------------------------------------------------------------------------------------------
def bam_pileup(bam, contig, w0, w1, refseq, index=None):
    """Reads over [w0, w1) (0-based): per read first / last window column, mismatches, deletions, insertions."""
    reads = []
    a = pysam.AlignmentFile(bam, index_filename=index) if index else pysam.AlignmentFile(bam)
    for r in a.fetch(contig, w0, w1):
        if r.is_unmapped or r.is_secondary or r.query_sequence is None:
            continue
        q, rp, qp = r.query_sequence, r.reference_start, 0
        mm, dels, ins, cols, clip = {}, [], {}, [], {}
        ops = r.cigartuples
        for k, (op, ln) in enumerate(ops):
            if op in (0, 7, 8):
                for i in range(max(rp, w0), min(rp + ln, w1)):
                    cols.append(i - w0)
                    b = q[qp + i - rp]
                    if b != refseq[i - w0]:
                        mm[i - w0] = b
                rp += ln
                qp += ln
            elif op == 1:
                if w0 <= rp <= w1:
                    ins[rp - w0] = ins.get(rp - w0, 0) + ln
                qp += ln
            elif op in (2, 3):
                for i in range(max(rp, w0), min(rp + ln, w1)):
                    cols.append(i - w0)
                    dels.append(i - w0)
                rp += ln
            elif op == 4:
                if w0 <= rp <= w1 and ln >= 20:
                    clip[rp - w0] = [ln, "left" if k == 0 else "right"]
                qp += ln
        if cols or ins:
            lo = min(cols) if cols else min(ins)
            hi = max(cols) if cols else min(ins)
            reads.append(dict(name=r.query_name, lo=lo, hi=hi, rev=bool(r.is_reverse), mapq=r.mapping_quality, mm=mm, dels=dels, ins=ins, clip=clip,
                              supp=bool(r.is_supplementary)))
    return reads


def gam_pileup(gam, w0, w1):
    """Reads vg Giraffe aligned through NODE: columns in branch coordinates [w0, w1), from the alignment edits."""
    reads = []
    for al in G.open_gams(gam).fetch([NODE]):
        mm, dels, ins, cols = {}, [], {}, []
        rev = None
        nmap = len(al.path.mapping)
        for mi, m in enumerate(al.path.mapping):
            n = m.position.node_id
            if n not in start:
                continue
            ln, mrev, o = len(seqs[n]), m.position.is_reverse, m.position.offset
            if n == NODE:
                rev = mrev
            for ei, e in enumerate(m.edit):
                f, t = e.from_length, e.to_length
                edge = (mi == 0 and ei == 0) or (mi == nmap - 1 and ei == len(m.edit) - 1)
                def col(k):                       # branch column of the k-th node base of this edit
                    x = o + k
                    return start[n] + (ln - 1 - x if mrev else x)
                if f and f == t:
                    for k in range(f):
                        c = col(k)
                        if w0 <= c < w1:
                            cols.append(c - w0)
                            if e.sequence:
                                b = e.sequence[k]
                                mm[c - w0] = b.translate(COMP) if mrev else b
                elif f and not t:
                    for k in range(f):
                        c = col(k)
                        if w0 <= c < w1:
                            cols.append(c - w0)
                            dels.append(c - w0)
                elif t and not f:
                    if not edge:                  # an insertion inside the read (soft clips at the read ends are not drawn)
                        c = col(0) + (1 if mrev else 0)
                        if w0 <= c <= w1:
                            ins[c - w0] = ins.get(c - w0, 0) + t
                else:                             # f != t, both > 0: substitution of unequal length
                    for k in range(f):
                        c = col(k)
                        if w0 <= c < w1:
                            cols.append(c - w0)
                            if k < t:
                                b = e.sequence[k]
                                mm[c - w0] = b.translate(COMP) if mrev else b
                            else:
                                dels.append(c - w0)
                o += f
        if cols:
            reads.append(dict(name=al.name, lo=min(cols), hi=max(cols), rev=bool(rev), mapq=al.mapping_quality, mm=mm, dels=dels, ins=ins, clip={}, supp=False))
    return reads


def site_counts(reads, col, ref, alt):
    c = Counter()
    for r in reads:
        if not (r["lo"] <= col <= r["hi"]):
            continue
        b = r["mm"].get(col) or r["mm"].get(str(col))
        c["del" if col in r["dels"] else alt if b == alt else "other" if b else ref] += 1
    return dict(c)


views, counts = {}, []
# view 3: graph
w0, w1 = site_b - HALF, site_b + HALF + 1
ref3 = branch[w0:w1]
bounds = [(n, max(start[n], w0) - w0, min(start[n] + len(seqs[n]), w1) - w0) for n in walk if start[n] < w1 and start[n] + len(seqs[n]) > w0]
tracks = {}
for plat, gam in GAMS.items():
    rd = gam_pileup(gam, w0, w1)
    tracks[f"HCC1395 tumor, {plat}"] = rd
    counts.append(("graph", f"tumor {plat}", len(rd), site_counts(rd, HALF, REF, ALT)))
    print("graph", plat, len(rd), counts[-1][3], flush=True)
views["graph"] = dict(title=f"HPRC v2.1 graph, node {NODE}", ref=ref3, site=HALF, x_label=f"node {NODE} offset", x0=OFFSET - HALF,
                      node_bounds=bounds, tracks=tracks)

# view 1: GRCh38 (window centred on the insertion point)
fa = pysam.FastaFile(GRCH38)
GC1 = 87046740                           # window centre (1-based): shows the reads' clip point (87,046,719) and insertion point (87,046,752)
g0, g1 = GC1 - 1 - HALF, GC1 + HALF
ref1 = fa.fetch("chr1", g0, g1).upper()
tracks = {}
summary = {}
for who, (bam, idx) in BAMS.items():
    rd = bam_pileup(bam, "chr1", g0, g1, ref1, idx)
    big = sum(1 for r in rd if any(v >= 1000 for v in r["ins"].values()))
    clipped = sum(1 for r in rd if r["clip"])
    tracks[f"HCC1395{'-BL normal' if who == 'normal' else ' tumor'}, PacBio HiFi"] = rd
    # how each read represents the branch on GRCh38: an insertion (reads spanning it) or a clip of >= 500 bases (reads ending in it)
    a = pysam.AlignmentFile(bam, index_filename=idx) if idx else pysam.AlignmentFile(bam)
    how = Counter()
    for r in a.fetch("chr1", g0, g1):
        if r.is_unmapped or r.is_secondary:
            continue
        ct = r.cigartuples
        if any(op == 1 and ln >= 1000 for op, ln in ct):
            how["insertion"] += 1
        elif ct[0][0] in (4, 5) and ct[0][1] >= 500:
            how[f"clipped at chr1:{r.reference_start + 1:,}"] += 1
        elif ct[-1][0] in (4, 5) and ct[-1][1] >= 500:
            how[f"clipped at chr1:{r.reference_end:,}"] += 1
        else:
            how["other"] += 1
    summary[who] = dict(how)
    counts.append(("GRCh38", who, len(rd), dict(how)))
    print("GRCh38", who, len(rd), counts[-1][3], flush=True)
views["GRCh38"] = dict(title="GRCh38", ref=ref1, site=None, junction=INS1 - g0, x_label="chr1 position", x0=g0 + 1, tracks=tracks, summary=summary)

# view 2: matched-normal haplotype (reads over the locus realigned to the haplotype)
hapfa, ctg, hsite = HAP
hf = pysam.FastaFile(hapfa)
h0 = hsite - 6000
local = hf.fetch(ctg, h0, hsite + 6001).upper()
assert local[6000] == REF, local[5990:6011]
ref_name = f"HCC1395BL_hap1_{ctg}_{h0 + 1}_{hsite + 6001}"
(OUT / "hap1_local.fa").write_text(f">{ref_name}\n" + "\n".join(local[i:i + 80] for i in range(0, len(local), 80)) + "\n")
pysam.faidx(str(OUT / "hap1_local.fa"))
(OUT / "branch.fa").write_text((HERE / "branch.fa").read_text())
pysam.faidx(str(OUT / "branch.fa"))
tracks = {}
for who, (bam, idx) in BAMS.items():
    a = pysam.AlignmentFile(bam, index_filename=idx) if idx else pysam.AlignmentFile(bam)
    seen, fq = set(), OUT / f"{who}_hifi_locus.fa"
    with open(fq, "w") as f:
        for r in a.fetch("chr1", 87046255, 87047255):
            if r.is_unmapped or r.is_secondary or r.is_supplementary or r.query_name in seen or r.query_sequence is None:
                continue
            seen.add(r.query_name)
            f.write(f">{r.query_name}\n{rc(r.query_sequence) if r.is_reverse else r.query_sequence}\n")
    # the slice of the provider's GRCh38 alignments, for IGV
    sl = OUT / f"{who}_hifi.GRCh38_slice.bam"
    with pysam.AlignmentFile(str(sl), "wb", template=a) as o:
        for r in a.fetch("chr1", 87045755, 87047755):
            o.write(r)
    pysam.index(str(sl))
    for tag, ref_fa in (("hap1", OUT / "hap1_local.fa"), ("branch", OUT / "branch.fa")):
        sam = OUT / f"{who}_hifi.{tag}.sam"
        with open(sam, "w") as f:
            subprocess.run([MINIMAP2, "-ax", "map-hifi", "-t", "4", str(ref_fa), str(fq)], stdout=f, stderr=subprocess.DEVNULL, check=True)
        pysam.sort("-o", str(OUT / f"{who}_hifi.{tag}.bam"), str(sam))
        pysam.index(str(OUT / f"{who}_hifi.{tag}.bam"))
        os.remove(sam)
    rd = bam_pileup(str(OUT / f"{who}_hifi.hap1.bam"), ref_name, 6000 - HALF, 6000 + HALF + 1, local[6000 - HALF:6000 + HALF + 1])
    tracks[f"HCC1395{'-BL normal' if who == 'normal' else ' tumor'}, PacBio HiFi"] = rd
    counts.append(("haplotype", who, len(rd), site_counts(rd, HALF, REF, ALT)))
    print("haplotype", who, len(seen), "reads realigned;", len(rd), counts[-1][3], flush=True)
views["haplotype"] = dict(title=f"Matched-normal haplotype (HCC1395-BL hap1, {ctg})", ref=local[6000 - HALF:6000 + HALF + 1], site=HALF,
                          x_label=f"{ctg} position", x0=hsite - HALF + 1, tracks=tracks)
assert views["haplotype"]["ref"] == views["graph"]["ref"], (views["haplotype"]["ref"], views["graph"]["ref"])   # same sequence in the normal haplotype and on the graph

meta = dict(call=f"{NODE}:{OFFSET}:SNP:{REF}>{ALT}", tumor="HCC1395T", graph="HPRC v2.1 (d46)", branch_bp=branch_len, node_len=len(seqs[NODE]),
            node_haplotypes=g.path_count(NODE), left=dict(node=LEFT, grch38="chr1:87,046,710-87,046,755"), right=dict(node=RIGHT, grch38="chr1:87,046,756-87,046,757"),
            chm13="chr1:86,888,483", walk=walk, node_branch_offset=start[NODE] - (start[LEFT] + len(seqs[LEFT])), site_branch_1based=site_b + 1, out=str(OUT))
(HERE / "pileups.json").write_text(json.dumps(dict(meta=meta, views=views)) + "\n")
with open(HERE / "counts.md", "w") as f:
    f.write("| view | reads | reads over the window | at the site |\n|---|---|---|---|\n")
    f.writelines(f"| {v} | {w} | {n} | {c} |\n" for v, w, n, c in counts)
print(open(HERE / "counts.md").read())
