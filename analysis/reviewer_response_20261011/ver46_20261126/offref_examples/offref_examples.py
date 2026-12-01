#!/usr/bin/env python3
"""Candidate examples of graph-coordinate (off-reference) SNV PASS calls consistent with a somatic origin (2026-11-29).

Every distinct chr1 graph-coordinate SNV PASS call of Response Table 3.10 (six-tumor release models, HPRC v2.1, default
output; 935 calls, 832 distinct per tumor) with, on at least one platform, BOTH tumor-only assembly support and the
read criterion (no matched-normal ALT read, >= 5 normal REF reads, >= 2 tumor ALT reads). Reads only the existing
per-call files of ver4_20261123/offref (definitions in its table_3_10.py); nothing is recomputed.
Per call: platforms with a PASS call, allele fraction and somatic probability per platform, assembly class and read
class per platform, matched-normal / tumor read counts, GRCh38 locus of the surrounding bubble, CHM13 position, the
number of HPRC haplotypes through the node, haplotypes carrying the ALT, repeat context and SBS96 channel.
Writes offref_examples.tsv / .md next to this script.
"""
import csv
import glob
import gzip
import sys
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
V4 = HERE.parents[1] / "ver4_20261123" / "offref"
X4 = Path("/scratch/jshen/data/reviewer_experiments_20261013/ver4_20261123/offref")
sys.path.insert(0, str(HERE.parent / "offref_union"))
csv.field_size_limit(sys.maxsize)
TUMORS = {"HG008T": [("Illumina", "m6np__HG008T_Illumina__vcf_chr1"), ("PacBio HiFi", "m6np__HG008T_PacBio__vcf_chr1"), ("ONT", "m6np__HG008T_ONT__vcf_chr1")],
          "COLO829T": [("Illumina", "m6np__COLO829T_Illumina__vcf_chr1"), ("Fiber-seq", "m6np__COLO829T_fiberseq__vcf_chr1"), ("ONT", "m6np__COLO829T_ONT__vcf_chr1")],
          "HCC1395T": [("Illumina", "m6np__HCC1395T_Illumina__vcf_chr1"), ("PacBio HiFi", "m6np__HCC1395T_PacBio__vcf_chr1"), ("ONT", "m6np__HCC1395T_ONT__vcf_chr1")]}
READS = {"HG008T": "PacBio HiFi (HG008-N / HG008-T)", "COLO829T": "ONT (COLO829BL / COLO829T)", "HCC1395T": "PacBio HiFi (HCC1395-BL / HCC1395)"}
ASM = {"germline": "normal", "tumor_only": "tumor-only"}
COMP = str.maketrans("ACGT", "TGCA")


def channel(row):
    ref, alt = row["evref"], row["evalt"]
    ctx, site = row.get("ref_graph") or "", row.get("ref_graph_site") or ""
    if not ctx or "-" not in site:
        return ""
    s = int(site.split("-")[0])
    if s < 1 or s + 1 >= len(ctx):
        return ""
    tri = (ctx[s - 1] + ref + ctx[s + 1]).upper()
    if ref in "GA":
        tri, ref, alt = tri.translate(COMP)[::-1], ref.translate(COMP), alt.translate(COMP)
    return f"{tri[0]}[{ref}>{alt}]{tri[2]}"


asm = defaultdict(dict)
for r in csv.DictReader(gzip.open(V4 / "EXP/per_call.tsv.gz", "rt"), delimiter="\t"):
    if r["group"] == "unplaced_pass":
        asm[r["run"]][r["candidate_id"]] = r
rd = defaultdict(dict)
for f in sorted(glob.glob(str(X4 / "e9i/out/*.tsv"))):
    run = Path(f).name.split(".")[0]
    for r in csv.DictReader(open(f), delimiter="\t"):
        if r["group"] == "unplaced_pass":
            rd[run][r["candidate_id"]] = r


def rclass(r):
    if r["status"] == "ALT in normal":
        return "ALT in normal"
    if r["status"] == "absent from normal" and int(r.get("tumor_alt") or 0) >= 2:
        return "no normal ALT"
    return "other"


rows = []
for tumor, plats in TUMORS.items():
    calls = defaultdict(dict)                      # candidate id -> platform -> record
    for plat, run in plats:
        proj = {r["candidate_id"]: r for r in csv.DictReader(open(X4 / "r34/e9a" / run / "projected.tsv"), delimiter="\t") if r["filter"] == "PASS"}
        for c in csv.DictReader(open(X4 / "DATA/runs" / run / "calls.tsv"), delimiter="\t"):
            if c["group"] != "unplaced_pass" or c["kind_event"] != "SNP":
                continue
            cid = c["candidate_id"]
            calls[cid][plat] = {"c": c, "a": asm[run][cid], "r": rd[run][cid], "p": proj.get(cid)}
    assert sum(len(v) for v in calls.values()) == {"HG008T": 310, "COLO829T": 300, "HCC1395T": 325}[tumor]
    for cid, per in calls.items():
        both = [p for p, x in per.items() if x["a"]["asm"] == "tumor_only" and rclass(x["r"]) == "no normal ALT"]
        if not both:
            continue
        first = per[both[0]]
        c, r, p = first["c"], first["r"], first["p"]
        order = [pl for pl, _ in plats]
        cell = lambda fn: " / ".join(fn(per[pl]) if pl in per else "–" for pl in order)
        rows.append({
            "tumor": tumor, "candidate_id": cid, "node": c["node"], "offset": c["start"], "ref": c["evref"], "alt": c["evalt"],
            "platforms_pass": len(per), "platforms_tumor_only_and_no_normal_alt": len(both),
            "af (Illumina / PacBio / ONT)": cell(lambda x: f"{float(x['c']['af']):.2f}"),
            "p_somatic": cell(lambda x: f"{float(x['c']['p_somatic']):.2f}"),
            "assembly": cell(lambda x: ASM.get(x["a"]["asm"], x["a"]["asm"])),
            "reads": cell(lambda x: rclass(x["r"])),
            "normal_alt": r["normal_alt"], "normal_ref": r["normal_ref"], "tumor_alt": r["tumor_alt"], "tumor_ref": r["tumor_ref"],
            "read_platform": READS[tumor],
            "grch38_locus": c["locus_chrom"] + ":" + c["locus_lo"] + "-" + c["locus_hi"], "locus_status": c["locus_status"],
            "locus_bp": int(c["locus_hi"]) - int(c["locus_lo"]) if c["locus_lo"] and c["locus_hi"] else "",
            "chm13": (p["chm13_chrom"] + ":" + p["chm13_pos"]) if p and p["chm13_pos"] else "", "chm13_class": p["chm13_class"] if p else "",
            "proj_class": p["proj_class"] if p else "", "branch_len": p["branch_len"] if p else "",
            "node_path_count": c["node_path_count"], "hprc_haps_with_alt": first["a"]["hprc_gA"], "alt_in_graph": first["a"]["ingraph_gA"],
            "homopolymer": c["homopolymer"], "str_unit": c["str_unit"], "sbs96": channel(c),
            "ref_context": c["ref_graph"], "alt_context": c["alt_graph"] or c["alt_read"]})
rows.sort(key=lambda r: (-r["platforms_tumor_only_and_no_normal_alt"], -r["platforms_pass"], r["tumor"], -int(r["tumor_alt"] or 0)))
with open(HERE / "offref_examples.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t")
    w.writeheader()
    w.writerows(rows)
L = ["# Graph-coordinate SNV PASS calls with tumor-only assembly support and no matched-normal ALT read (chr1)", "",
     f"Generated by `offref_examples.py`. {len(rows)} distinct calls (HG008T {sum(r['tumor'] == 'HG008T' for r in rows)}, COLO829T {sum(r['tumor'] == 'COLO829T' for r in rows)}, "
     f"HCC1395T {sum(r['tumor'] == 'HCC1395T' for r in rows)}). Platform order: Illumina / PacBio HiFi or Fiber-seq / ONT; – = no PASS call on that platform.", "",
     "| chr1 tumor | call (node:offset:REF>ALT) | PASS on | AF | somatic probability | assembly | reads | normal ALT / REF reads | tumor ALT / REF reads | GRCh38 locus (bubble) | CHM13 | haplotypes through node (of 464) | HPRC haplotypes with ALT | homopolymer | SBS96 |", "|---|" + "---|" * 14]
for r in rows:
    L.append(f"| {r['tumor']} | {r['node']}:{r['offset']}:{r['ref']}>{r['alt']} | {r['platforms_pass']} | {r['af (Illumina / PacBio / ONT)']} | {r['p_somatic']} | {r['assembly']} | {r['reads']} | "
             f"{r['normal_alt']} / {r['normal_ref']} | {r['tumor_alt']} / {r['tumor_ref']} | {r['grch38_locus']} ({r['locus_status']}, {r['locus_bp']} bp) | {r['chm13'] or '–'} | "
             f"{r['node_path_count']} | {r['hprc_haps_with_alt'] or '–'} | {r['homopolymer']} | {r['sbs96']} |")
(HERE / "offref_examples.md").write_text("\n".join(L) + "\n")
print("\n".join(L))
