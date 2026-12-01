#!/usr/bin/env python3
"""A fixed random sample of each normal's germline truth alleles, for counting their VAF in the tumor reads.

Sites: the germline truth of the labels and of germline_overlap/ (HG008-N dipcall, COLO829BL dipcall, HCC1395BL
DeepVariant hybrid QUAL >= 10), scope "bed" of germline_overlap: FILTER PASS or ".", chr1-22, the REF span (anchor
base included) inside one merged interval of the germline BED. Multi-ALT records are split; an allele is kept when it
is an SNV or an anchored insertion / deletion of at most 50 bp (truth_vaf/count_vaf.py's classes) and the normal's
genotype carries it. Zygosity = copies of the allele in the normal's genotype (het = 1, hom = 2).
Sample: N_SNV SNVs and N_INDEL INDELs (insertions and deletions together) per normal, numpy default_rng(SEED),
without replacement, written in genome order.

Writes per tumor into OUT: <TUMOR>.germline_sites.vcf.gz (one ALT per record, FILTER PASS; the input of count_vaf.py)
and <TUMOR>.germline_sites.tsv (CHROM, POS, REF, ALT, TYPE, NORMAL_ZYG), and sample_counts.json.

usage: sample_sites.py OUT [--n-snv 10000] [--n-indel 10000] [--seed 20261201]
"""
import argparse
import gzip
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "truth_vaf"))
from count_vaf import AUTOSOMES, classify, in_bed, read_bed  # noqa: E402

SETS = {
    "HG008T": ("/scratch/jshen/data/HG008_GIAB/dipcall_HG008N_GRCh38/HG008N_GRCh38_dipcall.dip.vcf.gz",
               "/scratch/jshen/data/HG008_GIAB/dipcall_HG008N_GRCh38/HG008N_GRCh38_dipcall.dip.bed"),
    "COLO829T": ("/scratch/qfu/COLO829BL_DSA/dipcall_hg38/dipcall_hg38.dip.vcf.gz",
                 "/scratch/qfu/COLO829BL_DSA/dipcall_hg38/dipcall_hg38.dip.bed"),
    "HCC1395T": ("/scratch/jshen/data/CASTLE/HCC1395/truth/HCC1395BL_germline_DeepVariant_hybrid_QUAL10.vcf.gz",
                 "/scratch/jshen/data/CASTLE/HCC1395/truth/HCC1395_germline_high-confidence-regions_QUAL10.bed"),
}
MAX_INDEL = 50


def alleles(vcf, bed):
    """Distinct (chrom, pos, ref, alt) -> (type, zygosity) of the scope, and the counts of what was left out."""
    keep, stats = {}, Counter()
    order = {c: i for i, c in enumerate(AUTOSOMES)}
    with gzip.open(vcf, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            t = line.rstrip("\n").split("\t")
            c, pos, ref, alts, filt = t[0], int(t[1]), t[3].upper(), t[4].upper().split(","), t[6]
            if c not in order:
                stats["off_chr1_22"] += 1
                continue
            if filt not in ("PASS", "."):
                stats["filter"] += 1
                continue
            gt = t[9].split(":")[0].replace("|", "/").split("/")
            for i, alt in enumerate(alts, 1):
                if alt in (".", "*") or alt.startswith("<"):
                    continue
                copies = gt.count(str(i))
                kind = classify(ref, alt)
                if kind == "OTHER":
                    stats["other_allele"] += 1
                elif abs(len(ref) - len(alt)) > MAX_INDEL:
                    stats["indel_over_50bp"] += 1
                elif copies == 0:
                    stats["not_in_genotype"] += 1
                elif not in_bed(bed, c, pos - 1, pos - 1 + len(ref)):
                    stats["outside_bed"] += 1
                else:
                    keep[(c, pos, ref, alt)] = (kind, "hom" if copies >= 2 else "het")
    return keep, stats, order


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("out")
    p.add_argument("--n-snv", type=int, default=10000)
    p.add_argument("--n-indel", type=int, default=10000)
    p.add_argument("--seed", type=int, default=20261201)
    args = p.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    report = {}
    for tumor, (vcf, bedfile) in SETS.items():
        keep, stats, order = alleles(vcf, read_bed(bedfile))
        keys = sorted(keep, key=lambda k: (order[k[0]], k[1], k[2], k[3]))
        rng = np.random.default_rng(args.seed)
        chosen = []
        for group, n in (("SNV", args.n_snv), ("INDEL", args.n_indel)):
            pool = [k for k in keys if (keep[k][0] == "SNV") == (group == "SNV")]
            pick = rng.choice(len(pool), size=min(n, len(pool)), replace=False)
            chosen += [pool[i] for i in pick]
            stats[f"scope_{group}"] = len(pool)
            stats[f"sampled_{group}"] = len(pick)
        chosen.sort(key=lambda k: (order[k[0]], k[1], k[2], k[3]))
        with gzip.open(out / f"{tumor}.germline_sites.vcf.gz", "wt") as v, \
                open(out / f"{tumor}.germline_sites.tsv", "w") as s:
            v.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
            s.write("CHROM\tPOS\tREF\tALT\tTYPE\tNORMAL_ZYG\n")
            for c, pos, ref, alt in chosen:
                kind, zyg = keep[(c, pos, ref, alt)]
                v.write(f"{c}\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\t.\n")
                s.write(f"{c}\t{pos}\t{ref}\t{alt}\t{kind}\t{zyg}\n")
        zyg = Counter((("SNV" if keep[k][0] == "SNV" else "INDEL"), keep[k][1]) for k in chosen)
        report[tumor] = dict(vcf=vcf, bed=bedfile, seed=args.seed, **stats,
                             sampled_zygosity={f"{a}_{b}": n for (a, b), n in sorted(zyg.items())})
        print(tumor, json.dumps(report[tumor]), flush=True)
    (out / "sample_counts.json").write_text(json.dumps(report, indent=1) + "\n")


if __name__ == "__main__":
    main()
