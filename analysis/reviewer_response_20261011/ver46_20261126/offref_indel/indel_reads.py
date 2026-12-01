#!/usr/bin/env python3
"""Matched-normal and tumor read support of graph-coordinate INDEL calls (2026-11-29).

The INDEL counterpart of ver4_20261123/offref/e9i/normal_reads.py (which counts SNVs only, with a 21-mer centred on
the site). For every INDEL of a run's E9c calls.tsv (groups unplaced_pass, ctrl_tp, ctrl_fp) the ALT and the REF allele
are each given a diagnostic string: the event with f bases on either side in the call's ALT context (alt_read, else
alt_graph) and REF context (ref_graph, else ref_read), with the smallest f in 10, 15, ..., 45 for which the ALT string
does not occur in the REF context and the REF string does not occur in the ALT context (so a repeat is spanned to
unique sequence on both sides). Reads (primary records overlapping the call's GRCh38 locus +- 500 bp; the BAMs of
normal_reads.py) holding the ALT string, or the REF string and not the ALT string, are counted on either strand.
Classes as in normal_reads.py: >= 2 normal ALT reads 'ALT in normal'; 1 'one normal read'; 0 'absent from normal' when
there are >= 5 normal REF reads, else 'low normal coverage'. A call without diagnostic strings is 'no k-mer'.
The strings must match exactly, so a read with a sequencing error inside them counts for neither allele; in long
homopolymers this loses reads, more on ONT (COLO829) than on PacBio HiFi. The controls give the resulting error rates.

usage: python indel_reads.py RUN OUT_DIR [I N]     (E9C_RUNS = the batch's DATA/runs; NORMAL_SUBSET for HG008T)
"""
import csv
import os
import sys
from pathlib import Path

import pysam

sys.path.insert(0, "/scratch/jshen/Github/Pansoma/analysis/reviewer_response_20261011/ver4_20261123/offref/e9i")
import normal_reads as N  # noqa: E402  (INPUTS, count, classify)

csv.field_size_limit(sys.maxsize)
RUNS = Path(os.environ["E9C_RUNS"])


def ctx(r, names):
    for n in names:
        s, site = r.get(n) or "", r.get(f"{n}_site") or ""
        if s and "-" in site:
            a, b = (int(x) for x in site.split("-"))
            if 0 <= a <= b <= len(s) and set(s.upper()) <= set("ACGT"):
                return s.upper(), a, b
    return None


def diagnostic(alt, ref):
    """(ALT string, REF string, flank) or None."""
    (sa, aa, ab), (sr, ra, rb) = alt, ref
    for f in range(10, 50, 5):
        if aa - f < 0 or ab + f > len(sa) or ra - f < 0 or rb + f > len(sr):
            return None
        qa, qr = sa[aa - f:ab + f], sr[ra - f:rb + f]
        if qa != qr and qa not in sr and qr not in sa:
            return qa, qr, f
    return None


def main():
    run, out = sys.argv[1], Path(sys.argv[2])
    shard, nshards = (int(sys.argv[3]), int(sys.argv[4])) if len(sys.argv) > 4 else (0, 1)
    out.mkdir(parents=True, exist_ok=True)
    tumor_name = next(t for t in N.INPUTS if f"__{t}_" in run)
    normal_paths, tumor_paths = N.INPUTS[tumor_name]
    normal = [pysam.AlignmentFile(p) for p in normal_paths]
    tumor = [pysam.AlignmentFile(p, index_filename=i) if i else pysam.AlignmentFile(p) for p, i in tumor_paths]
    print(run, tumor_name, "normal", normal_paths, "tumor", [p for p, _ in tumor_paths], flush=True)
    cache, rows = {}, []
    with open(RUNS / run / "calls.tsv") as f:
        for i, r in enumerate(csv.DictReader(f, delimiter="\t")):
            if i % nshards != shard:
                continue
            if r["group"] not in N.GROUPS or r["kind_event"] not in ("INS", "DEL") or not r["locus_chrom"]:
                continue
            row = dict(group=r["group"], candidate_id=r["candidate_id"], kind_event=r["kind_event"], locus=f"{r['locus_chrom']}:{r['locus_lo']}-{r['locus_hi']}",
                       locus_status=r["locus_status"], homopolymer=r["homopolymer"], str_unit=r["str_unit"])
            a, b = ctx(r, ("alt_read", "alt_graph")), ctx(r, ("ref_graph", "ref_read"))
            d = diagnostic(a, b) if a and b else None
            if d is None and a and b:                       # the other pair of contexts
                a2, b2 = ctx(r, ("alt_graph", "alt_read")), ctx(r, ("ref_read", "ref_graph"))
                d = diagnostic(a2, b2) if a2 and b2 else None
            if d is None:
                row.update(status="no k-mer")
                rows.append(row)
                continue
            alt, ref, flank = d
            key = (r["locus_chrom"], int(r["locus_lo"]), int(r["locus_hi"]), alt, ref)
            if key not in cache:
                na, nr, nn = N.count(normal, *key)
                ta, tr, tn = N.count(tumor, *key)
                cache[key] = dict(normal_alt=na, normal_ref=nr, normal_reads=nn, tumor_alt=ta, tumor_ref=tr, tumor_reads=tn, status=N.classify(na, nr))
            row.update(alt_kmer=alt, ref_kmer=ref, flank=flank, **cache[key])
            rows.append(row)
    cols = ["group", "candidate_id", "kind_event", "locus", "locus_status", "homopolymer", "str_unit", "flank", "alt_kmer", "ref_kmer", "normal_alt", "normal_ref",
            "normal_reads", "tumor_alt", "tumor_ref", "tumor_reads", "status"]
    name = f"{run}.tsv" if nshards == 1 else f"{run}.{shard}.tsv"
    with open(out / (name + ".tmp"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    (out / (name + ".tmp")).rename(out / name)
    print(run, len(rows), "calls,", len(cache), "distinct loci")


if __name__ == "__main__":
    main()
