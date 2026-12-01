#!/usr/bin/env python3
"""count_vaf.py's table of the sampled germline sites + the normal's zygosity -> <TUMOR>_<PLATFORM>.germline_vaf.tsv.

usage: finish.py COUNTS.tsv SITES.tsv OUT.tsv
Every sampled site must be in the counts, once (asserted). Columns: count_vaf.py's, then NORMAL_ZYG (het / hom).
"""
import sys

counts, sites, out = sys.argv[1:4]
zyg = {}
with open(sites) as f:
    next(f)
    for line in f:
        c, pos, ref, alt, _, z = line.rstrip("\n").split("\t")
        zyg[(c, pos, ref, alt)] = z
seen = set()
with open(counts) as f, open(out, "w") as o:
    o.write(next(f).rstrip("\n") + "\tNORMAL_ZYG\n")
    for line in f:
        t = line.rstrip("\n").split("\t")
        key = tuple(t[:4])
        assert key in zyg and key not in seen, key
        seen.add(key)
        o.write(line.rstrip("\n") + "\t" + zyg[key] + "\n")
assert len(seen) == len(zyg), (len(seen), len(zyg))
print(f"wrote {out}: {len(seen)} alleles")
