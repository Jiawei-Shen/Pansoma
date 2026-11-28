#!/usr/bin/env python
"""Collect DATA/eval/ARM.NAME.{json,npz} into results.md (tables) and results.tsv (one row per haplotype x reference).

Main tables: the three references aligned with the same vg (1.77): linear_vg177, d9_vg177, d46.
B: the same tables with the vg version of the production GAMs (linear vg 1.66, d9 vg 1.65, d46 vg 1.77).
C: CHM13-only (chm13_vg177) next to the three references, vg 1.77 on all four.
"""
import json, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = '/scratch/jshen/data/assembly_reference_coverage_20261128'
SETS = [('same vg (1.77) on the three references', [('linear_vg177', 'GRCh38-only'), ('d9_vg177', 'HPRC v1.1 d9'), ('d46', 'HPRC v2.1 d46')]),
        ('vg version of the production GAMs (GRCh38-only vg 1.66, v1.1 d9 vg 1.65, v2.1 d46 vg 1.77)',
         [('linear', 'GRCh38-only'), ('d9', 'HPRC v1.1 d9'), ('d46', 'HPRC v2.1 d46')])]
HAPS = [l.split('\t')[0] for l in open(f'{HERE}/haplotypes.tsv') if not l.startswith('#')]
chunks = {h: json.load(open(f'{DATA}/chunks/{h}.chunks.json')) for h in HAPS}
mb = lambda x: f'{x / 1e6:,.2f}'
MAIN = [f'chr{i}' for i in list(range(1, 23)) + ['X', 'Y']]
L, rows = [], []
for si, (title, ARMS) in enumerate(SETS):
    J, Z = {}, {}
    for arm, _ in ARMS:
        for h in HAPS:
            p = f'{DATA}/eval/{arm}.{h}'
            if os.path.exists(p + '.json'):
                J[arm, h] = json.load(open(p + '.json'))
                Z[arm, h] = np.load(p + '.npz')
    haps = [h for h in HAPS if all((a, h) in J for a, _ in ARMS)]
    if not haps:
        continue
    A = [a for a, _ in ARMS]
    N = [n for _, n in ARMS]
    S = 'ABCDEF'[si]
    L.append(f'# {S}. {title}\n')
    L.append(f'## {S}1. Assembly bases covered (identical base in the alignment), % of the haplotype\'s ACGT bases\n')
    L.append('| haplotype | ACGT bases (Mb) | ' + ' | '.join(N) + ' | v1.1 - GRCh38 (Mb) | v2.1 - GRCh38 (Mb) | v2.1 - v1.1 (Mb) |')
    L.append('|---|---:|' + '---:|' * 6)
    for h in haps:
        t = chunks[h]['acgt_bases']
        m = [J[a, h]['match'] for a in A]
        L.append(f'| {h} | {mb(t)} | ' + ' | '.join(f'{100 * x / t:.2f}' for x in m)
                 + f' | {mb(m[1] - m[0])} | {mb(m[2] - m[0])} | {mb(m[2] - m[1])} |')
    L.append(f'\n## {S}2. Assembly bases not covered, Mb, by kind\n')
    L.append('| haplotype | reference | not covered (Mb) | % | pieces without alignment | clipped ends | inserted (inside the alignment) | substituted | covered on non-GRCh38 nodes (Mb) |')
    L.append('|---|---|---:|---:|---:|---:|---:|---:|---:|')
    for h in haps:
        t = chunks[h]['acgt_bases']
        for a, n in ARMS:
            j = J[a, h]
            assert j['check_sum'] == 0 and j['cs_length_mismatch_records'] == 0 and j['pieces'] == chunks[h]['chunks']
            dropped = t - j['bases']
            unc = t - j['match']
            L.append(f'| {h} | {n} | {mb(unc)} | {100 * unc / t:.2f} | {mb(j["unmapped_bases"] + dropped)} | {mb(j["clip"])} | {mb(j["ins"])} | {mb(j["mismatch"])} | {mb(j["match_offref"]) if not a.startswith("linear") else "-"} |')
            rows.append(dict(vg=('1.77' if si == 0 else 'production'), arm=a, haplotype=h, reference=n, acgt_bases=t,
                             pieces=j['pieces'], pieces_mapped=j['pieces_mapped'], covered=j['match'],
                             covered_pct=100 * j['match'] / t, no_alignment=j['unmapped_bases'] + dropped,
                             clipped=j['clip'], inserted=j['ins'], substituted=j['mismatch'], deleted_ref_bases=j['del'],
                             covered_offref=j['match_offref'], n_ins_small=j['n_ins_small'], n_ins_large=j['n_ins_large'],
                             ins_large_bases=j['ins_large_bases'], n_del_small=j['n_del_small'],
                             n_del_large=j['n_del_large'], del_large_bases=j['del_large_bases'],
                             pieces_perfect=j['pieces_perfect']))
    L.append(f'\n## {S}3. Pieces with and without a GRCh38-only alignment\n')
    L.append('| haplotype | pieces | bases (Mb) | ' + ' | '.join(f'{n}: covered (Mb)' for n in N) + ' | ' + ' | '.join(f'{n}: covered %' for n in N)
             + ' | v1.1: on non-GRCh38 nodes (Mb) | v2.1: on non-GRCh38 nodes (Mb) |')
    L.append('|---|---|---:|' + '---:|' * 8)
    for h in haps:
        z = [Z[a, h] for a in A]
        for lab, k in (('aligned on GRCh38-only', z[0]['mapped'] == 1), ('not aligned on GRCh38-only', z[0]['mapped'] == 0)):
            t = int(z[0]['qlen'][k].sum())
            m = [int(x['match'][k].sum()) for x in z]
            L.append(f'| {h} | {lab} | {mb(t)} | ' + ' | '.join(mb(x) for x in m) + ' | ' + ' | '.join(f'{100 * x / t:.2f}' for x in m)
                     + f' | {mb(int(z[1]["match_offref"][k].sum()))} | {mb(int(z[2]["match_offref"][k].sum()))} |')
    L.append(f'\n## {S}4. Differences left between the haplotype and the reference, on the pieces aligned on all three references\n')
    L.append('| haplotype | pieces (bases, Mb) | reference | not covered (Mb) | substitutions | insertions < 50 bp | deletions < 50 bp | insertions >= 50 bp (n; Mb) | deletions >= 50 bp (n; Mb) | clipped (Mb) | pieces identical over their full length (%) |')
    L.append('|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|')
    for h in haps:
        z = [Z[a, h] for a in A]
        k = (z[0]['mapped'] == 1) & (z[1]['mapped'] == 1) & (z[2]['mapped'] == 1)
        t = int(z[0]['qlen'][k].sum())
        for x, n in zip(z, N):
            s = lambda c: int(x[c][k].sum())
            L.append(f'| {h} | {int(k.sum()):,} ({mb(t)}) | {n} | {mb(t - s("match"))} | {s("mismatch"):,} | {s("n_ins_small"):,} | {s("n_del_small"):,} | {s("n_ins_large"):,}; {mb(s("ins_large_bases"))} | {s("n_del_large"):,}; {mb(s("del_large_bases"))} | {mb(s("clip"))} | {100 * int((x["match"][k] == x["qlen"][k]).sum()) / int(k.sum()):.2f} |')
    L.append(f'\n## {S}5. By GRCh38 chromosome of the piece (its GRCh38-only alignment; "none" = not aligned on GRCh38-only)\n')
    for h in haps:
        z = [Z[a, h] for a in A]
        names = [str(x) for x in z[0]['ref_contigs']]
        lab = np.array([names[c] if c >= 0 and names[c] in MAIN else ('none' if c < 0 else 'other GRCh38 contigs') for c in z[0]['chrom']])
        L.append(f'\n**{h}**\n')
        L.append('| GRCh38 chromosome | piece bases (Mb) | ' + ' | '.join(f'{n}: not covered (Mb)' for n in N) + ' | ' + ' | '.join(f'{n}: covered %' for n in N) + ' |')
        L.append('|---|---:|' + '---:|' * 6)
        for g in MAIN + ['other GRCh38 contigs', 'none']:
            k = lab == g
            if not k.any():
                continue
            t = int(z[0]['qlen'][k].sum())
            mm = [int(x['match'][k].sum()) for x in z]
            L.append(f'| {g} | {mb(t)} | ' + ' | '.join(mb(t - x) for x in mm) + ' | ' + ' | '.join(f'{100 * x / t:.2f}' for x in mm) + ' |')
    L.append('')
# C. CHM13-only next to the three references, all with vg 1.77
C_ARMS = [('linear_vg177', 'GRCh38-only'), ('chm13_vg177', 'CHM13-only'), ('d9_vg177', 'HPRC v1.1 d9'), ('d46', 'HPRC v2.1 d46')]
J, Z = {}, {}
for arm, _ in C_ARMS:
    for h in HAPS:
        p = f'{DATA}/eval/{arm}.{h}'
        if os.path.exists(p + '.json'):
            J[arm, h] = json.load(open(p + '.json'))
            Z[arm, h] = np.load(p + '.npz')
haps = [h for h in HAPS if all((a, h) in J for a, _ in C_ARMS)]
if haps:
    A = [a for a, _ in C_ARMS]
    N = [n for _, n in C_ARMS]
    L.append('# C. CHM13-only (T2T-CHM13 v2.0, linear) next to the three references, vg 1.77 on all four\n')
    L.append("## C1. Assembly bases covered (identical base in the alignment), % of the haplotype's ACGT bases\n")
    L.append('| haplotype | ACGT bases (Mb) | ' + ' | '.join(N) + ' | CHM13 - GRCh38 (Mb) | CHM13 - v1.1 (Mb) | CHM13 - v2.1 (Mb) |')
    L.append('|---|---:|' + '---:|' * 7)
    for h in haps:
        t = chunks[h]['acgt_bases']
        m = [J[a, h]['match'] for a in A]
        L.append(f'| {h} | {mb(t)} | ' + ' | '.join(f'{100 * x / t:.2f}' for x in m)
                 + f' | {mb(m[1] - m[0])} | {mb(m[1] - m[2])} | {mb(m[1] - m[3])} |')
    L.append('\n## C2. Assembly bases not covered, Mb, by kind\n')
    L.append('| haplotype | reference | not covered (Mb) | % | pieces without alignment | clipped ends | inserted (inside the alignment) | substituted |')
    L.append('|---|---|---:|---:|---:|---:|---:|---:|')
    for h in haps:
        t = chunks[h]['acgt_bases']
        for a, n in C_ARMS:
            j = J[a, h]
            assert j['check_sum'] == 0 and j['cs_length_mismatch_records'] == 0 and j['pieces'] == chunks[h]['chunks']
            unc = t - j['match']
            L.append(f'| {h} | {n} | {mb(unc)} | {100 * unc / t:.2f} | {mb(j["unmapped_bases"] + t - j["bases"])} | {mb(j["clip"])} | {mb(j["ins"])} | {mb(j["mismatch"])} |')
            if a == 'chm13_vg177':
                rows.append(dict(vg='1.77', arm=a, haplotype=h, reference=n, acgt_bases=t, pieces=j['pieces'],
                                 pieces_mapped=j['pieces_mapped'], covered=j['match'], covered_pct=100 * j['match'] / t,
                                 no_alignment=j['unmapped_bases'] + t - j['bases'], clipped=j['clip'], inserted=j['ins'],
                                 substituted=j['mismatch'], deleted_ref_bases=j['del'], covered_offref=0,
                                 n_ins_small=j['n_ins_small'], n_ins_large=j['n_ins_large'],
                                 ins_large_bases=j['ins_large_bases'], n_del_small=j['n_del_small'],
                                 n_del_large=j['n_del_large'], del_large_bases=j['del_large_bases'],
                                 pieces_perfect=j['pieces_perfect']))
    L.append('\n## C3. Differences left between the haplotype and the reference, on the pieces aligned on all four references\n')
    L.append('| haplotype | pieces (bases, Mb) | reference | not covered (Mb) | substitutions | insertions < 50 bp | deletions < 50 bp | insertions >= 50 bp (n; Mb) | deletions >= 50 bp (n; Mb) | clipped (Mb) | pieces identical over their full length (%) |')
    L.append('|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|')
    for h in haps:
        z = [Z[a, h] for a in A]
        k = np.all([x['mapped'] == 1 for x in z], axis=0)
        t = int(z[0]['qlen'][k].sum())
        for x, n in zip(z, N):
            s = lambda c: int(x[c][k].sum())
            L.append(f'| {h} | {int(k.sum()):,} ({mb(t)}) | {n} | {mb(t - s("match"))} | {s("mismatch"):,} | {s("n_ins_small"):,} | {s("n_del_small"):,} | {s("n_ins_large"):,}; {mb(s("ins_large_bases"))} | {s("n_del_large"):,}; {mb(s("del_large_bases"))} | {mb(s("clip"))} | {100 * int((x["match"][k] == x["qlen"][k]).sum()) / int(k.sum()):.2f} |')
    L.append('\n## C4. Pieces at least 20 % uncovered on GRCh38-only, and the other pieces\n')
    L.append('| haplotype | pieces | n | bases (Mb) | ' + ' | '.join(f'{n}: covered %' for n in N) + ' |')
    L.append('|---|---|---:|---:|' + '---:|' * 4)
    for h in haps:
        z = [Z[a, h] for a in A]
        hard = (z[0]['qlen'] - z[0]['match']) >= 0.2 * z[0]['qlen']
        for lab, k in (('>= 20 % uncovered on GRCh38-only', hard), ('other', ~hard)):
            t = int(z[0]['qlen'][k].sum())
            L.append(f'| {h} | {lab} | {int(k.sum()):,} | {mb(t)} | ' + ' | '.join(f'{100 * int(x["match"][k].sum()) / t:.2f}' for x in z) + ' |')
    L.append('')
open(f'{HERE}/results.md', 'w').write('\n'.join(L) + '\n')
with open(f'{HERE}/results.tsv', 'w') as f:
    f.write('\t'.join(rows[0]) + '\n')
    for r in rows:
        f.write('\t'.join(f'{v:.4f}' if isinstance(v, float) else str(v) for v in r.values()) + '\n')
print(f'{len(rows)} rows -> results.md, results.tsv')
