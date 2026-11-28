#!/usr/bin/env python
"""Per-piece coverage of one assembly haplotype by one reference, from the giraffe GAF.

Usage: eval.py ARM NAME      (ARM: linear | d9 | d46 | linear_vg177 | d9_vg177 | chm13_vg177; NAME: a row of haplotypes.tsv)

For each 10-kb piece (one GAF record; giraffe writes one alignment per read) the cs tag gives, in assembly bases:
  match     bases aligned to an identical reference / graph base               -> "covered"
  mismatch  bases aligned to a different base (substitution)
  ins       bases inserted relative to the reference path, inside the alignment
  clip      bases before the first / after the last aligned base (soft clip; vg writes them as a leading / trailing
            cs insertion or as qstart > 0 / qend < qlen; both are counted)
  unmapped  all bases of a piece without an alignment (path '*')
and, in reference bases, del = bases of the path skipped by the piece. Events are counted per cs operation
(insertion / deletion: < 50 bp and >= 50 bp). On the graph arms `match_offref` = match bases that lie on nodes that are
not on the GRCh38 path (pipeline grch38_path/chrom.npy == -1), and `chrom` / `pos0` = GRCh38 chromosome and position of
the first GRCh38-path node of the alignment (linear arm: where the piece maps on GRCh38).
Output: DATA/eval/ARM.NAME.npz (one row per piece, sorted by contig, start) and DATA/eval/ARM.NAME.json (totals).
"""
import gzip, json, re, subprocess, sys
import numpy as np

DATA = '/scratch/jshen/data/assembly_reference_coverage_20261128'
GP = {'linear': '/scratch/jshen/data/Linear_Reference_VG_Indexes/graph_index/hg38_linear.giraffe.grch38_path',
      'd9': '/scratch/jshen/data/pansoma_v2_tensors/graph_index/hprc-v1.1-mc-grch38.d9.grch38_path',
      'd46': '/scratch/jshen/data/AF-Filtered_VG_Indexes_HPRC_V2/graph_index/hprc-v2.1-mc-grch38.d46.grch38_path'}
arm, name = sys.argv[1:3]
gaf = sys.argv[3] if len(sys.argv) > 3 else f'{DATA}/aln/{arm}/{name}.gaf.gz'
out = sys.argv[4] if len(sys.argv) > 4 else f'{DATA}/eval/{arm}.{name}'
base = arm.split('_')[0]          # linear_vg177 / d9_vg177: the same graph, aligned with vg 1.77
HAS_GP = base in GP               # chm13 (CHM13-only graph): no node table; path_offref / chrom / pos0 are not filled
if HAS_GP:
    node_len = np.load(f'{GP[base]}/lengths.npy')
    node_chrom = np.load(f'{GP[base]}/chrom.npy')
    node_start = np.load(f'{GP[base]}/start0.npy', mmap_mode='r')
    contig_names = json.load(open(f'{GP[base]}/meta.json'))['contigs']
    contig_names = [c['name'] if isinstance(c, dict) else c for c in contig_names]
else:
    contig_names = []
cs_re = re.compile(r':(\d+)|\*([A-Za-z])([A-Za-z])|\+([A-Za-z]+)|-([A-Za-z]+)')
COLS = ['qlen', 'mapped', 'mapq', 'match', 'mismatch', 'ins', 'clip', 'del', 'n_ins_small', 'n_ins_large',
        'ins_large_bases', 'n_del_small', 'n_del_large', 'del_large_bases', 'match_offref', 'path_offref', 'chrom', 'pos0']
rows, contigs, starts = [], [], []
bad = 0
proc = subprocess.Popen(['zcat', gaf], stdout=subprocess.PIPE, text=True, bufsize=1 << 24)
for line in proc.stdout:
    f = line.rstrip('\n').split('\t')
    _, contig, start = f[0].split('|')
    contigs.append(contig); starts.append(int(start))
    qlen = int(f[1])
    r = dict.fromkeys(COLS, 0)
    r['qlen'] = qlen; r['chrom'] = -1; r['pos0'] = -1
    if f[5] == '*':
        rows.append([r[c] for c in COLS]); continue
    qs, qe, ps = int(f[2]), int(f[3]), int(f[7])
    r['mapped'] = 1; r['mapq'] = int(f[11])
    ops = cs_re.findall(f[12][5:])
    # path geometry
    any_off = False
    if HAS_GP:
        ids = np.array(re.split('[<>]', f[5])[1:], dtype=np.int64)
        ln = node_len[ids].astype(np.int64)
        off = node_chrom[ids] < 0
        ends = np.cumsum(ln)
        offcum = np.concatenate(([0], np.cumsum(ln * off)))
        any_off = bool(off.any())
        r['path_offref'] = int(any_off)
        on = np.flatnonzero(~off)
        if len(on):
            k = on[np.argmax(ln[on])] if base != 'linear' else on[0]
            r['chrom'] = int(node_chrom[ids[k]]); r['pos0'] = int(node_start[ids[k]])
    p = ps          # position on the path
    q = 0           # query bases consumed by cs
    m_iv = []
    last = len(ops) - 1
    for i, (m, a, b, ins, dl) in enumerate(ops):
        if m:
            n = int(m); r['match'] += n; q += n
            if any_off:
                m_iv.append((p, p + n))
            p += n
        elif a:
            r['mismatch'] += 1; p += 1; q += 1
        elif ins:
            n = len(ins); q += n
            if i == 0 or i == last:
                r['clip'] += n
            else:
                r['ins'] += n
                if n >= 50:
                    r['n_ins_large'] += 1; r['ins_large_bases'] += n
                else:
                    r['n_ins_small'] += 1
        else:
            n = len(dl); p += n; r['del'] += n
            if n >= 50:
                r['n_del_large'] += 1; r['del_large_bases'] += n
            else:
                r['n_del_small'] += 1
    if q == qe - qs:            # clips given by qstart / qend
        r['clip'] += qs + (qlen - qe)
    elif q != qlen:
        bad += 1
    if m_iv:
        iv = np.array(m_iv, dtype=np.int64)
        def offbases(x):
            i = np.minimum(np.searchsorted(ends, x, side='right'), len(ends) - 1)
            node_begin = ends[i] - ln[i]
            return offcum[i] + (x - node_begin) * off[i]
        r['match_offref'] = int((offbases(iv[:, 1]) - offbases(iv[:, 0])).sum())
    rows.append([r[c] for c in COLS])
proc.wait()
a = np.array(rows, dtype=np.int64)
uc, ci = np.unique(np.array(contigs), return_inverse=True)
st = np.array(starts, dtype=np.int64)
order = np.lexsort((st, ci))
a, ci, st = a[order], ci[order], st[order]
d = {c: a[:, i] for i, c in enumerate(COLS)}
np.savez_compressed(out + '.npz', contig_names=uc, contig=ci.astype(np.int32), start=st, ref_contigs=np.array(contig_names),
                    **d)
q = d['qlen']
tot = {'arm': arm, 'name': name, 'pieces': int(len(q)), 'bases': int(q.sum()),
       'pieces_mapped': int(d['mapped'].sum()), 'unmapped_bases': int(q[d['mapped'] == 0].sum()),
       'cs_length_mismatch_records': bad,
       'pieces_perfect': int(((d['match'] == q)).sum()), 'bases_in_perfect_pieces': int(q[d['match'] == q].sum())}
for c in COLS[3:16]:
    tot[c] = int(d[c].sum())
tot['check_sum'] = tot['match'] + tot['mismatch'] + tot['ins'] + tot['clip'] + tot['unmapped_bases'] - tot['bases']
json.dump(tot, open(out + '.json', 'w'), indent=1)
print(tot)
