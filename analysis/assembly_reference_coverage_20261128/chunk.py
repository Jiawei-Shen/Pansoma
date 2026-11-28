#!/usr/bin/env python
"""Cut one assembly haplotype into error-free pseudo-reads for vg giraffe.

Usage: chunk.py NAME FASTA[.gz] CONTIG_PREFIX|- OUT_DIR [CHUNK]

Every contig is split at runs of non-ACGT bases; each ACGT segment is cut into consecutive CHUNK-bp pieces (default
10,000); a last piece shorter than CHUNK / 2 is joined to the piece before it, so pieces are CHUNK/2 .. 1.5 x CHUNK long
(a whole segment shorter than CHUNK is one piece). Segments shorter than MIN_LEN (100 bp) are not written; their bases
are counted in the stats as `acgt_bases_dropped`. Read name: NAME|contig|start0 (0-based start in the contig).
Outputs: OUT_DIR/NAME.fq (constant quality F) and OUT_DIR/NAME.chunks.json (per-contig and total base counts).
"""
import gzip, json, re, subprocess, sys

MIN_LEN = 100
name, fasta, prefix, out_dir = sys.argv[1:5]
chunk = int(sys.argv[5]) if len(sys.argv) > 5 else 10000
prefix = '' if prefix == '-' else prefix
seg_re = re.compile(r'[ACGT]+')
stats = {'name': name, 'fasta': fasta, 'contig_prefix': prefix, 'chunk': chunk, 'min_len': MIN_LEN, 'contigs': []}


def flush(contig, parts, fq):
    if contig is None or not contig.startswith(prefix):
        return
    seq = ''.join(parts).upper()
    c = {'contig': contig, 'length': len(seq), 'acgt_bases': 0, 'acgt_bases_dropped': 0, 'chunks': 0, 'chunk_bases': 0}
    for m in seg_re.finditer(seq):
        s, e = m.span()
        c['acgt_bases'] += e - s
        if e - s < MIN_LEN:
            c['acgt_bases_dropped'] += e - s
            continue
        p = s
        while p < e:
            q = p + chunk
            if e - q < chunk // 2:
                q = e
            fq.write(f'@{name}|{contig}|{p}\n{seq[p:q]}\n+\n{"F" * (q - p)}\n')
            c['chunks'] += 1
            c['chunk_bases'] += q - p
            p = q
    stats['contigs'].append(c)
    print(f'{name} {contig} length {c["length"]:,} ACGT {c["acgt_bases"]:,} chunks {c["chunks"]:,}', flush=True)


opener = (lambda f: subprocess.Popen(['zcat', f], stdout=subprocess.PIPE, text=True, bufsize=1 << 24).stdout) \
    if fasta.endswith('.gz') else (lambda f: open(f, buffering=1 << 24))
with opener(fasta) as fa, open(f'{out_dir}/{name}.fq.tmp', 'w', buffering=1 << 24) as fq:
    contig, parts = None, []
    for line in fa:
        if line.startswith('>'):
            flush(contig, parts, fq)
            contig, parts = line[1:].split()[0], []
        elif contig.startswith(prefix):
            parts.append(line.rstrip('\n'))
    flush(contig, parts, fq)
import os
os.replace(f'{out_dir}/{name}.fq.tmp', f'{out_dir}/{name}.fq')
for k in ('length', 'acgt_bases', 'acgt_bases_dropped', 'chunks', 'chunk_bases'):
    stats[k] = sum(c[k] for c in stats['contigs'])
json.dump(stats, open(f'{out_dir}/{name}.chunks.json', 'w'), indent=1)
print({k: v for k, v in stats.items() if k != 'contigs'})
