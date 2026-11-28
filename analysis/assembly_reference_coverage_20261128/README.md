# How much of the patient assemblies do GRCh38, HPRC v1.1, HPRC v2.1 and CHM13 cover? (2026-11-28)

## Question

For each assembled haplotype of the two patients (HG008, COLO829), what share of its bases is present in each of
the three references the pipeline maps to: GRCh38 alone, the HPRC v1.1 graph (d9) and the HPRC v2.1 graph (d46)?
T2T-CHM13 alone is the fourth reference, as a control (user 2026-11-28).

## Data

| item | path |
|---|---|
| haplotypes | `haplotypes.tsv`, eight: the tumor assemblies HG008-T v3.2 hap1 / hap2 and COLO829T hifiasm 0.25.0 hap1 / hap2 (qfu; Fiber-seq HiFi + ONT reads; contig level, 368 / 188 contigs), and the normal assemblies HG008-N curated v6 polished 6.2 hap1 / hap2 and COLO829BL verkko 2.1 haplotype1 / haplotype2 |
| GRCh38-only graph | `/scratch/jshen/data/Linear_Reference_VG_Indexes/hg38_linear.giraffe.gbz` |
| HPRC v1.1 d9 (90 haplotypes) | `/scratch/jshen/data/AF-Filtered_VG_Indexes/hprc-v1.1-mc-grch38.d9.gbz` |
| HPRC v2.1 d46 (464 haplotypes) | `/scratch/jshen/data/AF-Filtered_VG_Indexes_HPRC_V2/hprc-v2.1-mc-grch38.d46.{gbz,dist,longread.withzip.min,longread.zipcodes}` (vg 1.77) |
| CHM13-only graph | `/scratch/jshen/data/reviewer_experiments_20261013/E11b_simulated_alignment/chm13_linear/chm13_linear.giraffe.gbz` (E11b; vg 1.66 autoindex of `/scratch/qfu/reference/chm13/chm13v2.0_maskedY_rCRS.fa`) |
| vg 1.77 indexes of the GRCh38-only, v1.1 d9 and CHM13-only graphs | `/scratch/jshen/data/assembly_reference_coverage_20261128/index_vg177/{linear,d9,chm13}.{dist,longread.withzip.min,longread.zipcodes}` (`build_vg177.sh`; k 31, w 50, as the d46 index) |
| GRCh38-path nodes | the pipeline's `grch38_path/{chrom,lengths,start0}.npy` of each graph |
| outputs | `/scratch/jshen/data/assembly_reference_coverage_20261128/{chunks,index_vg177,aln,eval,logs}` |

Neither patient is in either HPRC graph. The graphs are the frequency-filtered ones the pipeline uses (d9, d46), not
the full HPRC graphs. Sequence in the graph: GRCh38-only 3,099.9 Mb; v1.1 d9 3,132.2 Mb (33.2 Mb on nodes that are
not on the GRCh38 path); v2.1 d46 3,135.4 Mb (35.5 Mb). CHM13 is a haplotype of both HPRC graphs, but the graphs
hold only the part of it that the graph construction and the frequency filter kept.

## Method

1. `chunk.py` (`chunk.sh`): every contig is split at non-ACGT runs and cut into consecutive 10-kb pieces
   (5-15 kb; no overlap, no gap), written as error-free reads. No ACGT base is left out.
2. `align.sh`: each haplotype's pieces are aligned to each reference with `vg giraffe -b hifi` and the long-read
   minimizers, GAF output (one alignment per piece).
   - Main run (`VGSET=vg177`; `aln/linear_vg177`, `aln/d9_vg177`, `aln/chm13_vg177`, `aln/d46`): vg 1.77 on all
     references, so that they differ in the graph only. The production GRCh38-only and v1.1 d9 minimizer indexes
     (and E11b's CHM13-only ones) are format v10 (vg <= 1.66), so their distance and long-read minimizer indexes
     were rebuilt with vg 1.77 (`build_vg177.sh`).
     The rebuilt d9 minimizer index carries the payload "zipcodes with paths" (GRCh38-only and d46: "zipcodes");
     giraffe's recombination-aware mode, which would use it, is off.
   - Second run (`aln/linear`, `aln/d9`): the vg version of the production GAMs (GRCh38-only vg 1.66, v1.1 d9 vg
     1.65). Not comparable with d46 (vg 1.77): see Results 4.
3. `eval.py` (`eval.sh`): from the cs tag of each alignment, every assembly base is put in one class:
   - **covered**: aligned to an identical base of the reference / graph;
   - substituted: aligned to a different base;
   - inserted: not in the reference path, inside the alignment;
   - clipped: before the first or after the last aligned base of the piece;
   - no alignment: every base of a piece that giraffe did not align.

   The five classes add up to the haplotype's ACGT bases (checked per run). On the graphs, covered bases on nodes
   that are not on the GRCh38 path are counted separately (not for CHM13-only, which has no node table).
   Differences are also counted as events (substitutions, insertions and deletions below and from 50 bp).
4. `summarize.py` -> `results.md`, `results.tsv`.

"Covered" means that the base lies in the best alignment of its 10-kb piece. It does not test that the alignment is
at the orthologous locus (a piece from a repeat is covered if any copy matches).

## Results (2026-11-28; `results.md` sections A = same vg, B = production vg versions, C = with CHM13-only; `results.tsv`)

Jobs: chunk 486145, 486203, 486248; index 486187, 486188, 486238 (CHM13); align 486146, 486189, 486190, 486204,
486206, 486213, 486239 (CHM13); eval 486158, 486191, 486197, 486205, 486214, 486215, 486240 (CHM13). All completed; in every run the five base classes add up to the haplotype's
ACGT bases and every piece has one GAF record.

1. **Covered share, same vg (A1).** GRCh38-only covers 98.12-98.75 % of a haplotype's bases, HPRC v1.1 d9
   98.52-99.15 %, HPRC v2.1 d46 98.49-99.18 %.

   | haplotype | ACGT bases (Mb) | GRCh38-only | HPRC v1.1 d9 | HPRC v2.1 d46 | v1.1 - GRCh38 (Mb) | v2.1 - GRCh38 (Mb) | v2.1 - v1.1 (Mb) |
   |---|---:|---:|---:|---:|---:|---:|---:|
   | HG008-T hap1 | 2,134.59 | 98.41 | 98.83 | 98.85 | 8.82 | 9.35 | 0.53 |
   | HG008-T hap2 | 2,563.55 | 98.68 | 99.09 | 99.09 | 10.40 | 10.42 | 0.01 |
   | COLO829T hap1 | 2,677.02 | 98.24 | 98.68 | 98.71 | 11.69 | 12.56 | 0.86 |
   | COLO829T hap2 | 2,809.64 | 98.16 | 98.59 | 98.63 | 12.04 | 13.20 | 1.17 |
   | HG008-N hap1 | 3,015.65 | 98.45 | 98.88 | 98.89 | 12.84 | 13.02 | 0.18 |
   | HG008-N hap2 | 3,014.55 | 98.59 | 99.01 | 99.02 | 12.56 | 12.75 | 0.20 |
   | COLO829BL haplotype1 | 2,997.81 | 98.75 | 99.15 | 99.18 | 11.99 | 12.88 | 0.90 |
   | COLO829BL haplotype2 | 2,919.63 | 98.12 | 98.52 | 98.49 | 11.73 | 10.85 | -0.88 |

   The graphs add 8.8-13.2 Mb per haplotype (0.4 percentage points) to GRCh38; v2.1 d46 adds -0.9 to +1.2 Mb to
   v1.1 d9.
2. **What is not covered (A2).** GRCh38-only leaves 33.8-55.0 Mb per haplotype, v1.1 d9 23.4-43.3 Mb, v2.1 d46
   23.4-44.2 Mb. Most of it is clipped piece ends (14.4-33.1 Mb on every reference); 74-83 % of the uncovered bases
   lie in the 5,000-7,600 pieces that are at least 20 % uncovered (HG008-N hap1, COLO829T hap1). Fewer than 2.7 Mb
   per haplotype are in pieces without any alignment.
3. **Differences inside alignments (A4, pieces aligned on all three references).** Pieces identical to the
   reference over their full length: 8.9-9.8 % on GRCh38-only, 50.1-55.2 % on v1.1 d9, 51.7-57.0 % on v2.1 d46.
   Substitutions 5.9-9.7 million -> 3.9-6.9 million -> 3.7-6.5 million; insertions and deletions below 50 bp each
   0.47-0.92 million -> 0.24-0.63 million -> 0.23-0.56 million; insertions from 50 bp 13,278-19,280 -> 6,486-10,926
   -> 5,967-10,313. These counts include the alignments of the mostly uncovered pieces of point 2.
4. **vg version (B).** With the production versions the shares are 95.60-96.71 % (GRCh38-only, vg 1.66),
   96.16-97.26 % (v1.1 d9, vg 1.65) and 98.49-99.18 % (v2.1 d46, vg 1.77). The 54-85 Mb between v2.1 d46 and
   GRCh38-only there is the aligner, not the graph: vg 1.65 / 1.66 leave 62-111 Mb of pieces per haplotype without
   an alignment, vg 1.77 aligns them (with long clips) on GRCh38-only as well (0.4-2.6 Mb left), and of the 66.7 Mb
   that v2.1 d46 covers on the pieces unaligned on GRCh38-only with vg 1.66 (HG008-N hap1), 10.7 Mb is on nodes
   that are not on the GRCh38 path.
5. **CHM13-only (C).** T2T-CHM13 alone covers 99.47-99.54 % of every haplotype, more than GRCh38-only
   (+21.3 to +41.3 Mb) and more than either HPRC graph (v1.1 d9 +10.9 to +29.5 Mb; v2.1 d46 +10.8 to +30.4 Mb).

   | haplotype | GRCh38-only | CHM13-only | HPRC v1.1 d9 | HPRC v2.1 d46 | CHM13 - GRCh38 (Mb) | CHM13 - v1.1 (Mb) | CHM13 - v2.1 (Mb) |
   |---|---:|---:|---:|---:|---:|---:|---:|
   | HG008-T hap1 | 98.41 | 99.52 | 98.83 | 98.85 | 23.62 | 14.80 | 14.28 |
   | HG008-T hap2 | 98.68 | 99.51 | 99.09 | 99.09 | 21.27 | 10.86 | 10.85 |
   | COLO829T hap1 | 98.24 | 99.49 | 98.68 | 98.71 | 33.54 | 21.85 | 20.98 |
   | COLO829T hap2 | 98.16 | 99.47 | 98.59 | 98.63 | 36.88 | 24.85 | 23.68 |
   | HG008-N hap1 | 98.45 | 99.53 | 98.88 | 98.89 | 32.49 | 19.65 | 19.47 |
   | HG008-N hap2 | 98.59 | 99.52 | 99.01 | 99.02 | 27.94 | 15.38 | 15.18 |
   | COLO829BL haplotype1 | 98.75 | 99.54 | 99.15 | 99.18 | 23.71 | 11.72 | 10.83 |
   | COLO829BL haplotype2 | 98.12 | 99.53 | 98.52 | 98.49 | 41.25 | 29.53 | 30.41 |

   The two kinds of reference gain in different places (C4). The pieces that are at least 20 % uncovered on
   GRCh38-only (4,566-8,437 pieces, 46-84 Mb per haplotype) are covered 46.2-56.4 % by GRCh38-only, 54.5-65.2 %
   by v1.1 d9, 54.9-65.4 % by v2.1 d46 and 91.6-94.5 % by CHM13-only. On all other pieces (97.0-98.3 % of a
   haplotype) the order is GRCh38-only 99.55-99.59 %, CHM13-only 99.67-99.69 %, v1.1 d9 99.78-99.82 %, v2.1 d46
   99.78-99.82 %. Pieces identical to the reference over their full length (C3): CHM13-only 13.2-14.8 %, against
   8.9-9.8 % on GRCh38-only and 50.1-57.0 % on the graphs. CHM13-only leaves 10.2-14.8 Mb per haplotype uncovered,
   of which 3.2-4.8 Mb clipped (GRCh38-only 18.7-33.1 Mb clipped).
