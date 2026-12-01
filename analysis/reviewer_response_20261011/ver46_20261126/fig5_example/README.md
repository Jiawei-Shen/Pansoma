# Graph-coordinate example for main Figure 5: HCC1395T 4379492:231 G>A (HPRC v2.1)

Replaces the chr13 / HPRC v1.1 / HG008T example of the submitted Figure 5 (a site of the old pipeline that is not one
of the 935 validated calls). Built 2026-11-29 with `make_data.py` (data) and `render.py` (drawing); no model or caller
was run.

## The call

| | |
|---|---|
| Call | node 4379492, offset 231 (0-based), G>A; chr1 component of HPRC v2.1 (d46) |
| Pansoma | PASS on Illumina / PacBio HiFi / ONT; allele fraction 0.59 / 0.46 / 0.47; somatic probability 0.90 / 0.96 / 0.94 (six-tumor release models, seed 0) |
| Where | inside a 2,111-bp sequence that GRCh38 lacks: the graph branch between GRCh38 nodes 4379444 (chr1:87,046,710-87,046,755) and 4379564 (chr1:87,046,756-87,046,757) |
| Haplotypes | node 4379492 (256 bp) is on 463 of the 464 graph haplotypes; the direct edge 4379444 -> 4379564 is GRCh38's; no HPRC haplotype carries the ALT |
| CHM13 | chr1:86,888,483 (direct position) |
| Validation (Response Table 3.10) | tumor-only by the assemblies on all three platforms (ALT in HCC1395 hifiasm hap2; REF in hap1, in both HCC1395-BL haplotypes and in HCC1395BL v1.0); matched-normal PacBio HiFi reads 0 ALT / 64 REF; tumor 63 ALT / 72 REF |
| Truth set | the SEQC2 truth set has no record at this GRCh38 locus (it is defined on GRCh38, which lacks the sequence) |

## Figures

| file | content |
|---|---|
| `fig5_example_schematic.{pdf,png,svg}` | GRCh38 path, the 2,111-bp branch, node 4379492 with the site, 41 bp of sequence around it |
| `fig5_example_pileups.{pdf,png,svg}` | the three read views side by side (6.5 in wide) |
| `fig5_example_{GRCh38,haplotype,graph}.{pdf,png,svg}` | one view each |

Read views (69 bp each; the counts in the track titles are of all reads, the rows are a sample: at most 22 / 22 / 14 reads per
track, drawn in proportion to the bases at the site with the ALT reads on top, fixed seed):

1. **GRCh38**, chr1:87,046,706-87,046,774. HCC1395 and HCC1395-BL PacBio HiFi reads as aligned by the data provider. The
   branch has no GRCh38 coordinate: reads spanning it carry a 2,111-bp insertion at chr1:87,046,752 (purple mark; tumor 88
   of 177 reads, normal 49 of 82), reads ending inside it are soft-clipped at chr1:87,046,720 or chr1:87,046,987 (black
   bar at the clip; tumor 39 + 38, normal 14 + 12; the bases next to a clip are aligner extensions into the branch). The
   insertion is 3 bp left of the graph junction because of sequence shared by the branch's start and its right flank.
   The blue column is a homozygous T>C germline SNP at chr1:87,046,709.
2. **Matched-normal haplotype**, HCC1395-BL hifiasm hap1, h1tg000018l:35,133,511-35,133,579 (site 35,133,545). The primary
   reads over chr1:87,046,255-87,047,255 (tumor 158, normal 76) realigned with minimap2 2.28 `-ax map-hifi` to the contig
   window site +- 6 kb. Tumor A 63 / G 73, normal A 0 / G 64. The haplotype's 69 bases equal the graph's (asserted).
3. **Graph**, node 4379492 offsets 197-255, node 4379493 and the first 9 bases of node 4379495. The reads vg Giraffe
   aligned through node 4379492 in the sorted GAMs of the three platforms (the alignments Pansoma's tensors are built
   from), drawn from the alignment edits. Illumina A 120 / G 81, PacBio HiFi A 63 / G 73, ONT A 71 / G 74 (2 deletions).

Colours: grey = read base equal to the reference of the view; coloured = mismatch (A green, C blue, G orange, T red);
line = deletion; purple = insertion. Coverage bars are of all reads; at the site they are split by base.

## Data files

| file | content |
|---|---|
| `graph_nodes.tsv` | nodes 4379430-4379580: length, haplotypes, GRCh38 coordinates, successors, sequence |
| `branch_nodes.tsv`, `branch.fa` | the walk 4379438 ... 4379568 through the branch (the more common allele at every small bubble), 2,719 bp; site at position 1,482 |
| `pileups.json` | every read of the three views (window columns, mismatches, deletions, insertions, clips) |
| `counts.md` | read counts per view |

For IGV-Web (`OUT` = `/scratch/jshen/data/reviewer_experiments_20261013/ver46_20261126/fig5_example`, copied to the letter
folder under `igv/`):

| view | genome | tracks | locus |
|---|---|---|---|
| GRCh38 | hg38 | `tumor_hifi.GRCh38_slice.bam`, `normal_hifi.GRCh38_slice.bam` | chr1:87,046,706-87,046,774 |
| normal haplotype | `hap1_local.fa` (+ `.fai`) | `tumor_hifi.hap1.bam`, `normal_hifi.hap1.bam` | HCC1395BL_hap1_h1tg000018l_35127545_35139545:5,967-6,035 (site 6,001) |
| graph branch | `branch.fa` (+ `.fai`) | `tumor_hifi.branch.bam`, `normal_hifi.branch.bam` (HiFi reads realigned with minimap2; not the Giraffe alignments) | site 1,482 |

## Limits to state with the example

- The tumor assembly of HCC1395 was built from the HiFi reads analysed here: its support is a consistency check. The
  matched-normal reads (0 ALT of 64) and the normal assemblies are independent of the tumor reads.
- No benchmark truth exists for this site; "consistent with a somatic origin", not "confirmed".
- The Illumina and ONT reads are shown only in the graph view (no linear alignment of them was drawn).
