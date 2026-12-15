# Benchmark datasets of the Pansoma paper

Pansoma was run in tumor-only mode: only the tumor reads go into the caller. The matched normals were used to
build the germline labels of the training tensors and for the analyses of graph-coordinate calls, never as a
control during calling. All data are public or available from the consortia below; none were generated for this
study.

## Tumors

| Tumor | Use | Reads | Somatic truth set |
|---|---|---|---|
| COLO829T (melanoma), normal COLO829BL | benchmark; training of the six-tumor models (chr2-22) | Illumina PCR-free WGS, PacBio Revio HiFi (Fiber-seq), ONT | SMaHT COLO829 reference set: 44,005 SNVs, 2,059 INDELs, genome-wide |
| HG008-T (pancreatic ductal adenocarcinoma), normal HG008-N | benchmark; training of the six-tumor models (chr2-22) | Illumina NovaSeq 6000 PCR-free WGS, PacBio Revio HiFi, ONT ultra-long (R10.4.1) | GIAB HG008-T somatic small-variant draft benchmark v0.2 (early access): 9,609 SNVs, 9,343 INDELs, 2.81 Gb |
| HCC1395 (breast), normal HCC1395BL | benchmark; training (chr2-19, chr21-22) | Illumina (SEQC2), PacBio HiFi and ONT (CASTLE) | SEQC2 v1.2.1, high and medium confidence: 41,072 calls, 2.49 Gb |
| HCC1954 (breast), H1437, H2009 (lung adenocarcinoma) | training only | Illumina, PacBio HiFi, ONT (CASTLE) | CASTLE benchmark sets (PASS calls): 26,578 / 87,410 / 168,397 calls, 2.51 Gb |
| SMaHT HapMap mixture (six cell lines) | exploratory low-VAF experiment | Illumina WGS, about 500x | Kong et al. v1.6: alleles of the minor donors absent from HG005, 2.59 Gb |

chr1 of COLO829T, HG008-T and HCC1395 is held out from all training and is the test chromosome of the paper.

### COLO829 and the HapMap mixture (SMaHT)

- Reads and benchmark resources: [SMaHT Data Portal](https://data.smaht.org/), benchmarking pages
  [COLO829](https://data.smaht.org/data/benchmarking/COLO829) and
  [HapMap](https://data.smaht.org/data/benchmarking/HapMap). The portal requires registration with an
  institutional e-mail address, and the data are subject to the SMaHT Data Use and Publication Policies.
- The dilution series (25 %, 50 %, 75 % and 100 % tumor) mixes COLO829T reads with COLO829BL reads in silico.
- The HapMap mixture is 83.5 % HG005, 10 % HG02622, 2 % HG02486, 2 % HG02257, 2 % HG002 and 0.5 % HG00438.

### HG008 (Genome in a Bottle)

Directory: <https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data_somatic/HG008/Liss_lab/>

| Data | Subdirectory |
|---|---|
| HG008-T Illumina WGS | `BCM_Illumina-WGS_20240313/` |
| HG008-T PacBio Revio HiFi | `PacBio_Revio_20240125/` |
| HG008-T ONT ultra-long (R10.4.1, dorado sup, 54x) | `Northeastern-ONT-UL-20241216/` |
| Somatic small-variant benchmark, public drafts | `analysis/NIST_HG008-T_somatic-smvar_DraftBenchmark_V0.3-20260425/` and later |

The paper uses the early-access draft v0.2 of the somatic small-variant benchmark, which GIAB supplied before the
first public draft (v0.3). The files of both drafts have the same names apart from the version
(`HG008-T_somatic_smvar_benchmark_v0.N_tumorvariants.vcf.gz`, `..._all.bed`). The example of this repository uses
the public v0.3.

### HCC1395 (SEQC2) and the CASTLE cell lines

- HCC1395 and HCC1395BL Illumina reads and the somatic reference call set v1.2.1 (VCFs and high-confidence
  regions): <https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG/> (`release/v1.2.1/`).
- HCC1395 PacBio HiFi and ONT reads, and the reads and benchmark sets of HCC1954, H1437 and H2009 (CASTLE panel
  of DeepSomatic): NCBI SRA BioProject [PRJNA1086849](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1086849) and
  `gs://brain-genomics-public/publications/park2024_deepsomatic`
  ([browser](https://console.cloud.google.com/storage/browser/brain-genomics-public/publications/park2024_deepsomatic)).

## Germline truth of the matched normals

The germline class of the training labels and the germline comparisons of the paper use the calls of the matched
normal: Dipcall on the normal assemblies for COLO829BL and HG008-N, and DeepVariant calls (QUAL >= 10) for
HCC1395BL.

## Reference graphs

| Reference | Haplotype paths (`--haplotypes`) | Source |
|---|---|---|
| HPRC v2.1, Minigraph-Cactus, GRCh38-based, frequency-filtered (d46) | 464 | `hprc-v2.1-mc-grch38.d46.gbz` in <https://s3-us-west-2.amazonaws.com/human-pangenomics/pangenomes/freeze/release2/minigraph-cactus/v2.1/hprc-v2.1-mc-grch38/> |
| HPRC v1.1, Minigraph-Cactus, GRCh38-based, frequency-filtered (d9) | 90 | `hprc-v1.1-mc-grch38.d9.gbz` in <https://s3-us-west-2.amazonaws.com/human-pangenomics/pangenomes/freeze/freeze1/minigraph-cactus/hprc-v1.1-mc-grch38/> |
| GRCh38-only graph | 17 | built with `vg autoindex` from the GRCh38 no-alt analysis set (`GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz`, NCBI) |

Both HPRC graphs are listed in the
[HPRC pangenome resources](https://github.com/human-pangenomics/hpp_pangenome_resources) (AF-filtered VG indexes).
Use the GBZ, distance and minimizer indexes of one release together. The released models read tensors of the
HPRC v2.1 d46 graph.

## Population resources (panel-of-normals filter and site features)

| Resource | File |
|---|---|
| gnomAD allele frequencies (GATK bundle) | `af-only-gnomad.hg38.vcf.gz`, `gs://gatk-best-practices/somatic-hg38/` |
| 1000 Genomes panel of normals (GATK bundle) | `1000g_pon.hg38.vcf.gz`, `gs://gatk-best-practices/somatic-hg38/` |
| dbSNP build 138 | `Homo_sapiens_assembly38.dbsnp138.vcf`, `gs://gcp-public-data--broad-references/hg38/v0/` (bgzip + tabix before use) |
| CoLoRSdb v1.1.0 | `CoLoRSdb.GRCh38.v1.1.0.deepvariant.glnexus.vcf.gz`, Zenodo <https://doi.org/10.5281/zenodo.11511512> |

## Regions of the stratified evaluation

- GIAB genome stratifications v3.5 (GRCh38):
  <https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/genome-stratifications/v3.5/>
- SMaHT easy, difficult and extreme regions: SMaHT Data Portal, with the COLO829 benchmark.

## Comparators

DeepSomatic 1.9.0 and ClairS-TO 0.4.2 (0.4.1 for COLO829T) with their pretrained tumor-only models, run on the
data providers' GRCh38 alignments of the same reads (the SEQC2 HCC1395 Illumina reads were aligned with BWA-MEM).
Calls are compared with `rtg vcfeval` on chr1 inside the benchmark regions of each truth set.
