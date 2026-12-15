# Pansoma

Pansoma is a pangenome-native, tumor-only somatic variant caller. It calls somatic SNVs and INDELs from sequencing
reads (Illumina, PacBio HiFi / Fiber-seq, ONT) aligned to a pangenome graph with `vg giraffe`, without a matched
normal:

1. **Candidates and tensors.** `indexed_gam_pipeline_v4` reads a sorted, indexed GAM and builds one
   `(8, 200, 101)` int8 pileup tensor per candidate site of the graph: read bases, base and mapping qualities,
   alignment operations, the candidate alleles, the graph's own bases, the number of haplotype paths through each
   node and the read strand.
2. **Model.** `pansoma_net_v2`, a ConvNeXt-V2 network with CBAM attention, classifies every tensor as somatic,
   germline or non-variant. Five population features of the site (gnomAD, CoLoRSdb, dbSNP, 1000 Genomes) join the
   network before its last layer.
3. **Calls.** The somatic calls are written as a VCF in graph node coordinates, projected to GRCh38 (or another
   reference path of the graph), and filtered with a panel of normals (PoN).

![Pansoma workflow](./figures/Pansoma_Fig1.png)

## Repository layout

```text
Pansoma/
├── indexed_gam_pipeline_v4/         the tensor pipeline (README.md: every command and option, the tensor format)
│   ├── tensor_postprocessing/       per-chromosome merge and truth labels (README.md: the label rules)
│   └── tools/                       once-per-graph and once-per-GAM preparation, audits; tools/jobs/: job scripts
├── machine_learning/
│   └── pansoma_net_v2/              the model: training, prediction, VCFs, evaluation (README.md)
├── workflow/                        the recipes as scripts: site_features.sh, train.sh, call.sh
├── scripts/
│   ├── filter_panel_of_normals.py   the PoN filter
│   └── visualize_tensor.py          tensor shard -> PNG
├── example/                         the minimal example: run, check, expected output
├── conda/                           conda environments (CPU, GPU) and their lock files
├── docs/benchmark_datasets.md       where the reads, truth sets, graphs and population resources of the paper come from
└── figures/
```

Large files (reads, GAM / GAI, graphs, VCFs, tensors, checkpoints) are not part of the repository. The released
models and the example data are files of the [v2.0.0 release](https://github.com/Jiawei-Shen/Pansoma/releases/tag/v2.0.0)
and are archived with the code on Zenodo (<https://doi.org/10.5281/zenodo.21483621>).

## System requirements

- **Operating system:** Linux x86-64. Developed and tested on Ubuntu 22.04 (kernel 5.15); no other system was tested.
- **Software:** conda (>= 23.10), mamba or micromamba. The environment files pin every dependency: Python 3.11.3,
  PyTorch 2.8.0, NumPy 2.3.2, SciPy 1.16.1, protobuf 5.29.3, pysam 0.23.0, timm 1.0.19, pybind11 3.0.1, a C++17
  compiler (g++), bcftools / htslib 1.25 and rtg-tools 3.13 (`conda/pansoma-cpu.yml`, `conda/pansoma-gpu.yml`; the
  lock files list the exact versions of the environments the software was tested in). Read alignment and graph
  preparation use [vg](https://github.com/vgteam/vg) 1.77.0, which is installed separately.
- **Hardware:** tensors, prediction and VCFs run on CPU; the example needs 4 cores and 8 GB of memory. Training needs
  an NVIDIA GPU (CUDA 12.8 build of PyTorch, driver >= 570); the released models were trained on NVIDIA H100 GPUs.
  Prediction uses one GPU when there is one. The memory and run time of a whole genome per platform are in
  [indexed_gam_pipeline_v4/README.md](indexed_gam_pipeline_v4/README.md).

## Installation

```bash
conda env create -p ./pansoma-env -f conda/pansoma-cpu.yml   # or conda/pansoma-gpu.yml: PyTorch CUDA 12.8, NVIDIA driver >= 570
conda activate ./pansoma-env
python -m indexed_gam_pipeline_v4.native compile             # the C++ GAM decoder, once per checkout and Python version
```

Creating an environment takes about 5 min (4 min for the CPU file, 5 min for the GPU file on our cluster; most of
it is the download of PyTorch), and compiling the decoder under 1 min. The environment files need the libmamba solver (conda >= 23.10, or mamba / micromamba); `conda/*.conda-lock.txt` and
`conda/*.pip-lock.txt` list the exact versions of a solved environment. The environment holds everything from a
sorted GAM to the filtered VCF (Python, PyTorch, a C++17 compiler, bcftools / htslib, rtg-tools). Read alignment
and graph preparation (Workflow, steps 1 and 2) also need [vg](https://github.com/vgteam/vg) (we used v1.77.0);
building a graph index from a GBZ needs [gbwtgraph](https://github.com/jltsiren/gbwtgraph) once per graph.

The CPU environment builds tensors and calls variants; training needs a GPU. No scheduler is required: every script
runs under plain `bash`; the job scripts in `indexed_gam_pipeline_v4/tools/jobs/` also carry `#SBATCH` resource
lines for Slurm.

## Minimal example

`example/run_example.sh` runs HG008-T Illumina reads over GRCh38 chr1:242.5-243.0 Mb (aligned to the HPRC v2.1 d46
graph; chr1 is held out from the training of every released model) through the whole method: target-node discovery,
tensors, site features, the SNV and INDEL models, the graph VCF, the GRCh38 VCF, the PoN filter and, when `rtg` is on
PATH (it needs Java), the comparison with the HG008-T somatic benchmark. `example/check_example.py` compares the result with
`example/expected/`:

```bash
curl -L -O https://github.com/Jiawei-Shen/Pansoma/releases/download/v2.0.0/pansoma_example_data.tar
tar -xf pansoma_example_data.tar -C example/               # -> example/data/ (about 480 MB)
bash example/run_example.sh example/data OUT 4             # DATA, a new output directory, threads
python example/check_example.py OUT example/expected       # prints "OK: matches the expected output"
```

The tensors must match exactly (the pipeline is integer-exact); the model's probabilities are compared within a
tolerance that covers CPU / GPU differences. With 4 threads on CPU the example takes 5 to 15 min, depending on the CPU (most of it is the SNV model), one of them to
compile the decoder (peak memory about 7 GB). It is a test of the installation on a 0.5 Mb window, not a benchmark.

The expected output is `OUT/calls/vcf/HG008T_Illumina.tensors.{SNV,INDEL}.pon.vcf.gz` with 1,153 SNV and 55 INDEL
tensors behind them: 22 SNV records (12 `PASS`) and 25 INDEL records (2 `PASS`); `example/expected/expected.json`
lists every record.

The example data (the GAM and its index, the graph index and GRCh38 path cut to the window, GRCh38 chr1, the PoN
VCFs and the public GIAB HG008-T somatic benchmark v0.3 cut to the window, the two Illumina models) are a file of
the release, not of the repository; `example/data_SHA256SUMS.txt` lists their checksums (`cd example/data && sha256sum -c
../data_SHA256SUMS.txt`), and `example/make_example.py` is the program that cut them from the genome-wide inputs.

## Workflow

Commands run from the repository root unless a `cd` is shown. `G` stands for the graph files of step 2 and `H` for
the number of haplotype paths of the graph (HPRC v2.1 d46: 464; HPRC v1.1 d9: 90; a GRCh38-only graph of
`vg autoindex`: 17).

### 1. Align the reads to the graph and sort the GAM

Short reads (paired-end Illumina):

```bash
vg giraffe -Z graph.gbz -m graph.min -d graph.dist \
  -f read_1.fq.gz -f read_2.fq.gz -b default -t 12 -p > sample.gam
```

Long reads (PacBio HiFi: `-b hifi`; ONT R10: `-b r10`) need the long-read minimizer and zipcode indexes:

```bash
vg giraffe -Z graph.gbz -m graph.longread.withzip.min -z graph.longread.zipcodes -d graph.dist \
  -f long_reads.fq.gz -b hifi -t 12 -p > sample.gam
```

See the [`vg giraffe` best practices](https://github.com/vgteam/vg/wiki/Giraffe-best-practices) for more options.
The pipeline reads a sorted GAM with its GAI index. `gam_sort.sh` runs `vg gamsort -i` and publishes
`sample.sorted.gam` + `.gai` only after a check (`VERIFY=1` also compares `vg stats -a` with the input). A
long-read GAM also gets the per-record index `.gri`, so that a fetch reads only the records its batch uses:

```bash
VERIFY=1 bash indexed_gam_pipeline_v4/tools/jobs/gam_sort.sh sample.gam              # -> sample.sorted.gam + .gai
bash indexed_gam_pipeline_v4/tools/jobs/build_record_index.sh sample.sorted.gam      # long reads: -> .gri
```

### 2. Prepare the graph (once per graph)

One job makes every graph file the pipeline reads, named after the GBZ: the graph index
(`G/graph.graph_index.sqlite`: sequence and number of distinct haplotype paths of every node), the GRCh38 reference
path (`G/graph.grch38_path/`) and the chromosome block table (`G/graph.chr_node_ranges.tsv`). A step whose output
exists is skipped:

```bash
GBZ_DEPS=/path/to/gbwtgraph bash indexed_gam_pipeline_v4/tools/jobs/graph_prep.sh graph.gbz G GRCh38.fasta
```

For a GBZ whose reference is stored as generic paths (a GRCh38-only graph of `vg autoindex`), set
`REFERENCE_SAMPLE=_gbwt_ref`. Details: [indexed_gam_pipeline_v4/README.md](indexed_gam_pipeline_v4/README.md),
section 4, "Tools".

### 3. Tensors

`run discover` selects the target nodes (nodes where more than 5 % of the MAPQ > 5 mappings carry an edit).
`orchestrate prepare` freezes the code and the settings into a run directory and splits the genome into tasks;
its `run.sh` builds the tensors and merges them per chromosome:

```bash
P=indexed_gam_pipeline_v4
python -m $P.run discover --gam sample.sorted.gam --output sample/discovery \
    --graph-index G/graph.graph_index.sqlite --processes 48
python -m $P.orchestrate prepare --root sample/run --tensors sample/tensors \
    --gam sample.sorted.gam --nodes sample/discovery/target_nodes.txt --node-stats sample/discovery/node_stats.json \
    --graph-index G/graph.graph_index.sqlite --haplotypes H --tasks 1200 --processes 48 --gam-cache-mb 8192 \
    --snv-min-af 0.05 --indel-min-af 0.08 \
    --chromosomes autosome --chr-index G/graph.chr_node_ranges.tsv --merge-shard-size 32768 \
    --reference-path G/graph.grch38_path
bash sample/run/run.sh                    # or sbatch; after a failure: run.sh --resume redoes only unfinished tasks
```

The result is `sample/tensors/SNV/` and `sample/tensors/INDEL/`: `<chrom>_shard_NNNNN_data.npy` with one
`<chrom>_variant_summary.ndjson` record per tensor (the candidate's node, position and alleles with their read
counts, and the layout of the tensor's rows).

| Platform | `--snv-min-af` | `--indel-min-af` |
|---|---|---|
| Illumina | 0.05 | 0.08 |
| PacBio HiFi, Fiber-seq | 0.05 | 0.08 |
| ONT | 0.08 | 0.08 |

A set must be built with the AF floors and the graph (`--haplotypes`) of the model that reads it. To train, add
the truth sets of the sample to `orchestrate prepare`; the run then also labels every tensor (somatic, germline,
non-variant, or ignored with a reason):

```bash
    --somatic-vcf somatic.vcf.gz --somatic-bed somatic.bed --germline-vcf germline.vcf.gz --germline-bed germline.bed \
    --reference-fasta GRCh38.fasta --truth-dir sample/truth
```

Every option, the settings and cost per platform, memory and recovery:
[indexed_gam_pipeline_v4/README.md](indexed_gam_pipeline_v4/README.md). The tensor format: its section 8. The label
rules: [tensor_postprocessing/README.md](indexed_gam_pipeline_v4/tensor_postprocessing/README.md). Render a tensor
as a figure with `python scripts/visualize_tensor.py sample/tensors/SNV/chr1_shard_00000_data.npy -i 0 -o tensor.png`.

### 4. Call somatic variants

`workflow/call.sh` runs one kind (SNV or INDEL) of one tensor set through a model: the site features of the set,
the predictions, the graph VCF, the GRCh38 VCF and the PoN filter.

```bash
export GRAPH_INDEX=G/graph.graph_index.sqlite REFERENCE_PATH=G/graph.grch38_path FASTA=GRCh38.fasta
export PON_GNOMAD=af-only-gnomad.hg38.vcf.gz PON_DBSNP=Homo_sapiens_assembly38.dbsnp138.vcf.gz \
       PON_1000G=1000g_pon.hg38.vcf.gz PON_COLORSDB=CoLoRSdb.GRCh38.v1.1.0.deepvariant.glnexus.vcf.gz
bash workflow/call.sh pansoma_Illumina_SNV_hprc-v2.1-d46.pth   sample/tensors SNV   sample/calls
bash workflow/call.sh pansoma_Illumina_INDEL_hprc-v2.1-d46.pth sample/tensors INDEL sample/calls
```

The calls are the `PASS` records of `sample/calls/vcf/<name>.<KIND>.pon.vcf.gz`. The same directory keeps the graph
VCF (`.graph.vcf.gz`: node, offset and alleles on the graph, for every candidate above a minimal score, including
alleles on nodes outside the reference path) and the GRCh38 VCF before the PoN (`.linear.vcf.gz`). FILTER values:
`PASS`; `LowQual`, below the model's threshold; `LowAF`, below the AF floor of the model's training labels (when the
labels had one); `PanelOfNormals`, found in a PoN (step 6). The header records the rule and threshold applied
(`##pansoma_call`). The threshold is a property of the checkpoint, chosen on validation data during training (step 5).
With `TRUTH_VCF` and `SDF` (and `TRUTH_BED`) set, `call.sh` also compares the calls with a truth VCF by `rtg vcfeval`
(`sample/calls/eval/<KIND>/report.txt`). The header of `workflow/call.sh` lists every variable; the commands it runs
are described in [machine_learning/pansoma_net_v2/README.md](machine_learning/pansoma_net_v2/README.md).

### 5. Train a model

A model is trained per variant kind and platform on the labelled tensor sets of one or more tumors. chr1 of every
set is held out as the test chromosome, and 5 % of chr2-22 (in ~1 Mb blocks) validate: they select the best epoch and
the PASS threshold.

```bash
export FASTA=GRCh38.fasta PON_GNOMAD=... PON_DBSNP=... PON_1000G=... PON_COLORSDB=...
for S in tumor1 tumor2; do                                   # the site features of every set and kind
  bash workflow/site_features.sh $S/tensors SNV site_features
done
bash workflow/train.sh SNV Illumina site_features runs/Illumina_SNV tumor1/tensors tumor2/tensors
(cd machine_learning && python -m pansoma_net_v2.export --checkpoint ../runs/Illumina_SNV/best.pth \
     --output ../pansoma_Illumina_SNV.pth)                   # the checkpoint without optimizer state
```

`workflow/recipes.sh` holds the two recipes, which `train.sh` passes to `pansoma_net_v2.train`:

| | SNV | INDEL |
|---|---|---|
| Network (stage depths; widths) | 3, 3, 27, 3; 96-768 (50 M parameters) | 2, 2, 6, 2; 64-512 (8.7 M parameters) |
| Epochs, batch, learning rate | 20, 1024, 1e-4 | 12, 1024, 1e-4 |
| Class weights | inverse frequency to the power 0.75 | square root of inverse frequency |
| Non-variant tensors | AF <= 0.1: 25 % sampled per epoch; others all | all; repeat INDELs without truth and tensors outside the confident region train as non-variant |
| Best epoch | post-PoN validation F1 | post-PoN validation F1 |
| PASS threshold | post-PoN validation recall 0.95 | post-PoN validation recall 0.8 (ONT: the best post-PoN validation F1) |

"Post-PoN" means measured on the validation tensors the PoN filter would keep, which is what the final call set
consists of. With several visible GPUs `train.sh` trains with DDP. For a GRCh38-only graph set `GRCH38_ONLY=1`: the
PoN tags still select the epoch and the threshold, but the population features are not a model input. Every option
of training and prediction, the input encoding and the metrics:
[machine_learning/pansoma_net_v2/README.md](machine_learning/pansoma_net_v2/README.md).

### 6. The panel-of-normals filter

`scripts/filter_panel_of_normals.py` (run by `call.sh`) reads four indexed GRCh38 VCFs (bgzip + tabix), in this
order: gnomAD (`af-only-gnomad.hg38.vcf.gz`), dbSNP (`Homo_sapiens_assembly38.dbsnp138.vcf.gz`), the 1000 Genomes
PoN (`1000g_pon.hg38.vcf.gz`) and CoLoRSdb (`CoLoRSdb.GRCh38.v1.1.0.deepvariant.glnexus.vcf.gz`):

```bash
python -u scripts/filter_panel_of_normals.py calls.linear.vcf.gz calls.pon.vcf.gz \
  --pon af-only-gnomad.hg38.vcf.gz Homo_sapiens_assembly38.dbsnp138.vcf.gz \
        1000g_pon.hg38.vcf.gz CoLoRSdb.GRCh38.v1.1.0.deepvariant.glnexus.vcf.gz
```

Every record is kept, and each match gets `FILTER=PanelOfNormals` and a `PANSOMA_PON` INFO field (`--drop-matched`
leaves matched records out). A call matches a PoN record with its position, REF and ALT, under the rule of its kind:

- SNV: gnomAD and CoLoRSdb when that ALT's AF is ≥ 0.0001; dbSNP unless the record is flagged somatic (`SAO=2`);
  1000 Genomes any match.
- INDEL: gnomAD and CoLoRSdb only. The AF floor depends on the ALT: ≥ 0.01 when it changes the length of a
  homopolymer of ≥ 8 bases on the reference, ≥ 0.0001 otherwise. Somatic homopolymer INDELs are often population
  alleles at AF 0.001-0.05, so they need the higher floor; other somatic INDELs rarely are. The homopolymer is read
  from the reference FASTA (`--fasta`, or the input VCF's `##reference=file://...` line, which `linear_vcf` writes).

Calls and PoNs must be in GRCh38 coordinates (`chr1` and `1` naming are both recognized).

## Models

The released models were trained on six tumors with public somatic benchmarks (HG008-T, COLO829, HCC1395, H1437,
H2009, HCC1954), aligned to the HPRC v2.1 d46 graph (`--haplotypes 464`), with chr1 of every tumor held out:

| Checkpoint | Reads | Tensor AF floors (SNV / INDEL) |
|---|---|---|
| `pansoma_Illumina_SNV_hprc-v2.1-d46.pth`, `pansoma_Illumina_INDEL_hprc-v2.1-d46.pth` | Illumina | 0.05 / 0.08 |
| `pansoma_PacBio_SNV_hprc-v2.1-d46.pth`, `pansoma_PacBio_INDEL_hprc-v2.1-d46.pth` | PacBio HiFi, Fiber-seq | 0.05 / 0.08 |
| `pansoma_ONT_SNV_hprc-v2.1-d46.pth`, `pansoma_ONT_INDEL_hprc-v2.1-d46.pth` | ONT | 0.08 / 0.08 |

A checkpoint carries its configuration, normalization statistics, PASS rule and thresholds, and the validation
metrics of its epoch. The checkpoints are files of the release (SNV about 200 MB, INDEL about 35 MB each):

```bash
curl -L -O https://github.com/Jiawei-Shen/Pansoma/releases/download/v2.0.0/pansoma_Illumina_SNV_hprc-v2.1-d46.pth
```

## Reproducing the paper

- **Data.** [docs/benchmark_datasets.md](docs/benchmark_datasets.md) lists the sources of the sequencing reads,
  the somatic and germline truth sets, the graphs and the population resources.
- **Pipeline.** The Workflow above with the settings of the tables in steps 3 and 5 is the pipeline of the paper:
  `workflow/recipes.sh` holds the training recipes of the released models, and each checkpoint records its
  configuration, training sets, thresholds and validation metrics.
- **Evaluation.** The paper reports `rtg vcfeval` on chr1 inside the benchmark regions of each truth set, after the
  PoN filter; `workflow/call.sh` with `TRUTH_VCF`, `TRUTH_BED` and `SDF` runs the same comparison.
- **Analyses and figures.** The scripts of the benchmarking analyses, figures and tables of the paper, with the
  development history and the unit tests, are in the
  [`develop` branch](https://github.com/Jiawei-Shen/Pansoma/tree/develop) of this repository (`analysis/`).

## Citation

Shen, J., Fu, Q., Macias, J. F., Human Pangenome Reference Consortium, Li, D. & Wang, T. Pansoma, a machine
learning tool for identifying somatic variants using pangenome graphs. *bioRxiv* (2026).
<https://doi.org/10.64898/2026.05.27.726245>

Code, models and example data: <https://doi.org/10.5281/zenodo.21483621>.

## License

MIT; see [LICENSE](LICENSE).
