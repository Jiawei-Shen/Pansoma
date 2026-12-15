# pansoma_net_v2

PansomaNetV2 is the neural network of Pansoma, a tumor-only somatic SNV / INDEL caller on reads aligned to a
pangenome graph (pangenome-native). This package trains the model, predicts with it and turns its predictions into
VCFs.

- **Input.** The merged tensor sets of `indexed_gam_pipeline_v4` (`indexed_gam_pipeline_v4/README.md`; file paths
  in this README are relative to the repository root). A set is a directory with `SNV/` and `INDEL/` from
  `tensor_postprocessing` merge, plus label for training and evaluation
  (`indexed_gam_pipeline_v4/tensor_postprocessing/README.md`). A tensor is one candidate site: (8, rows, 101) int8.
  `rows` comes from the set's manifest (the build's `--rows`, 200 by default); the sets of one run share it, the
  checkpoint records it (`tensor_shape`) and `predict` refuses tensors of another height.
- **Classes.** Labels are 0 non, 1 somatic, 2 germline and −1 ignore. The target is the somatic class: a tensor is
  called somatic when p_somatic reaches a threshold chosen on validation data and stored in the checkpoint.
- **Models.** One model per variant kind (SNV, INDEL) and sequencing platform (Illumina, PacBio HiFi, ONT), trained
  on several tumors (a model can also be trained on one set).
- **Output.** Per-tensor probabilities, a VCF in graph coordinates, a GRCh38 VCF (optionally a T2T-CHM13 VCF), the
  panel-of-normals (PoN) filter and an rtg vcfeval report against a truth VCF.

The encoding from int8 tensors to the model's input planes is done on the GPU; the tensors on disk are read as
they are. Every command-line module prints its options with `--help`; the module docstrings hold the full rules.

| module | content |
|---|---|
| `encode.py` | int8 channels → 36 float planes on the GPU (one-hot, masked z-score, coverage, derived planes) |
| `data.py` | merged tensor sets → cached index → samples (tensor, row blocks, scalars, label); block split, truth ids |
| `site_features.py` | per-tensor population-AF / PoN features (`<DIR>/<SET>.<KIND>.npz`): builder, checks, transform |
| `bed.py` | BED regions and the labeller's confident-region test |
| `chunks.py` | zstd chunk cache of the training shards and `ChunkLoader` |
| `model.py` | encoder → 1×1 front → ConvNeXt V2 + CBAM backbone → 3 classes |
| `train.py` | training (one GPU, or several with torchrun DDP) |
| `predict.py` | per-tensor probabilities and the test metrics |
| `export.py` | a training checkpoint → a release checkpoint without the optimizer and scheduler state |
| `metrics.py` | per-tensor and truth-level metrics, decision rules, the post-PoN report (numpy only) |
| `summary.py` | per-epoch table, test results and vcfeval reports of training runs |
| `env.py` | Triton `libcuda` fix for `torch.compile` on GPU nodes without an unversioned `libcuda.so` |
| `graph_vcf.py` | predictions → a VCF in graph coordinates |
| `linear_vcf.py` | graph VCF → GRCh38 (or CHM13) VCF, plus the records without a position on that reference |
| `vcfeval.py` | PoN filter and rtg vcfeval against a somatic truth VCF |
| `vcfio.py` | plain-text VCF helpers of the three VCF steps |

## Quick start

The commands run from `machine_learning/`, in the environment of `conda/pansoma-gpu.yml` (or `pansoma-cpu.yml`:
PyTorch, timm, pysam, zstandard, bcftools, rtg-tools). The paths are placeholders. The scripts in `workflow/` of the
repository run the same steps: `site_features.sh` (1), `train.sh` (2, with the recipe of a kind and platform) and
`call.sh` (3 to 5).

```bash
cd machine_learning
SETS="/data/TUMOR1_PLATFORM/tensors /data/TUMOR2_PLATFORM/tensors"   # labelled tensor sets (SNV/ and INDEL/ inside)
T=/data/TUMOR1_PLATFORM/tensors                 # the set to predict: a training tumor's (its chr1), or a new sample's
SF=/data/site_features                          # one directory for the feature files of every set
CACHE=/data/index_cache                         # index and chunk caches, shared by the runs
RUN=/data/runs/PLATFORM_SNV                     # one run directory per model
GNOMAD=af-only-gnomad.hg38.vcf.gz; DBSNP=Homo_sapiens_assembly38.dbsnp138.vcf.gz
G1000=1000g_pon.hg38.vcf.gz; COLORS=CoLoRSdb.GRCh38.v1.1.0.deepvariant.glnexus.vcf.gz

# 1. site features, once per tensor set and kind: training sets and every set to predict (needs bcftools)
for S in $SETS; do
  python -m pansoma_net_v2.site_features build --kind SNV --tensors $S --fasta GRCh38.fa --gnomad $GNOMAD \
      --colors $COLORS --dbsnp $DBSNP --g1000 $G1000 --out $SF --cache-dir $CACHE --workers 8
  python -m pansoma_net_v2.site_features build --kind INDEL --tensors $S --fasta GRCh38.fa --gnomad $GNOMAD \
      --colors $COLORS --out $SF --cache-dir $CACHE --workers 8
done

# 2. train with the recipes: chr1 of every set left out, 5 % of the ~1 Mb node blocks of chr2-22 validate
# SNV, every platform
python -m pansoma_net_v2.train --tensors $SETS --kinds SNV --output /data/runs/PLATFORM_SNV --cache-dir $CACHE \
    --depths 3 3 27 3 --dims 96 192 384 768 --epochs 20 --batch-size 1024 --lr 1e-4 --class-weights pow:0.75 \
    --ignore-reasons residual_partial_somatic_truth allele_partial_somatic_truth \
    --non-fraction 0.25 --keep-non-af 0.100001 --no-importance-weights \
    --site-features $SF --best-by postpon --call-recall 0.95
# INDEL (ONT: add --call-rule postpon)
python -m pansoma_net_v2.train --tensors $SETS --kinds INDEL --output /data/runs/PLATFORM_INDEL --cache-dir $CACHE \
    --depths 2 2 6 2 --dims 64 128 256 512 --epochs 12 --batch-size 1024 --lr 1e-4 --weight-decay 0.05 \
    --warmup-epochs 1 --class-weights sqrt --non-fraction 1.0 \
    --ignore-reasons residual_partial_somatic_truth allele_partial_somatic_truth \
    --non-reasons repeat_indel_without_truth --non-reasons-in-bed outside_confident_region \
    --site-features $SF --best-by postpon
# several GPUs: the same options (--batch-size is per GPU)
torchrun --nproc_per_node=2 -m pansoma_net_v2.train --ddp --tensors $SETS --kinds SNV --output $RUN ...

# 3. predict every tensor of the chosen chromosomes (-1 included) with the checkpoint's statistics and threshold;
#    without --chroms: every chromosome of the set (a new sample)
python -m pansoma_net_v2.predict --checkpoint $RUN/best.pth --tensors $T --kinds SNV --chroms chr1 \
    --site-features $SF --output $RUN/test_chr1

# 4. calls in graph coordinates, then on GRCh38; N is predict's <sample>.<set>.<KIND>, the two directory names
#    above the kind directory
N=TUMOR1_PLATFORM.tensors.SNV
python -m pansoma_net_v2.graph_vcf --predictions $RUN/test_chr1/$N.predictions.ndjson.gz --tensors $T --kind SNV \
    --graph-index GRAPH.graph_index.sqlite --output $RUN/vcf_chr1/$N.graph.vcf.gz
python -m pansoma_net_v2.linear_vcf --graph-vcf $RUN/vcf_chr1/$N.graph.vcf.gz \
    --reference-path GRAPH.grch38_path --fasta GRCh38.fa --output $RUN/vcf_chr1/$N.linear.vcf.gz

# 5. PoN filter (the four VCFs in this order), alone or inside vcfeval; the calls are the records still PASS
python ../scripts/filter_panel_of_normals.py $RUN/vcf_chr1/$N.linear.vcf.gz $RUN/vcf_chr1/$N.pon.vcf.gz \
    --pon $GNOMAD $DBSNP $G1000 $COLORS
python -m pansoma_net_v2.vcfeval --calls $RUN/vcf_chr1/$N.linear.vcf.gz --pon $GNOMAD $DBSNP $G1000 $COLORS \
    --truth SOMATIC_TRUTH.vcf.gz --bed BENCHMARK.bed --sdf GRCh38.sdf --rtg rtg --output $RUN/vcf_chr1/eval_bed

# 6. per-epoch table, predict's test metrics (<run>/*/*.metrics.json) and every vcfeval report.json under the run
python -m pansoma_net_v2.summary $RUN
```

- The graph index is the one the set was built with (`manifest.json` `graph_index.path`), the reference path and
  FASTA those of its labels (`labels.manifest.json` `reference_path`, `fasta`).
- INDEL predictions and calls use the same commands with `--kinds INDEL` / `--kind INDEL`; the PoN script applies
  the rule of each record's kind.
- `predict --site-features` is for a model that takes the site features as input; its default is the directory the
  checkpoint records. A model trained with `--site-features-pon-only` reads no feature file, and `predict` refuses
  the option.
- An unlabelled set (a new sample) is predicted and called the same way; only `vcfeval` needs a truth VCF.

## Recipes

Both recipes train one model per platform on several tumors, with the options of the quick start, step 2. chr1 of
every tumor is held out of training and validation (`--test-chroms`, default chr1; `--set-test-chroms SET CHROM
...` holds chromosomes out of one set only), and 5 % of the ~1 Mb node blocks of the training chromosomes validate.
Both leave the partial-match labels out (`--ignore-reasons residual_partial_somatic_truth
allele_partial_somatic_truth`), keep every input plane and select the epoch with the best post-PoN validation
somatic F1 (`--best-by postpon`).

**SNV, every platform** (PacBio HiFi incl. Fiber-seq, Illumina, ONT).

- **Tensors.** Sets built at SNV AF floor 0.05, ONT at 0.08 (the build's `--snv-min-af`).
- **Model and schedule.** `--depths 3 3 27 3 --dims 96 192 384 768` (50.4 M parameters: the default depths, half
  the default widths), `--epochs 20 --batch-size 1024 --lr 1e-4 --class-weights pow:0.75`. On one tumor's SNV
  tensors the default-size model (199.6 M) overfits at this learning rate (its validation loss rises after about
  epoch 7) and reaches no higher F1; the 50.4 M model does not overfit.
- **Negatives.** `--non-fraction 0.25 --keep-non-af 0.100001 --no-importance-weights`: each epoch takes every
  somatic and germline tensor, every non tensor with AF > 0.1 and a fresh 25 % of the non tensors with AF ≤ 0.1, all
  at loss weight 1; the class weights use all training tensors.
- **Site features.** `--site-features DIR`: the five site features with the SNV PoN rule, built with
  `site_features build --kind SNV ... --dbsnp ... --g1000 ...` for every training and predicted set.
- **PASS.** `--best-by postpon --call-recall 0.95`: p_somatic ≥ the threshold at which the post-PoN validation
  recall of the callable positives reaches 0.95 (call rule postpon-recall), then the SNV PoN rule. At recall 0.9
  the threshold is stricter than the post-PoN best-F1 threshold.

**INDEL.**

- **Tensors.** Sets built at INDEL AF floor 0.08 (`--indel-min-af`). Truth sets that leave repeat INDELs out are
  labelled with `--ignore-repeat-indels` (`tensor_postprocessing label`), which gives the reason
  `repeat_indel_without_truth`.
- **Model and schedule.** `--depths 2 2 6 2 --dims 64 128 256 512` (8.7 M parameters), `--epochs 12 --batch-size
  1024 --lr 1e-4 --weight-decay 0.05 --warmup-epochs 1 --class-weights sqrt`; `--non-fraction 1.0`: every tensor
  every epoch.
- **Labels that follow the benchmark.** `--non-reasons repeat_indel_without_truth --non-reasons-in-bed
  outside_confident_region`. Inside the benchmark BED every PASS call without a truth match is a false positive.
  Repeat INDELs without a truth allele and candidates outside the germline BED are the most frequent INDEL
  candidates there; left at −1 the model never sees them as negatives, yet calling emits them.
- **Site features.** `--site-features DIR`, with the INDEL PoN rule (`site_features build`; `--kind INDEL` is its
  default). In tumor-only data the other main source of false INDEL calls is germline alleles at somatic-like
  allele fractions; population allele frequencies are label-free, public and computed the same way for every
  sample.
- **PASS.** `--best-by postpon`. PacBio HiFi / Fiber-seq and Illumina: p_somatic ≥ the threshold at which the
  post-PoN validation recall of the callable positives reaches 0.8 (call rule postpon-recall, the default
  `--call-recall`). ONT, with `--call-rule postpon`: the post-PoN validation best-F1 threshold. Then the INDEL PoN
  rule. One threshold per model, stored in the checkpoint and applied unchanged to every sample; no other
  post-filter.
- **Why this threshold.** INDEL candidates are 30–300 times more often negative than positive, so a recall target
  over every validation positive before the PoN admits thousands of false calls. The PoN is a fixed, label-free
  step of the caller, so the threshold is set on the calls it leaves. On ONT the recall-0.8 threshold falls to
  0.24–0.33, because ONT somatic INDELs and homopolymer errors overlap in score, and lets in hundreds of false
  calls per sample (six-tumor model, HCC1395T chr1: F1 0.304 against 0.564 at the best-F1 threshold, three-seed
  means), so ONT calls at the stricter post-PoN best-F1 threshold.

**Variants.**

- GRCh38-only-graph models add `--site-features-pon-only` to either recipe: the feature files give only the PoN
  tags (post-PoN validation, `--best-by postpon`, the call rule), and the model gets no population features as
  input. A model that sees the population AF of each site can use it instead of the reads, and a comparison of
  graphs should not give that input to the linear-reference arm.
- `--drop-planes path_count` trains a model without the haplotype-path-count plane; it never reads channel 6.

**Released models.** Six-tumor models (HG008T, COLO829T, HCC1395T, H1437T, H2009T, HCC1954T) per platform
(Illumina, PacBio HiFi, ONT) and kind (SNV, INDEL), trained with the recipes on tensor sets of the HPRC v2.1 d46
graph (the build's `--haplotypes 464`). Tensor sets for them are built on that graph with the same `--haplotypes`.

- A checkpoint with site features records the directory it was trained with; give `predict --site-features DIR`
  with the directory of the predicted set's feature files.
- `graph_vcf` applies the call rule the checkpoint records, and writes the rule and threshold it applied to the
  VCF header (`##pansoma_call`, `##pansoma_threshold`) and to `<name>.graph.stats.json`. The released checkpoints
  (written by `export`) record the rule of their recipe: SNV postpon-recall at 0.95; INDEL postpon-recall at 0.8
  for Illumina and PacBio HiFi, postpon for ONT.
- A checkpoint trained with `--best-by postpon` that records no `call_rule` counts as postpon-recall at 0.8;
  `graph_vcf --threshold` and `--target-recall` apply another rule or recall to any checkpoint.

## Input planes (36, `encode.PLANES`)

The stored channels are 0 read base, 1 base quality, 2 site allele, 3 MAPQ, 4 alignment operation, 5 graph base,
6 path count and 7 strand. A cell without evidence is 0 in every channel.

| planes | source | values |
|---|---|---|
| `read_base=1..6`, `site_allele=1..6`, `graph_base=1..6`, `operation=1..6` | ch0, ch2, ch5, ch4 | 0/1 (A C G T N gap; M X I D complex aligned-gap) |
| `strand=1..2` | ch7 | 0/1 |
| `base_quality`, `mapping_quality`, `path_count` | ch1, ch3, ch6 | masked z-score, 0 where invalid or no read |
| `covered`, `bq_missing` | ch4 > 0; covered and ch1 = −1 | 0/1 |
| `differs` | covered and ch0 ≠ ch5 | 0/1 |
| `row_A1`, `row_ALT`, `row_REF`, `row_OTHER` | `row_groups` of the summary | 0/1 on the covered cells of the row |

- **One-hot categories** are not normalized, so no base or operation is "larger" than another.
- **Row blocks.** The row's site block comes from the summary's `row_groups`, as DeepVariant's
  `read_supports_variant` filled over the whole read: A1 (the representative allele), ALT (A2…Ak), REF or OTHER.
- **Flags.** `covered` and `bq_missing` mark real data, because MAPQ 0 and BQ 0 are legal values.
- Every plane is exactly 0 on padding. The width is zero-padded from 101 to 104 so that the 4×4 stride-4 stem also
  covers column 100. `--drop-planes PLANE ...` leaves planes out of the input.

## Normalization

BQ, MAPQ and path count get a masked z-score: (value − mean) / std on the valid covered cells (BQ ≥ 0, MAPQ ≥ 0,
path count > 0) and 0 elsewhere. The statistics are the mean and std over the valid covered cells of up to
`--stats-samples` (20,000) tensors; labels are not used.

- **BQ is z-scored per dataset** (a dataset is a set's `SNV/` or `INDEL/`; config `dataset_norm`), with the
  statistics of its own tensors from all its chromosomes.
  - Training fits one row per training dataset (checkpoint `dataset_stats`, `dataset_stats.json`; kept on
    `--resume`). `predict` takes that row for a training dataset (the same directory) and fits one the same way on
    any other, whatever `--chroms` is.
  - BQ scales depend on the instrument, chemistry and basecaller (4-level binned BQ on HG008T Illumina, a median
    of 30 on COLO829T Illumina; mean BQ 41.2 on HG008T ONT, 29.8 on COLO829T ONT), so a model sees each dataset's
    BQ relative to that dataset. This aligns the datasets' means and spreads, not the shape of their distributions,
    and not the reads of two sequencing runs mixed inside one dataset.
- **MAPQ and path count use the training statistics** (checkpoint `stats`, `stats.json`), fitted once on the
  training tensors. Path count is a property of the graph, stored relative to its haplotypes. MAPQ comes from the
  pipeline's own vg alignment and has the same scale for every dataset (HG008T and COLO829T within 0.12 SD per
  platform), while its mean depends on the regions the tensors come from (chr1 alone is 0.5 SD below chr2-22 on
  ONT).
- `predict` reports each channel's shift from the nearest training dataset, in that dataset's SDs
  (`.metrics.json` `normalization`), and warns when MAPQ or path count is more than 0.5 SD off.

## Data and index

`data.KindIndex` reads each `<set>/<KIND>/`:

- `manifest.json` (shape, the channel-6 storage `tensor_storage`, the build's `parameters.haplotypes`) and the label
  files `*_labels.npy`;
- from every summary record: `candidate_id`, `node_id`, `shard_file`, `index_within_shard`, `row_groups` and the
  site's numbers (`data.SCALARS`: coverage, allele counts and AFs before the row cap, event length). The negative
  sampling uses the AF (`--keep-non-af`); they are not a model input;
- from `<chrom>_labels.ndjson` (the summary's order, checked by candidate id): each tensor's reason, off-reference
  flag (its node is off the GRCh38 path), confident-region flag, GRCh38 position (off the reference: the anchor's
  middle) and, for label 1, the somatic truth ids it stands for.

The index is cached in `--cache-dir` (default `<output>/index_cache`) as `<sample>.<set>.<KIND>.<path hash>.npz`
plus `.candidates.txt`, and rebuilt when `labels.manifest.json` changes (format, version, rules_sha256, created,
tensors, the AF floors) or with `--rebuild-index`. Reading the summaries takes about a minute per 2.5 M tensors.
Jobs can share a cache: each process writes its own temporary files, then renames them.

**Unlabelled sets.** A set without `labels.manifest.json` (a new sample) is indexed from its summaries alone: every
tensor −1 with reason `unlabelled`, in the region, its GRCh38 allele from the summary's `grch38` (merge
`--reference-path`; a summary without it is refused). `predict`, `site_features build`, `graph_vcf` and
`linear_vcf` run on it; its test metrics are empty.

**Channel 6 storage.** The path count is stored as `int8-count-haplotypes100`: relative to the build's
`--haplotypes` H, so that a node every haplotype visits is 100 on any graph (`indexed_gam_pipeline_v4/README.md`,
"Tensor format"). A set with another `tensor_storage` is refused. The checkpoint records the storage and the H of
its training sets (`path_count_storage`, `path_count_haplotypes`). `train --resume` and `predict` refuse sets coded
otherwise than the checkpoint; a set built with another `--haplotypes` is predicted with a note, and
`.metrics.json` records `path_count` (the set's storage and H, the checkpoint's H). For a model trained with
`--drop-planes path_count`, `path_count_storage` is null and these checks do not apply.

**Reading.** Validation, prediction and the statistics read each tensor with one `pread` (161.6 KB at 200 rows) in
DataLoader workers. There is no memory map: mapped pages stay in every worker's RSS, and a scheduler's summed-RSS
limit counts them once per worker. The workers come from a forkserver and their start is retried
(`train.retry_workers`, up to 3 times): jobs started together on one node can lose the workers' semaphores in
`/dev/shm`. Training reads chunks instead ("Chunk cache and performance").

## Site features and the post-PoN thresholds

**Build.** `site_features build` (quick start, step 1) writes `DIR/<SET>.<KIND>.npz` from the label-free
`<chrom>_variant_summary.ndjson` files; SET is the directory above `tensors/`, e.g. `HCC1395T_ONT_d46`. Per tensor,
in index order:

- `popaf_exact`: the largest gnomAD / CoLoRSdb AF of the exact allele (INDEL: left-aligned);
- `popaf_pos`: the largest AF of any allele of the kind at its position;
- `pon_tag`: the tag of the PoN rule of `scripts/filter_panel_of_normals.py` for the kind, the same exact-record
  match the PoN filter applies (SNV: all four databases, hence `--dbsnp` and `--g1000`);
- `hp_len`: the homopolymer length of an INDEL allele (0 for SNV);
- −1 / 0 for a tensor without a GRCh38 allele (off-reference).

The file records the PoN rule's constants and the script's sha256. The labels do not enter it, so a relabel keeps
it valid.

**Checks.** `--site-features DIR` reads the files. A file whose chromosomes, per-chromosome counts or
`candidates_sha1` (sha1 of the index's candidate ids joined by newlines) disagree with the index is refused, as is
a missing file, a file of another PoN rule, a file that gives an off-reference tensor an allele, or a tensor with a
GRCh38 allele none.

**Model input.** The model gets five numbers per tensor through a fixed map to [0, 1], not a z-score
(`site_features.TRANSFORM`): `1 + log10(AF + 1e-6) / 6` for the two AFs, the tag, `min(hp_len, 20) / 20` and a
has-GRCh38 flag.

- The checkpoint records `site_features` (directory, `VERSION`, names, transform, each set's `candidates_sha1` and
  PoN rule) and `feature_files` (the sha256 of each feature file read, per `<SET>.<KIND>`).
- `predict` loads the same directory (or `--site-features DIR`) for every predicted set and stops, with no output
  written, when a file is missing or stale. It warns (stderr, `.metrics.json` `feature_files` /
  `feature_file_warnings`) when a training set's file has changed or a file comes from another version of the PoN
  script.
- With `--site-features-pon-only` the files give only the PoN tags: the five numbers are not a model input, the
  checkpoint records no `site_features` (`feature_files` lists the files under `pon_tags`) and `predict` reads no
  feature file.

**Post-PoN validation** (`metrics.postpon_report`, `val.postpon`). With site features each validation also reports
the result after the PoN: the PoN-tagged tensors are never called, so their positives are misses; the others are
called at p_somatic ≥ t. The checkpoint's `val` gets `somatic_threshold_postpon` (the post-PoN best-F1 threshold),
`somatic_at_recall_postpon` (the thresholds at recall 0.5, 0.8, 0.9, 0.95 of every positive),
`somatic_at_recall_postpon_callable` (the same for the callable positives, those the PoN does not tag) and, with
the truth-level validation, `truth_threshold_postpon`.

**Selection and call rule.** `best.pth` is the epoch with the highest per-tensor validation somatic F1 (ties: the
lower validation loss): the pre-PoN F1 with `--best-by f1` (the default), the post-PoN F1 with `--best-by postpon`
(needs `--site-features`). `best.select` records the selection; `--resume` with another selection chooses the best
epoch afresh. The stored `somatic_threshold` is the pre-PoN best-F1 threshold in both cases. The checkpoint also
records its call rule (`call_rule`, `call_recall`), the PASS threshold `graph_vcf` applies by default:

| training | `call_rule` | PASS threshold |
|---|---|---|
| `--best-by postpon` | `postpon-recall` | the highest p_somatic at which the post-PoN validation recall of the callable positives reaches `--call-recall` (0.8 by default): `somatic_at_recall_postpon_callable` |
| `--best-by postpon --call-rule postpon` | `postpon` | the post-PoN validation best-F1 threshold, `somatic_threshold_postpon` |
| `--best-by f1` | `recall` | the highest p_somatic at which the validation somatic recall reaches `graph_vcf --target-recall` (0.9 unless given): `somatic_at_recall` |

## Training

Defaults of `train`: `--epochs 30`, `--batch-size 64` (per GPU), `--lr 1e-4`, `--weight-decay 0.05`,
`--warmup-epochs 1` (linear warm-up, then a cosine schedule), `--class-weights balanced`, `--non-fraction 1.0`,
`--depths 3 3 27 3`, `--dims 192 384 768 1536`, `--front 64 64`, `--drop-path 0.1`, `--amp bf16`.

- **Split.**
  - `--test-chroms` (default chr1; `--test-chroms` alone: none) leaves chromosomes out of every set.
    `--set-test-chroms SET CHROM ...` (repeatable; SET is one of `--tensors`) leaves autosomes out of one set only,
    e.g. a test sample's chromosome while the other sets train on theirs (the checkpoint's `chroms.set_test`).
  - Training uses every other autosome (`--train-chroms` limits it, e.g. for a quick test).
  - `--val-fraction 0.05` of the `--val-block-nodes 20000`-node blocks of the training chromosomes validate (about
    1 Mb per block on the HPRC graphs). Whole blocks, chosen by (chromosome, block, `--seed`), so validation tensors
    share no reads with training tensors. `--val-chroms` validates on whole chromosomes instead.
- **Imbalance.**
  - `--class-weights balanced|sqrt|pow:E|none|w0,w1,w2`: balanced is n / (3 n_c) over one epoch's tensors, sqrt
    its square root, pow:E its power E. The loss is normalized by the batch's summed weights, so scaling all three
    weights changes nothing.
  - `--non-fraction F` < 1: each epoch takes every somatic and germline tensor and a fresh random fraction F of the
    non tensors. With `--keep-non-af A` the non tensors with AF ≥ A are taken every epoch and only the others are
    sampled; the class weights then use all training tensors and the sampled non tensors get loss weight 1/F, so
    each epoch's loss stays an estimate of the loss over all non tensors, whatever their AF.
    `--no-importance-weights` gives them weight 1 instead (the SNV recipe).
- **Label reasons** (the label files are never changed).
  - `--ignore-reasons R ...` treats the tensors of those label reasons as −1 in training and validation. Both
    recipes leave out `residual_partial_somatic_truth allele_partial_somatic_truth`. For SNV these are SNV tensors
    that partially match an INDEL truth (mostly read-end SNV shadows of the INDEL): they teach the model low-AF
    artefacts next to germline INDELs, and as SNV calls they never match the truth.
  - `--non-reasons R ...` trains and validates the tensors of reason R as non (0) where they lie inside the
    benchmark (the confident region or the somatic truth BED; outside it they stay −1), e.g.
    `repeat_indel_without_truth` (INDELs in GRCh38 homopolymers / tandem repeats without a truth allele).
  - `--non-reasons-in-bed R ...` does the same where the tensor's GRCh38 position is inside the somatic truth BED,
    e.g. `outside_confident_region` (inside the somatic BED, outside the germline BED).
  - `predict` scores the same tensors as non (the checkpoint's arguments); the calls do not depend on it.
    Off-reference candidates without a truth match stay −1 in training (`off_reference_no_truth_match`).
- **Optimizer.** AdamW; `--weight-decay` applies to the weight matrices, not to biases, norm weights and the GRN
  gamma / beta.
- **Several GPUs.** `torchrun --nproc_per_node=N -m pansoma_net_v2.train --ddp ...`. Rank 0 builds the index and
  chunk caches and fits the statistics; the validation is gathered over all ranks.
- **Memory.** `--micro-batches K` runs the forward and backward of each batch in K parts (gradient accumulation):
  the same update as the whole batch, with the loss normalized over the whole batch, and the GPU memory of one
  part.
- **Also.** `--resume CHECKPOINT` (keeps the checkpoint's statistics, the per-dataset ones too; the model
  configuration must be the same), `--seed`, `--num-workers` (DataLoader workers of the statistics; 0 also reads
  the validation without workers), `--val-workers`, `--prefetch-factor`, and the options under "Model" and "Chunk
  cache and performance".

**Outputs** in `--output`: `args.json` (the options), `train.log`, `metrics.jsonl` (per epoch the training loss and
accuracy, speed, GPU peak memory and the validation report), `stats.json` (the training statistics),
`dataset_stats.json` (one row per training dataset), `last.pth` and `best.pth`.

A checkpoint holds `format: pansoma_net_v2`, `config`, `model_state_dict` (the encoder's training statistics are
buffers in it), the optimizer and scheduler states, `epoch`, `best`, `val` (the validation report of its epoch),
`somatic_threshold`, `call_rule`, `call_recall`, `stats`, `dataset_stats`, `site_features`, `feature_files`,
`classes`, `planes`, `tensor_shape`, `path_count_storage`, `path_count_haplotypes`, `data` (the training
directories, their label provenance and counts), `chroms` (the split) and `args`. Rebuild the model with
`PansomaNetV2.from_checkpoint(path)`.

`python -m pansoma_net_v2.export --checkpoint RUN/best.pth --output MODEL.pth` writes a checkpoint for release:
the same content without the optimizer and scheduler states (about a third of the size), plus a `release` record
(the source file's name and sha256, the keys left out). `predict` and `graph_vcf` read it like the checkpoint
itself; `train --resume` needs the full checkpoint. `--call-rule postpon-recall --call-recall R`, `--call-rule
postpon` or `--call-rule recall` records that PASS rule in place of the checkpoint's; it is refused when the
checkpoint's validation report lacks the rule's threshold.

`summary` prints, per epoch: training loss, speed, minutes and GPU peak; validation per tensor (somatic AP, s.F1 /
s.P / s.R at the best threshold t, t itself, and P@R.9, the precision where the somatic recall reaches 0.9); against
the truth VCF at the same t (t.AP, t.F1 / t.P / t.R and the ceiling); the germline argmax F1; and the post-PoN F1
with its threshold. `*` marks the best epoch so far by the run's selection.

## Evaluation (`metrics.py`)

- **Which tensors count.** Validation and the test chromosome score the tensors labelled 0 / 1 / 2, plus the
  off-reference tensors without a truth match (`off_reference_no_truth_match`, −1 for training) as non: test-time
  calling meets them inside the BED, and a somatic call on one is a false positive. The other −1 are left out,
  because calling drops them without truth: outside the BED (`outside_confident_region`), below the label AF floors
  (`below_snv_min_af`, `below_indel_min_af`) and no GRCh38 position (`not_on_unique_grch38_node`). Training uses
  only 0 / 1 / 2.
- **The confident region.** Labels 1 and 2 outside the confident region (somatic BED ∩ germline BED of the labels,
  the labeller's test in `bed.py`) are trained on but not scored: the test drops them with the BED.
- **Per tensor.** Each report has the somatic and germline average precision (PR-AUC), the argmax precision /
  recall / F1 per class, the somatic threshold t of the best F1, and the thresholds at somatic recall 0.5, 0.8, 0.9
  and 0.95 (`somatic_at_recall`). With t, a tensor is somatic when p_somatic ≥ t, and otherwise the larger of non
  and germline.

**Against the truth VCF** (`metrics.truth_report`, the `truth` entry of each report). Per tensor, a truth allele
can count twice (two partial INDEL tensors of one truth) or not at all (no tensor). So each report also scores the
truth alleles themselves:

- The truth alleles are the somatic truth rows of the set's `somatic.recall.tsv` that pass and lie in the BED, of
  the model's kind (SNV: SNP; INDEL: DEL, INS), on the scored chromosomes.
- Each labelled-1 tensor stands for the truth alleles its labels record: the representative allele's matches, or
  `partial_truth` for a partial match.
- A truth allele scores the highest p_somatic of its tensors. A truth allele without a tensor is a miss at every
  threshold.
- A false call is a somatic call on a tensor scored 0 or 2 (off-reference no-match tensors included).
- A tensor of the other kind's truth (an SNV tensor that partially matches an INS or DEL truth) is somatic for
  training and per tensor. Against the truth VCF, the truth allele it finds is a true call, counted once
  (`other_tp`), but not in the recall, which is over the model's kind. A labelled-1 tensor whose truth alleles
  count for neither kind (not PASS, outside the BED) is neither (`unmatched_tensors`).
- Precision = distinct truth alleles found (either kind) / (those + false calls); recall = found / all truth
  alleles of the kind; `ceiling` = the recall if every tensor were called; AP over the same ranking;
  `at_threshold` uses t, `best` the best-F1 threshold.
- Validation: a truth allele belongs to the validation block that holds its position (each block starts at its
  first tensor), so validation truth alleles without a tensor count as misses there too.

## Prediction (`predict`)

`predict` writes, for every tensor of the chosen chromosomes, `<sample>.<set>.<KIND>.predictions.ndjson.gz`. Each
record has chrom, candidate_id, label (truth), test_label (the scored label, null when left out), in_test, reason,
ignored, off_reference, truth_ids (the somatic truth alleles of a labelled-1 tensor), p_non, p_somatic, p_germline
and pred (with the threshold: the checkpoint's `somatic_threshold`, or `--threshold`); with site features also
pon_tag. Off-reference tensors are marked for analysis only; the test scores them like the others.

`.metrics.json` holds the validation's report over the test tensors, with the truth report, and:

- `rules`: several decision rules scored per tensor and against the truth: `threshold_t` (the threshold above),
  `argmax`, `val_recall_0.9` (the checkpoint's validation threshold at somatic recall 0.9) and, with site features,
  the rules after the PoN (tagged tensors never called): `val_recall_0.9_pon`, `threshold_t_pon`,
  `val_postpon_recall` (the checkpoint's postpon-recall call rule), `val_postpon` and `val_postpon_truth`;
- the counts of test tensors on off-reference nodes, of ignored tensors and of tensors scored as non;
- `normalization` (the per-dataset channels, the dataset's statistics, their `source`: checkpoint for a training
  dataset, otherwise fitted, and the `shift` from the nearest training dataset), `path_count`, `checkpoint`,
  `feature_files` and `feature_file_warnings`.

`--ignore-reasons` (default: the checkpoint's training `--ignore-reasons`) leaves those reasons out of the test like
−1; their records keep label, reason and truth_ids and say `ignored: true`. INDEL sets are the exception to the
default: the partial somatic matches (`residual_partial_somatic_truth`, `allele_partial_somatic_truth`) stay in the
INDEL test as 1, so a called INDEL tensor of another length in the same homopolymer (or a residual edit next to a
graph allele) counts its truth as found in the per-tensor and truth-level numbers. SNV tests leave them out. The
calls, and so rtg vcfeval, do not change: there such a call is an allele of the wrong length. `--non-reasons`
overrides the checkpoint's training `--non-reasons`.

## Calls: graph VCF → GRCh38 VCF → PoN → rtg vcfeval

**`graph_vcf`.** One record per tensor: the site's representative allele A1, the allele the model scores. Inputs
are the predictions of one kind, the set's summaries and the checkpoint (the one in predict's `.metrics.json`, or
`--checkpoint`). Labels and truth are not read.

- Coordinates: CHROM is the node ID, POS is 1-based on the node's forward strand, and ID is the candidate ID.
- INDEL padding uses the node base before the event. At node offset 0 it uses the base after the event, or N (flag
  NOPAD) when the deletion ends at a node end.
- INFO holds the exact event (START, KIND, EVREF, EVALT, PATH), P_SOMATIC / P_GERMLINE / P_NON, and the site.
- FORMAT holds A1's read support: GT (always 0/1: the model does not genotype), DP, AD and AF.
- QUAL = −10 log10(1 − p_somatic), at most 50. rtg rounds scores to 3 decimals, so p near 1 would collapse on a
  linear scale.
- FILTER:
  - PASS: called somatic, i.e. p_somatic ≥ the threshold of the checkpoint's call rule (the table above): for the
    SNV recipe the post-PoN validation threshold at recall 0.95 of the callable positives, for the INDEL recipe the
    same at recall 0.8 (ONT: the post-PoN best-F1 threshold). The PoN itself is applied later.
  - LowQual: not called.
  - LowAF: AF below `--min-af`, by default the AF floor of the checkpoint's training labels (the label step's
    optional `--snv-min-af` / `--indel-min-af`; none when the training labels had no floor, and then no record is
    LowAF). A relabel of the predicted set, or a new sample without labels, does not change it.
- `--threshold T` sets the threshold; `--threshold postpon-recall`, `postpon` and `recall` pick a rule;
  `--target-recall` sets the recall of the postpon-recall or recall rule; `--threshold predict` keeps `predict`'s
  own call (the best-F1 threshold).
- Tensors with p_somatic < `--min-score` (0.01) that are not called are left out. The LowQual records give vcfeval
  its curve.

**`linear_vcf`.** Each event is projected with `tensor_postprocessing`'s `ReferencePath.linear`, the projection
merge stored as the summaries' `grch38`.

- The projected REF must equal the FASTA, or the run stops.
- INDELs are left-aligned on the FASTA (INFO LEFTSHIFT) and padded from it.
- Records of one GRCh38 allele are merged (INFO MERGED, MERGED_ALT; ID lists every candidate). The same insertion
  is often seen at the end of one node and at the start of the next. The kept record is a PASS one if any, else
  the most probable.
- Events with no GRCh38 position go unchanged to `<name>.linear.unplaced.vcf.gz`, in graph coordinates. These are
  off-reference nodes, and deletions over nodes that are not GRCh38 neighbours. Placing them would need the graph's
  edges.

**CHM13 VCF (optional).** The same `linear_vcf` on the graph's CHM13 reference path writes the calls in T2T-CHM13
coordinates. Both HPRC graphs carry CHM13 as an unfiltered reference path next to GRCh38. The path is clipped
(centromeric satellites, for example), so it is several walks per chromosome: 109 in v1.1 d9, 93 in v2.1 d46.

```bash
python -m pansoma_net_v2.linear_vcf --graph-vcf $RUN/vcf_chr1/$N.graph.vcf.gz \
    --reference-path GRAPH.chm13_path --fasta chm13v2.0_maskedY_rCRS.fa --output $RUN/vcf_chr1/$N.chm13.vcf.gz
```

- The CHM13 reference path is built once per graph: `graph_prep ref-path-scan --reference-sample CHM13`, then
  `ref-path-check` against the CHM13 FASTA (`indexed_gam_pipeline_v4/README.md`, "Tools"). Use the FASTA the path
  was checked with: chm13v2.0_maskedY_rCRS.fa for HPRC v2.1 d46; chm13v2.0.fa with `--exclude-contigs chrY` for
  HPRC v1.1 d9, whose CHM13 chrY walks are GRCh38's chrY.
- The header says `##pansoma_coordinates=CHM13`. Records, merging, left-alignment and the REF check are those of
  the GRCh38 VCF.
- Unplaced on CHM13 (`<name>.chm13.unplaced.vcf.gz`): nodes off the CHM13 path. These include GRCh38's own alleles
  where CHM13 differs, and the sequence the CHM13 path clips. A call can be placed on one reference and not on the
  other, so the CHM13 and GRCh38 VCFs do not hold the same records.
- No PoN and no evaluation: the PoN VCFs and the truth sets are on GRCh38.

**PoN** (`scripts/filter_panel_of_normals.py`; in `vcfeval` with `--pon` or `--pon-vcf`, optional). Four indexed
VCFs in the order gnomAD, dbSNP, 1000G, CoLoRSdb. A record is matched by allele, with the rule of its kind:

- SNV: gnomAD / CoLoRSdb at AF ≥ 0.0001, dbSNP records not flagged somatic, 1000G.
- INDEL: gnomAD / CoLoRSdb only, at AF ≥ 0.01 when the ALT changes a homopolymer of ≥ 8 bases and at AF ≥ 0.0001
  otherwise. Somatic homopolymer INDELs are often population alleles at AF 0.001–0.05, so they need the higher
  floor. Under the SNV rule 544 of the 635 INDEL truth records of HG008T chr1 would be tagged, and no caller could
  recall more than 14 % after it.
- The homopolymer comes from the reference FASTA: the calls' `##reference` (written by `linear_vcf`), or `--fasta`.
- Matched records get FILTER PanelOfNormals (the script's `--drop-matched` removes them instead). `vcfeval` also
  runs the filter over the truth records, which shows how much recall the PoN leaves to any caller. `--pon-vcf`
  reuses the tagged calls of another `vcfeval` run, e.g. to evaluate the same calls with and without a BED.

**`vcfeval`.**

- **Truth.** The PASS truth records of the kind on the predicted chromosomes (the calls' `##pansoma_chromosomes`).
- **rtg vcfeval.** Always with `--squash-ploidy --sample ALT,ALT -f QUAL`: it compares alleles only, because the
  calls carry no genotype and a truth set can be sites-only. `--bed` restricts the evaluation to the benchmark
  regions. For the calls without the PoN (raw) and, with a PoN, with it (pon), it runs twice:
  - once on the PASS records: the result at the threshold;
  - once with `--all-records` on PASS + LowQual: the curve (best F1, precision at recall 0.5–0.95, ceiling).
- **Reports.** `report.json` and `report.txt` in `--output` (its `vcfeval/` must not exist). Each set's row has
  the result at the threshold and the curve's best F1 with its p_somatic, P, R, TP, FP and FN: a choice on the
  evaluated chromosomes, recorded for reference, never used as the threshold. `report.txt` also gives the PASS
  calls without a GRCh38 position: they are not evaluated, so precision is also shown with them counted as false
  calls.

## Chunk cache and performance

**Reading the training tensors (`chunks.py`).** Random reads cannot keep a GPU busy: on a loaded network file
system one random 161.6 KB read can take tens of milliseconds, while a compiled model on one NVIDIA H100 trains at
about 1,400 tensors/s. The tensors are about 45 % zero bytes; zstd level 1 packs a 512-row chunk (83 MB) about 29×
and unpacks it at about 1.1 GB/s per thread. So the training shards are copied once into a chunk cache: per shard
one `.zst` file of compressed chunks and an `.idx.npy` of their offsets, named by the shard's path, size, mtime and
chunk size (a whole-genome Illumina SNV set: about 440 GB of shards, about 15 GB of chunks). `train` builds the
missing ones first (`--chunk-cache DIR`, default `<cache-dir>/chunks`), or ahead of time:

```bash
python -m pansoma_net_v2.chunks --tensors $SETS --kinds SNV INDEL --index-cache $CACHE --cache $CACHE/chunks
```

Each epoch `chunks.ChunkLoader` takes the epoch's tensors from the sampler (so `--non-fraction` and `--keep-non-af`
apply unchanged), groups them by chunk, reads the chunks in a random order with `--read-threads` (16) threads, and
draws the batches from a shuffled pool of `--window-chunks` (32) chunks at a time, i.e. from about 32 random places
of the genome. `--chunk-rows` (512) is the chunk size. With DDP the chunks are dealt to the ranks by load and every
rank yields the same number of tensors. `--no-chunk-cache` reads the chunks from the raw shards instead.

**GPU.** On CUDA `train` uses bf16 autocast (`--amp off`: fp32), channels_last, fused AdamW and `torch.compile`
(`--no-channels-last`, `--no-compile` turn them off).

- Compilation takes about 2 minutes and makes training about 3 times faster: on one NVIDIA H100 (94 GB) the
  default-size model at batch 256 trains at about 480 tensors/s eager, 630 with channels_last and fused AdamW, and
  1,400 compiled. Above batch 256 the speed stays flat, so a larger batch only changes the optimization.
- Memory: the compiled default-size model takes about 27 GB at batch 256 and 49 GB at batch 512, and fills the
  94 GB at batch 1024. The INDEL recipe's batch of 1024 takes about 23 GB; on a 24 GB GPU use `--micro-batches 4`.
- Triton builds a helper with `-lcuda`. On nodes that ship only the driver's `libcuda.so.1`,
  `env.triton_libcuda()` (called by `train`) points `TRITON_LIBCUDA_PATH` at a private `libcuda.so` link. Without
  it compilation fails whenever that helper is not in Triton's cache.

## Model

`model.PansomaNetV2` = `TensorEncoder` → 1×1 front → `ConvNeXtCBAM` → 3 logits.

- **Front** (`--front 64 64`): two 1×1 convolutions with GELU combine the planes of each cell, and only then does
  the stem mix cells.
- **Backbone**: a 4×4 stride-4 stem, four stages of blocks (`--depths`, `--dims`) with three 2×2 stride-2
  downsamplings, global average pooling and a linear head. The stem and the downsampling layers have no activation.
- **Block**: ConvNeXt V2 with a CBAM (channel, then spatial attention) at the end of the branch: 7×7 depthwise
  convolution, LayerNorm, Linear ×4, GELU, GRN, Linear, CBAM, drop path (`--drop-path`, rising linearly over the
  blocks). A block returns shortcut + branch, so every stage has an identity path. GRN takes each channel's L2 norm
  over the positions and divides it by the mean over the channels, with per-channel gamma / beta.
- **Site features**: `Linear(5, 64)` + GELU, concatenated with the pooled features in front of the head.
- **Size**: 199.6 M parameters at the default `--depths 3 3 27 3 --dims 192 384 768 1536`, 50.4 M for the SNV
  recipe, 8.7 M for the INDEL recipe. Weights start from a truncated normal (std 0.02), biases from 0.

A checkpoint's `config` holds the size, `drop_planes`, the number of site features and four keys with one value in
this code (`scalars` 0, `block` v2, `norm` dataset, `dataset_norm` [base_quality]); `from_checkpoint` refuses a
checkpoint with other values.
