#!/usr/bin/env bash
# Pansoma minimal example: sorted GAM -> target nodes -> tensors -> site features -> SNV + INDEL models ->
# graph VCF -> GRCh38 VCF -> PoN filter (-> rtg vcfeval against the truth, when rtg is on PATH).
#
# Input (DATA; example/make_example.py made it): HG008-T Illumina WGS reads (GIAB) that vg giraffe aligned to the
# HPRC v2.1 d46 graph, the records visiting GRCh38 chr1:242,498,000-243,002,000 (vg gamsort -i); the graph index,
# GRCh38 reference path and chromosome table of that graph cut to the visited nodes; GRCh38 chr1 (no-alt analysis
# set, N outside chr1:242.4-243.1 Mb); the four PoN VCFs and the HG008-T somatic benchmark v0.3 (the GIAB public
# draft) cut to the window; the Illumina SNV and INDEL models (six tumors, trained on chr2-22; chr1 is their
# held-out test chromosome).
#
# Usage (from any directory, in the environment of conda/pansoma-cpu.yml or pansoma-gpu.yml):
#   bash example/run_example.sh DATA OUT [THREADS]        # THREADS default 4; OUT must not exist
# Expected output: example/expected/ (check: python example/check_example.py OUT example/expected).
set -euo pipefail
[ $# -ge 2 ] || { sed -n 2,14p "${BASH_SOURCE[0]}"; exit 2; }
DATA=$(cd "$1" && pwd); OUT=$2; THREADS=${3:-4}
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
[ -e "$OUT" ] && { echo "$OUT exists" >&2; exit 1; }
mkdir -p "$OUT"; OUT=$(cd "$OUT" && pwd)
PY=${PANSOMA_PYTHON:-python}
GRAPH=hprc-v2.1-mc-grch38.d46
GI=$DATA/graph/$GRAPH.chr1_242.5-243Mb.graph_index.sqlite
RP=$DATA/graph/$GRAPH.chr1_242.5-243Mb.grch38_path
CI=$DATA/graph/$GRAPH.chr_node_ranges.tsv
GAM=$DATA/gam/HG008T_Illumina.chr1_242.5-243Mb.sorted.gam
FA=$DATA/reference/GRCh38_no_alt.chr1_masked_outside_242.4-243.1Mb.fa.gz
PON=$DATA/pon; TRUTH=$DATA/truth
S=$OUT/HG008T_Illumina            # sample directory: discovery/ run/ tensors/
T=$S/tensors
cd "$REPO"
t() { local t0=$SECONDS; echo "== $1"; shift; "$@"; echo "   ($(( SECONDS - t0 )) s)"; }

# 0. the native GAM decoder (C++17 + pybind11), once per checkout and Python version
if ! $PY -c "import sys; from indexed_gam_pipeline_v4 import native; sys.exit(native.load()[0] is None)"; then
  t "compile the native decoder" $PY -m indexed_gam_pipeline_v4.native compile
fi

# 1. target nodes (> 5 % of the MAPQ > 5 mappings of a node carry an edit)
t "discover" $PY -m indexed_gam_pipeline_v4.run discover --gam "$GAM" --output "$S/discovery" \
  --graph-index "$GI" --processes "$THREADS"

# 2. tensors with the settings of an Illumina genome run on this graph (464 haplotypes; SNV AF >= 0.05,
#    INDEL AF >= 0.08), merged per chromosome; no labels
t "prepare" $PY -m indexed_gam_pipeline_v4.orchestrate prepare --root "$S/run" --tensors "$T" --gam "$GAM" \
  --nodes "$S/discovery/target_nodes.txt" --node-stats "$S/discovery/node_stats.json" --graph-index "$GI" \
  --haplotypes 464 --tasks "$THREADS" --processes "$THREADS" --gam-cache-mb 1024 \
  --snv-min-af 0.05 --indel-min-af 0.08 --min-variants 3 --max-node-reads 800 \
  --chromosomes autosome --chr-index "$CI" --merge-shard-size 32768 --reference-path "$RP"
t "build + merge" bash "$S/run/run.sh"

# 3. per kind (workflow/call.sh): site features -> predict (CPU or one GPU) -> graph VCF -> GRCh38 VCF -> PoN filter,
#    and with rtg on PATH: rtg vcfeval against the HG008-T somatic benchmark v0.3 inside its BED
export GRAPH_INDEX=$GI REFERENCE_PATH=$RP FASTA=$FA THREADS SITE_FEATURES=$OUT/calls/site_features CACHE=$OUT/calls/index_cache
export PON_GNOMAD=$PON/af-only-gnomad.hg38.chr1_242.4-243.1Mb.vcf.gz
export PON_DBSNP=$PON/Homo_sapiens_assembly38.dbsnp138.chr1_242.4-243.1Mb.vcf.gz
export PON_1000G=$PON/1000g_pon.hg38.chr1_242.4-243.1Mb.vcf.gz
export PON_COLORSDB=$PON/CoLoRSdb.GRCh38.v1.1.0.deepvariant.glnexus.chr1_242.4-243.1Mb.vcf.gz
if "${RTG:-rtg}" version >/dev/null 2>&1; then          # rtg is there and finds its Java
  t "rtg format" "${RTG:-rtg}" format -o "$OUT/reference.sdf" "$FA" >/dev/null
  export SDF=$OUT/reference.sdf
  export TRUTH_VCF=$TRUTH/HG008-T_somatic_smvar_benchmark_v0.3_tumorvariants.chr1_242.4-243.1Mb.vcf.gz
  export TRUTH_BED=$TRUTH/HG008-T_somatic_smvar_benchmark_v0.3_all.chr1_242.5-243Mb.bed
fi
for KIND in SNV INDEL; do
  t "call $KIND" bash "$REPO/workflow/call.sh" "$DATA/models/pansoma_Illumina_${KIND}_hprc-v2.1-d46.pth" "$T" "$KIND" "$OUT/calls"
done
echo "done: $OUT/calls/vcf/HG008T_Illumina.tensors.{SNV,INDEL}.pon.vcf.gz"
