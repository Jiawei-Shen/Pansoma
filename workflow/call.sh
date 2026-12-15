#!/usr/bin/env bash
# Somatic calls of one tensor set and kind with a trained model:
#   predict -> graph VCF -> GRCh38 VCF -> panel-of-normals filter [-> rtg vcfeval against a truth VCF]
# The tensor set needs no labels (a new sample: `orchestrate prepare` without truth, merged with --reference-path).
# For a model trained with site features the set's file is built into SITE_FEATURES when it is not there yet.
#
# Usage: call.sh CHECKPOINT TENSORS KIND OUT
#   CHECKPOINT a model of KIND (SNV | INDEL) for the sample's platform; TENSORS the merged set (<sample>/tensors);
#   OUT a directory, shared by both kinds: predict/, vcf/<name>.<KIND>.{graph,linear,pon}.vcf.gz (and eval/<KIND>/
#   with a truth VCF)
# Environment:
#   GRAPH_INDEX, REFERENCE_PATH   <graph>.graph_index.sqlite and <graph>.grch38_path of the set's graph
#   FASTA                         the GRCh38 FASTA of that reference path (with .fai)
#   PON_GNOMAD, PON_DBSNP, PON_1000G, PON_COLORSDB   the four indexed PoN VCFs
#   SITE_FEATURES                 site-feature directory (default OUT/site_features)
#   CHROMS                        chromosomes to call, space-separated (default: all of the set)
#   THRESHOLD                     graph_vcf --threshold (default: the checkpoint's call rule), e.g. postpon
#   TRUTH_VCF, SDF [, TRUTH_BED]  with both: rtg vcfeval of the calls, raw and after the PoN (RTG: rtg, default on PATH)
#   PANSOMA_PYTHON (default python), BCFTOOLS (default bcftools), THREADS (default 4), CACHE (index cache directory)
# The final calls are the PASS records of OUT/vcf/<name>.<KIND>.pon.vcf.gz.
set -euo pipefail
[ $# -eq 4 ] || { sed -n 2,20p "${BASH_SOURCE[0]}"; exit 2; }
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
abs() { case $1 in /*) echo "$1" ;; *) echo "$PWD/$1" ;; esac; }
CKPT=$(abs "$1") TENSORS=$(abs "$2") KIND=$3 OUT=$(abs "$4")
: "${GRAPH_INDEX:?GRAPH_INDEX}" "${REFERENCE_PATH:?REFERENCE_PATH}" "${FASTA:?FASTA}"
: "${PON_GNOMAD:?PON_GNOMAD}" "${PON_DBSNP:?PON_DBSNP}" "${PON_1000G:?PON_1000G}" "${PON_COLORSDB:?PON_COLORSDB}"
GRAPH_INDEX=$(abs "$GRAPH_INDEX") REFERENCE_PATH=$(abs "$REFERENCE_PATH") FASTA=$(abs "$FASTA")
PONS=("$(abs "$PON_GNOMAD")" "$(abs "$PON_DBSNP")" "$(abs "$PON_1000G")" "$(abs "$PON_COLORSDB")")
SF=$(abs "${SITE_FEATURES:-$OUT/site_features}")
PY=${PANSOMA_PYTHON:-python} T=${THREADS:-4}
CACHE=$(abs "${CACHE:-$OUT/index_cache}")
if [ -n "${TRUTH_VCF:-}" ] && [ -n "${SDF:-}" ] && [ -e "$OUT/eval/$KIND" ]; then
  echo "$OUT/eval/$KIND exists: remove it to evaluate again" >&2; exit 1
fi
mkdir -p "$OUT"
cd "$REPO/machine_learning"

# the names predict and site_features give the set
read -r NAME SET < <($PY -c "
import sys; from pathlib import Path
t = Path(sys.argv[1]).resolve()
print(f'{t.parent.name}.{t.name}', t.parent.name if t.name == 'tensors' else t.name)" "$TENSORS")
# site features, when the model reads them
NEEDS=$($PY -c "
import sys, torch
print(int(bool(torch.load(sys.argv[1], map_location='cpu', weights_only=False, mmap=True)['config'].get('site_features'))))" "$CKPT")
site=()
if [ "$NEEDS" = 1 ]; then
  if [ ! -s "$SF/$SET.$KIND.npz" ]; then
    FASTA=$FASTA PON_GNOMAD=${PONS[0]} PON_DBSNP=${PONS[1]} PON_1000G=${PONS[2]} PON_COLORSDB=${PONS[3]} THREADS=$T CACHE=$CACHE \
      bash "$REPO/workflow/site_features.sh" "$TENSORS" "$KIND" "$SF"
  fi
  site=(--site-features "$SF")
fi
$PY -u -m pansoma_net_v2.predict --checkpoint "$CKPT" --tensors "$TENSORS" --kinds "$KIND" --output "$OUT/predict" \
  --cache-dir "$CACHE" --num-workers "$T" ${CHROMS:+--chroms $CHROMS} "${site[@]}"
V=$OUT/vcf/$NAME.$KIND
$PY -u -m pansoma_net_v2.graph_vcf --predictions "$OUT/predict/$NAME.$KIND.predictions.ndjson.gz" --tensors "$TENSORS" \
  --kind "$KIND" --graph-index "$GRAPH_INDEX" --checkpoint "$CKPT" --output "$V.graph.vcf.gz" ${THRESHOLD:+--threshold "$THRESHOLD"}
$PY -u -m pansoma_net_v2.linear_vcf --graph-vcf "$V.graph.vcf.gz" --reference-path "$REFERENCE_PATH" --fasta "$FASTA" \
  --output "$V.linear.vcf.gz"
$PY -u "$REPO/scripts/filter_panel_of_normals.py" "$V.linear.vcf.gz" "$V.pon.vcf.gz" --pon "${PONS[@]}" --fasta "$FASTA"
if [ -n "${TRUTH_VCF:-}" ] && [ -n "${SDF:-}" ]; then
  $PY -u -m pansoma_net_v2.vcfeval --calls "$V.linear.vcf.gz" --pon "${PONS[@]}" --fasta "$FASTA" \
    --truth "$(abs "$TRUTH_VCF")" ${TRUTH_BED:+--bed "$(abs "$TRUTH_BED")"} --sdf "$(abs "$SDF")" --rtg "${RTG:-rtg}" \
    --threads "$T" --output "$OUT/eval/$KIND"
fi
echo "calls: $V.pon.vcf.gz (PASS records)"
