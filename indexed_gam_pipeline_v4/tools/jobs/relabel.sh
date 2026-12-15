#!/bin/bash
# Labels one merged tensor set with this package's truth-label rules (tensor_postprocessing label), the graph's
# reference-path directory and the GRCh38 FASTA. No backup is kept: label replaces a kind's label files only when all
# of them are written, so a failed run leaves the current labels in place.
# Usage: FASTA=GRCh38.fa [sbatch -J NAME -o LOG] relabel.sh TENSORS SOMATIC_VCF SOMATIC_BED GERMLINE_VCF GERMLINE_BED TRUTH_DIR [SNV_MIN_AF [INDEL_MIN_AF]]
# SNV_MIN_AF, INDEL_MIN_AF: lower-AF SNV / INDEL tensors become -1; '' skips one (e.g. '' 0.10).
# Runs under bash or as a Slurm job (the #SBATCH lines are its resource request; add your partition with sbatch -p).
# Environment: FASTA (required: the GRCh38 FASTA of the graph's reference path, with .fai), PANSOMA_PYTHON (the Python
# of the Pansoma environment; default python on PATH), IGNORE_REPEAT_INDELS=1 (label --ignore-repeat-indels: INDELs in
# a homopolymer >= 7 bp or STR without a truth allele -1, for truth sets that leave them out: SEQC2, CASTLE),
# REFERENCE_PATH (the ref-path-scan directory of the set's graph; default: the one its current labels used,
# reference_path in TENSORS/SNV/labels.manifest.json).
# Runs the package it lives in (<package>/tools/jobs/).
# -c 9 / --mem=22G: label's recall scan reads the filtered-candidate streams in 8 processes besides the main one
# (recall_scan).
#SBATCH -c 9
#SBATCH --mem=22G
#SBATCH -t 6:00:00
set -euo pipefail
S=${BASH_SOURCE[0]}  # sbatch runs a copy of this file; the submitted path is in the job record (always absolute)
[ -f "$(dirname "$S")/../../__init__.py" ] ||
  S=$(scontrol show job "${SLURM_JOB_ID:?this copy is not in <package>/tools/jobs/ and not a Slurm job}" | sed -n 's/^ *Command=\([^ ]*\).*/\1/p')
PKG=$(cd "$(dirname "$S")/../.." && pwd)
[ -f "$S" ] && [ -f "$PKG/__init__.py" ] || { echo "Error: $S is not in <package>/tools/jobs/"; exit 1; }
echo "package: $PKG"
[ $# -ge 6 ] && [ $# -le 8 ] || { sed -n 5p "$S"; exit 2; }
abs() { case $1 in /*) echo "$1" ;; *) echo "$PWD/$1" ;; esac; }  # the job runs from the package's parent
FASTA=$(abs "${FASTA:?set FASTA to the GRCh38 FASTA}")
T=$(abs "$1"); SV=$(abs "$2"); SB=$(abs "$3"); GV=$(abs "$4"); GB=$(abs "$5"); TD=$(abs "$6"); AF=${7:-}; IAF=${8:-}
PY=${PANSOMA_PYTHON:-python}
grep -qE '"layout": "chromosome-shards(-v1)?"' "$T/SNV/manifest.json" 2>/dev/null || { echo "$T is not merged"; exit 1; }
RP=${REFERENCE_PATH:-}
if [ -z "$RP" ] && [ -f "$T/SNV/labels.manifest.json" ]; then
  RP=$($PY -c 'import json, sys; print(json.load(open(sys.argv[1])).get("reference_path") or "")' "$T/SNV/labels.manifest.json")
fi
[ -n "$RP" ] || { echo "$T has no labels.manifest.json with a reference_path: set REFERENCE_PATH"; exit 1; }
RP=$(abs "$RP"); echo "reference path: $RP"
cd "$(dirname "$PKG")"
/usr/bin/time -v $PY -m "$(basename "$PKG")".tensor_postprocessing label --tensors "$T" \
  --reference-path "$RP" \
  --fasta "$FASTA" \
  --somatic-vcf "$SV" --somatic-bed "$SB" --germline-vcf "$GV" --germline-bed "$GB" --truth-dir "$TD" \
  ${AF:+--snv-min-af $AF} ${IAF:+--indel-min-af $IAF} $([ "${IGNORE_REPEAT_INDELS:-0}" = 1 ] && echo --ignore-repeat-indels)
