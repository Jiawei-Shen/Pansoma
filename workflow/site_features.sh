#!/usr/bin/env bash
# The site features of one tensor set and kind: <OUT>/<SET>.<KIND>.npz (pansoma_net_v2.site_features build), the file
# train --site-features and predict read. Needed for every training set and every predicted set of a model trained
# with site features. <SET> is the name of the directory above TENSORS when TENSORS is called "tensors".
#
# Usage: site_features.sh TENSORS KIND OUT
# Environment: FASTA (the GRCh38 FASTA of the graph's reference path, with .fai), PON_GNOMAD, PON_DBSNP, PON_1000G,
#   PON_COLORSDB (the four indexed PoN VCFs; INDEL reads only gnomAD and CoLoRSdb), PANSOMA_PYTHON (default python),
#   BCFTOOLS (default bcftools), THREADS (chromosomes built in parallel; default 8), CACHE (index cache directory).
set -euo pipefail
[ $# -eq 3 ] || { sed -n 2,9p "${BASH_SOURCE[0]}"; exit 2; }
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
abs() { case $1 in /*) echo "$1" ;; *) echo "$PWD/$1" ;; esac; }
TENSORS=$(abs "$1") KIND=$2 OUT=$(abs "$3")
: "${FASTA:?FASTA}" "${PON_GNOMAD:?PON_GNOMAD}" "${PON_COLORSDB:?PON_COLORSDB}"
extra=()
if [ "$KIND" = SNV ]; then extra=(--dbsnp "$(abs "${PON_DBSNP:?PON_DBSNP}")" --g1000 "$(abs "${PON_1000G:?PON_1000G}")"); fi
if [ -n "${CACHE:-}" ]; then extra+=(--cache-dir "$(abs "$CACHE")"); fi
FASTA=$(abs "$FASTA") GNOMAD=$(abs "$PON_GNOMAD") COLORS=$(abs "$PON_COLORSDB")
cd "$REPO/machine_learning"
"${PANSOMA_PYTHON:-python}" -u -m pansoma_net_v2.site_features build --kind "$KIND" --tensors "$TENSORS" --fasta "$FASTA" \
  --gnomad "$GNOMAD" --colors "$COLORS" "${extra[@]}" --out "$OUT" --workers "${THREADS:-8}" --bcftools "${BCFTOOLS:-bcftools}"
