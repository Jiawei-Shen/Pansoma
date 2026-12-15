#!/usr/bin/env bash
# Train one Pansoma model with the recipe of its kind and platform (recipes.sh) on one or more labelled tensor sets;
# chr1 of every set is left out as the test chromosome and 5 % of the ~1 Mb node blocks of chr2-22 validate.
# The site features of every set must exist in SITE_FEATURES (site_features.sh). With several visible GPUs training
# runs under torchrun with --ddp.
#
# Usage: train.sh KIND PLATFORM SITE_FEATURES OUT TENSORS [TENSORS ...] [-- extra pansoma_net_v2.train options]
#   KIND SNV | INDEL; PLATFORM Illumina | PacBio | ONT; OUT the run directory (best.pth, last.pth, train.log);
#   TENSORS merged, labelled tensor sets (<sample>/tensors, holding SNV/ and INDEL/)
# Environment: PANSOMA_PYTHON (default python), GRCH38_ONLY=1 (recipes.sh), CACHE (index and chunk cache directory;
#   default OUT/index_cache).
#   workflow/train.sh SNV Illumina site_features runs/Illumina_SNV tumor1/tensors tumor2/tensors -- --seed 1
set -euo pipefail
[ $# -ge 5 ] || { sed -n 2,13p "${BASH_SOURCE[0]}"; exit 2; }
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
abs() { case $1 in /*) echo "$1" ;; *) echo "$PWD/$1" ;; esac; }
KIND=$1 PLATFORM=$2 SITE_FEATURES=$(abs "$3") OUT=$(abs "$4"); shift 4
SETS=(); while [ $# -gt 0 ] && [ "$1" != -- ]; do SETS+=("$(abs "$1")"); shift; done
[ $# -eq 0 ] || shift
[ ${#SETS[@]} -ge 1 ] || { echo "no tensor sets" >&2; exit 2; }
source "$REPO/workflow/recipes.sh"
PY=${PANSOMA_PYTHON:-python}
cd "$REPO/machine_learning"
NGPU=$($PY -c "import torch; print(torch.cuda.device_count())")
train=(-m pansoma_net_v2.train --tensors "${SETS[@]}" --kinds "$KIND" --output "$OUT"
       --cache-dir "$(abs "${CACHE:-$OUT/index_cache}")" "${RECIPE[@]}" "$@")
echo "$(date)  $KIND $PLATFORM  GPUs $NGPU  sets ${SETS[*]}"
if [ "$NGPU" -gt 1 ]; then
  $PY -m torch.distributed.run --standalone --nproc_per_node="$NGPU" "${train[@]}" --ddp
else
  $PY -u "${train[@]}"
fi
echo "done $(date): $OUT/best.pth"
