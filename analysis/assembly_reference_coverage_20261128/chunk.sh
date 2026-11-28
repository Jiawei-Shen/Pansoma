#!/bin/bash
# Array task i (1-8): cut haplotype i of haplotypes.tsv into 10-kb pieces. Usage: sbatch --array=1-8 chunk.sh
#SBATCH -J asmcov_chunk
#SBATCH -c 2
#SBATCH --mem=12G
#SBATCH -t 4:00:00
#SBATCH -o /scratch/jshen/data/assembly_reference_coverage_20261128/logs/chunk_%A_%a.out
set -euo pipefail
HERE=/scratch/jshen/Github/Pansoma/analysis/assembly_reference_coverage_20261128
DATA=/scratch/jshen/data/assembly_reference_coverage_20261128
read -r NAME FASTA PREFIX _ < <(grep -v '^#' "${HERE}/haplotypes.tsv" | sed -n "${SLURM_ARRAY_TASK_ID}p")
echo "[INFO] $(hostname) $(date) ${NAME} ${FASTA} ${PREFIX}"
[[ -s ${DATA}/chunks/${NAME}.fq ]] || /wanglab/jshen/anaconda3/bin/python "${HERE}/chunk.py" "${NAME}" "${FASTA}" "${PREFIX}" "${DATA}/chunks"
echo "[INFO] $(date) done"
