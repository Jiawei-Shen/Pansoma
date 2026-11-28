#!/bin/bash
# Array task (1-18) = (arm, haplotype), numbered as in align.sh: eval.py on one GAF. VGSET=vg177 as in align.sh.
#SBATCH -J asmcov_eval
#SBATCH -c 1
#SBATCH --mem=12G
#SBATCH -t 6:00:00
#SBATCH -o /scratch/jshen/data/assembly_reference_coverage_20261128/logs/eval_%A_%a.out
set -euo pipefail
HERE=/scratch/jshen/Github/Pansoma/analysis/assembly_reference_coverage_20261128
ARMS=(linear d9 d46 chm13)
NH=${NH:-6}      # haplotypes per arm in the task numbering (rows 7-8 of haplotypes.tsv were added later: NH=8)
T=$((SLURM_ARRAY_TASK_ID - 1))
read -r NAME _ < <(grep -v '^#' "${HERE}/haplotypes.tsv" | sed -n "$((T % NH + 1))p")
ARM=${ARMS[$((T / NH))]}
[[ ${VGSET:-} != vg177 ]] || ARM=${ARM}_vg177
/wanglab/jshen/anaconda3/bin/python "${HERE}/eval.py" "${ARM}" "${NAME}"
