#!/bin/bash
# Array task (1-18) = (arm, haplotype): align the 10-kb pieces of one haplotype to one reference with vg giraffe
# (-b hifi, long-read minimizers), GAF output. Arms, indexes and vg versions are those of the production GAMs
# (the same as E11b align_arm.sh): linear = GRCh38-only graph (vg 1.66), d9 = HPRC v1.1 d9 (vg 1.65),
# d46 = HPRC v2.1 d46 (vg 1.77). Task id = NH * arm_index + haplotype_index (1-based haplotype row of haplotypes.tsv).
# chm13 = the CHM13-only graph of E11b (chm13v2.0_maskedY_rCRS; control reference, run with VGSET=vg177 only).
# With VGSET=vg177 (not for d46) the linear, d9 and chm13 arms use vg 1.77 and the indexes of build_vg177.sh instead
# (output aln/linear_vg177, aln/d9_vg177, aln/chm13_vg177), so that the references differ in the graph only.
#SBATCH -J asmcov_aln
#SBATCH -c 16
#SBATCH --mem=56G
#SBATCH -t 12:00:00
#SBATCH -o /scratch/jshen/data/assembly_reference_coverage_20261128/logs/align_%A_%a.out
set -euo pipefail
HERE=/scratch/jshen/Github/Pansoma/analysis/assembly_reference_coverage_20261128
DATA=/scratch/jshen/data/assembly_reference_coverage_20261128
ARMS=(linear d9 d46 chm13)
NH=${NH:-6}      # haplotypes per arm in the task numbering (rows 7-8 of haplotypes.tsv were added later: NH=8)
T=$((SLURM_ARRAY_TASK_ID - 1))
ARM=${ARMS[$((T / NH))]}
read -r NAME _ < <(grep -v '^#' "${HERE}/haplotypes.tsv" | sed -n "$((T % NH + 1))p")
case "${ARM}" in
    linear) VG=/scratch/wzhang/bin/vg_v1.66.0; P=/scratch/jshen/data/Linear_Reference_VG_Indexes/hg38_linear; GBZ=${P}.giraffe.gbz ;;
    d9)     VG=/scratch/wzhang/bin/vg_v1.65.0; P=/scratch/jshen/data/AF-Filtered_VG_Indexes/hprc-v1.1-mc-grch38.d9; GBZ=${P}.gbz ;;
    d46)    VG=/scratch/jshen/bin/vg_v1.77.0; P=/scratch/jshen/data/AF-Filtered_VG_Indexes_HPRC_V2/hprc-v2.1-mc-grch38.d46; GBZ=${P}.gbz ;;
    chm13)  VG=/scratch/wzhang/bin/vg_v1.66.0; P=/scratch/jshen/data/reviewer_experiments_20261013/E11b_simulated_alignment/chm13_linear/chm13_linear; GBZ=${P}.giraffe.gbz ;;
esac
if [[ ${VGSET:-} == vg177 ]]; then
    [[ ${ARM} != d46 ]] || { echo "d46 is already vg 1.77" >&2; exit 2; }
    VG=/scratch/jshen/bin/vg_v1.77.0; P=${DATA}/index_vg177/${ARM}; ARM=${ARM}_vg177
fi
OUT=${DATA}/aln/${ARM}
mkdir -p "${OUT}"
FQ=${DATA}/chunks/${NAME}.fq
echo "[INFO] $(hostname) $(date) job ${SLURM_JOB_ID} arm ${ARM} haplotype ${NAME}: $(${VG} version | head -1)"
if [[ ! -s ${OUT}/${NAME}.gaf.gz ]]; then
    CMD=("${VG}" giraffe -Z "${GBZ}" -d "${P}.dist" -m "${P}.longread.withzip.min" -z "${P}.longread.zipcodes" -f "${FQ}" -b hifi -o gaf -t "${SLURM_CPUS_PER_TASK}")
    echo "[INFO] $(date +%T) ${CMD[*]} | cut -f1-12,cs | gzip > ${OUT}/${NAME}.gaf.gz"
    # keep the 12 GAF columns and the cs tag only (the bq tag repeats the constant qualities)
    /usr/bin/time -v "${CMD[@]}" 2> "${OUT}/${NAME}.giraffe.log" \
        | awk -F'\t' 'BEGIN{OFS="\t"} /^@/{next} {cs="cs:Z:"; for(i=13;i<=NF;i++) if(substr($i,1,5)=="cs:Z:") cs=$i; print $1,$2,$3,$4,$5,$6,$7,$8,$9,$10,$11,$12,cs}' \
        | gzip -1 > "${OUT}/${NAME}.gaf.gz.tmp"
    mv "${OUT}/${NAME}.gaf.gz.tmp" "${OUT}/${NAME}.gaf.gz"
fi
grep -E "Maximum resident|Elapsed|Exit status" "${OUT}/${NAME}.giraffe.log" || true
echo "[INFO] $(date +%T) done"
