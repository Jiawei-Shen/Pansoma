#!/bin/bash
# Rebuild the distance and long-read minimizer indexes of one graph with vg 1.77, so that all three references are
# aligned by the same vg (the production GRCh38-only / v1.1 d9 indexes are minimizer format v10 = vg <= 1.66; the
# v2.1 d46 ones were already rebuilt with vg 1.77: k 31, w 50, not weighted). The GBZ is not changed.
# chm13 = the CHM13-only graph of E11b (vg 1.66 autoindex of chm13v2.0_maskedY_rCRS.fa), the control reference.
# Usage: sbatch build_vg177.sh linear|d9|chm13      -> DATA/index_vg177/ARM.{dist,longread.withzip.min,longread.zipcodes}
#SBATCH -J asmcov_idx
#SBATCH -c 16
#SBATCH --mem=120G
#SBATCH -t 12:00:00
#SBATCH -o /scratch/jshen/data/assembly_reference_coverage_20261128/logs/build_vg177_%j.out
set -euo pipefail
ARM=$1
VG=/scratch/jshen/bin/vg_v1.77.0
OUT=/scratch/jshen/data/assembly_reference_coverage_20261128/index_vg177
mkdir -p "${OUT}"
case "${ARM}" in
    linear) GBZ=/scratch/jshen/data/Linear_Reference_VG_Indexes/hg38_linear.giraffe.gbz ;;
    d9)     GBZ=/scratch/jshen/data/AF-Filtered_VG_Indexes/hprc-v1.1-mc-grch38.d9.gbz ;;
    chm13)  GBZ=/scratch/jshen/data/reviewer_experiments_20261013/E11b_simulated_alignment/chm13_linear/chm13_linear.giraffe.gbz ;;
    *) echo "unknown arm ${ARM}" >&2; exit 2 ;;
esac
echo "[INFO] $(hostname) $(date) ${ARM} ${GBZ} $(${VG} version | head -1)"
if [[ ! -s ${OUT}/${ARM}.dist ]]; then
    /usr/bin/time -v "${VG}" index -t "${SLURM_CPUS_PER_TASK}" -j "${OUT}/${ARM}.dist.tmp" "${GBZ}" 2> "${OUT}/${ARM}.dist.log"
    mv "${OUT}/${ARM}.dist.tmp" "${OUT}/${ARM}.dist"
fi
grep -E "Elapsed|Maximum resident" "${OUT}/${ARM}.dist.log" || true
if [[ ! -s ${OUT}/${ARM}.longread.withzip.min ]]; then
    /usr/bin/time -v "${VG}" minimizer -t "${SLURM_CPUS_PER_TASK}" -p -k 31 -w 50 -d "${OUT}/${ARM}.dist" \
        -z "${OUT}/${ARM}.longread.zipcodes" -o "${OUT}/${ARM}.longread.withzip.min.tmp" "${GBZ}" 2> "${OUT}/${ARM}.min.log"
    mv "${OUT}/${ARM}.longread.withzip.min.tmp" "${OUT}/${ARM}.longread.withzip.min"
fi
grep -E "Elapsed|Maximum resident" "${OUT}/${ARM}.min.log" || true
chmod a-w "${OUT}/${ARM}.dist" "${OUT}/${ARM}.longread.withzip.min" "${OUT}/${ARM}.longread.zipcodes"
echo "[INFO] $(date) done"
