# Sourced by train.sh: RECIPE = the pansoma_net_v2.train options of the recipe of KIND for PLATFORM
# (machine_learning/pansoma_net_v2/README.md, "Recipes").
#   KIND            SNV | INDEL
#   PLATFORM        Illumina | PacBio (HiFi, Fiber-seq included) | ONT
#   SITE_FEATURES   directory of the site features of every training set (pansoma_net_v2.site_features build)
#   GRCH38_ONLY=1   a model for a GRCh38-only graph: the feature files give only the PoN tags (post-PoN epoch
#                   selection and call rule); the population features are not a model input
# SNV, every platform: the 50 M model, the non tensors with AF <= 0.1 sampled 25 % per epoch at loss weight 1, the
#   best epoch by the post-PoN validation F1, PASS at the post-PoN validation recall 0.95 of the callable positives.
#   Only the tensor build's SNV AF floor differs: 0.05 for Illumina and PacBio, 0.08 for ONT.
# INDEL: the 8.7 M model on every candidate, repeat INDELs without truth and tensors outside the confident region
#   but inside the somatic BED trained as non, the best epoch by the post-PoN validation F1, PASS at the post-PoN
#   validation recall 0.8 of the callable positives; ONT: PASS at the post-PoN validation best-F1 threshold.
: "${KIND:?KIND must be SNV or INDEL}" "${PLATFORM:?PLATFORM must be Illumina, PacBio or ONT}" "${SITE_FEATURES:?SITE_FEATURES: the site-feature directory}"
case $PLATFORM in Illumina|PacBio|ONT) ;; *) echo "PLATFORM must be Illumina, PacBio or ONT, not $PLATFORM" >&2; exit 2;; esac
case $KIND in
  SNV)
    RECIPE=(--depths 3 3 27 3 --dims 96 192 384 768 --epochs 20 --batch-size 1024 --lr 1e-4 --class-weights pow:0.75
            --ignore-reasons residual_partial_somatic_truth allele_partial_somatic_truth
            --non-fraction 0.25 --keep-non-af 0.100001 --no-importance-weights
            --site-features "$SITE_FEATURES" --best-by postpon --call-recall 0.95);;
  INDEL)
    RECIPE=(--depths 2 2 6 2 --dims 64 128 256 512 --epochs 12 --batch-size 1024 --lr 1e-4 --weight-decay 0.05
            --warmup-epochs 1 --class-weights sqrt --non-fraction 1.0
            --ignore-reasons residual_partial_somatic_truth allele_partial_somatic_truth
            --non-reasons repeat_indel_without_truth --non-reasons-in-bed outside_confident_region
            --site-features "$SITE_FEATURES" --best-by postpon)
    if [ "$PLATFORM" = ONT ]; then RECIPE+=(--call-rule postpon); fi;;
  *) echo "KIND must be SNV or INDEL, not $KIND" >&2; exit 2;;
esac
if [ "${GRCH38_ONLY:-0}" = 1 ]; then RECIPE+=(--site-features-pon-only); fi
