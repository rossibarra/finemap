#!/bin/bash -l
# Slurm array (0-9) for pi_tss_distance.py over the NAM all-sites VCFs, then
# plot with plot_pi_tss_distance.py. Run from the deployment root. Optional:
# OUT_DIR (default tss_distance), DELETION_CORRECTION (see nam_pi_farm.sh).
#   sbatch --array=0-9 -p low -A jrigrp -c 1 --mem=8G -t 4:00:00 --requeue \
#     -o logs/tssd_%A_%a.out -e logs/tssd_%A_%a.err scripts/pi_tss_distance_farm.sh
set -euo pipefail
module load conda
conda activate /quobyte/jrigrp/jri/envs/finemap_singer
VCF_DIR=${VCF_DIR:-/quobyte/jrigrp/DATA/ACTIVE/arg-ne_data/maize/6mis_argprpe/sites}
chrom=$(( SLURM_ARRAY_TASK_ID + 1 ))
OUT_DIR=${OUT_DIR:-tss_distance}
mkdir -p "$OUT_DIR"
tmp=$OUT_DIR/.tmp_chr${chrom}_${SLURM_JOB_ID}.npz
extra=()
[ -z "${DELETION_CORRECTION:-}" ] || extra+=(--deletion-correction "$DELETION_CORRECTION")
python -u scripts/pi_tss_distance.py --vcf "$VCF_DIR/combined.${chrom}.all_sites.vcf" \
    --vcf-chrom-prefix chr --populations inputs/populations.txt \
    --gff inputs/Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.gff3.gz \
    --map nam=inputs/nam_windows_100kb.bed --map finemap=inputs/finemap_hierarchical_v5.bed \
    "${extra[@]}" --out "$tmp"
mv "$tmp" "$OUT_DIR/chr${chrom}.npz"
