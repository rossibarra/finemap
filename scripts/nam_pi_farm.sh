#!/bin/bash -l
# Slurm array wrapper: windowed haploid pi for the NAM founder all-sites VCFs.
# Task i: chromosome (i % 10) + 1, site class [all, 0D, 4D][i / 10]; 0D/4D tasks
# also write per-site diffs/pairs for syn_tss_profile.py. Run from the deployment
# root (holding scripts/ and inputs/). Outputs are written to a temporary name and
# moved into $PI_DIR (default pi/) only on success, so a requeued task simply
# starts over. Set DELETION_CORRECTION=inputs/deletion_pi_correction_n26.tsv (and
# e.g. PI_DIR=pi_delcorr) to treat missing calls as derived deletions.
#   sbatch --array=0-29 -p low -A jrigrp -c 1 --mem=8G -t 12:00:00 --requeue \
#     -o logs/pi_%A_%a.out -e logs/pi_%A_%a.err scripts/nam_pi_farm.sh
set -euo pipefail
module load conda
conda activate /quobyte/jrigrp/jri/envs/finemap_singer
VCF_DIR=${VCF_DIR:-/quobyte/jrigrp/DATA/ACTIVE/arg-ne_data/maize/6mis_argprpe/sites}
classes=(all 0D 4D)
chrom=$(( SLURM_ARRAY_TASK_ID % 10 + 1 ))
cls=${classes[$(( SLURM_ARRAY_TASK_ID / 10 ))]}
PI_DIR=${PI_DIR:-pi}
mkdir -p "$PI_DIR"
tmp=$PI_DIR/.tmp_${cls}_chr${chrom}_${SLURM_JOB_ID}
extra=()
[ -z "${DELETION_CORRECTION:-}" ] || extra+=(--deletion-correction "$DELETION_CORRECTION")
if [ "$cls" != all ]; then
    extra+=(--restrict inputs/degenerate_sites_v5.npz --restrict-key "$cls" --sites-out "$tmp.npz")
fi
python -u scripts/haploid_pi.py --vcf "$VCF_DIR/combined.${chrom}.all_sites.vcf" \
    --populations inputs/populations.txt --windows inputs/nam_windows_100kb.bed \
    --vcf-chrom-prefix chr "${extra[@]}" --out "$tmp.tsv"
[ "$cls" = all ] || mv "$tmp.npz" "$PI_DIR/sites_${cls}_chr${chrom}.npz"
mv "$tmp.tsv" "$PI_DIR/pi_${cls}_chr${chrom}.tsv"
