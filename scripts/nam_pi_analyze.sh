#!/bin/bash -l
# Downstream of nam_pi_farm.sh: merge per-chromosome pi tables, correlate pi with
# the NAM (nam_te SINGER test) map and with finemap_hierarchical_v5 on identical
# 100 kb windows, and draw 4D/0D diversity profiles from the TSS / start codon.
# Run from the deployment root, e.g. as an afterok dependency of the pi array:
#   sbatch --dependency=afterok:PI_JOB -p low -A jrigrp -c 1 --mem=16G -t 2:00:00 \
#     -o logs/analyze_%j.out -e logs/analyze_%j.err scripts/nam_pi_analyze.sh
# Optional: PI_DIR (default pi), TAG appended to result names (e.g. _delcorr).
set -euo pipefail
module load conda
conda activate /quobyte/jrigrp/jri/envs/finemap_singer
PI_DIR=${PI_DIR:-pi}; TAG=${TAG:-}
mkdir -p results
for cls in all 0D 4D; do
    first=$PI_DIR/pi_${cls}_chr1.tsv
    { head -1 "$first"; for c in $(seq 1 10); do tail -n +2 $PI_DIR/pi_${cls}_chr${c}.tsv; done; } \
        > results/pi_${cls}_100kb${TAG}.tsv
done
GFF=inputs/Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.gff3.gz
for map in nam:inputs/nam_windows_100kb.bed finemap:inputs/finemap_hierarchical_v5.bed; do
    name=${map%%:*}; bed=${map#*:}
    python -u scripts/pi_vs_recombination.py --pi results/pi_all_100kb${TAG}.tsv --bed "$bed" \
        --gff inputs/v5.genes.gff3 --centromeres inputs/NAM_centromere_coords-cenH3.csv \
        --out-prefix results/pi_vs_rec_${name}${TAG}
    python -u scripts/pi_coding_vs_recombination.py --pi-0d results/pi_0D_100kb${TAG}.tsv \
        --pi-4d results/pi_4D_100kb${TAG}.tsv --bed "$bed" --gff inputs/v5.genes.gff3 \
        --centromeres inputs/NAM_centromere_coords-cenH3.csv --out-prefix results/pi_coding_vs_rec_${name}${TAG}
done
for anchor in tss cds; do
    python -u scripts/syn_tss_profile.py --sites $PI_DIR/sites_4D_chr*.npz --gff "$GFF" \
        --bed inputs/nam_windows_100kb.bed --anchor $anchor --out-prefix results/syn4D_${anchor}_profile${TAG}
    python -u scripts/syn_tss_profile.py --sites $PI_DIR/sites_0D_chr*.npz --gff "$GFF" \
        --bed inputs/nam_windows_100kb.bed --anchor $anchor --label "0D (nonsynonymous)" \
        --out-prefix results/nonsyn0D_${anchor}_profile${TAG}
done
