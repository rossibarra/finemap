#!/bin/bash -l
# Plot step after pi_tss_distance_farm.sh. Optional: OUT_DIR (default tss_distance),
# TAG appended to the result prefix.
set -euo pipefail
module load conda
conda activate /quobyte/jrigrp/jri/envs/finemap_singer
OUT_DIR=${OUT_DIR:-tss_distance}; TAG=${TAG:-}
python -u scripts/plot_pi_tss_distance.py --npz "$OUT_DIR"/chr*.npz --out-prefix results/pi_tss_distance${TAG}
