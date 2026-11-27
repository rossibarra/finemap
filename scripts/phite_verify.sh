#!/bin/bash
#SBATCH -J nTE-verify -A jrigrp -p high -c 1 --mem=32G -t 0-04:00:00
# PhiTE acceptance checks for one comparison (submitted by phite_chain.sh from the PhiTE checkout).
set -euo pipefail
PROJECT="${PROJECT:-$SLURM_SUBMIT_DIR}"
cd "$PROJECT"
. "$PROJECT/slurm/slurm_conda_bootstrap.sh"
python -m normalize_tes.verify_run --candidate-rows "$CANDIDATES" --target "$TARGET" \
  --matches "$MATCHES" --phi "$PHI" -A SNP --output "$OUTPUT"
