#!/bin/bash -l
set -euo pipefail
module load conda
conda activate /quobyte/jrigrp/jri/envs/finemap_slim
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export MPLCONFIGDIR="${TMPDIR:-/tmp}/finemap-intergenic1-${SLURM_JOB_ID:-test}"
python -u scripts/slim_intergenic1_worker.py "$@"
