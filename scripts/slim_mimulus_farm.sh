#!/bin/bash -l
set -euo pipefail
module load conda
conda activate /quobyte/jrigrp/jri/finemap_slim_200_20261106/env
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export MPLCONFIGDIR="${TMPDIR:-/tmp}/finemap-mimulus-${SLURM_JOB_ID:-check}"
export FINEMAP_CHECKPOINT_ROOT="$PWD/checkpoints_mimulus_v1"
python -u scripts/slim_requeue_worker.py "$@"
