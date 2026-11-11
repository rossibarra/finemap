#!/bin/bash -l
# Invoke from the remote experiment root. All output lives under that directory.
set -euo pipefail
module load conda
conda activate "$PWD/env"
export MPLCONFIGDIR="${TMPDIR:-/tmp}/finemap-mpl-${SLURM_JOB_ID:-check}"
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
python -u scripts/slim_gene_recombination_farm.py "$@"
