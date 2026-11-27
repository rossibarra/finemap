#!/bin/bash -l
#SBATCH -J phite-singer-draw -A jrigrp -p low -c 8 --mem=24G -t 0-08:00:00 --requeue
#SBATCH --array=0-499 -o logs/singer_draw_%A_%a.out
# Task i: replicate rep(i // 50 + 1), post-burnin draw 50 + i % 50.
set -euo pipefail
R=/quobyte/jrigrp/jri/projects/finemap/finemap_phite_strong_mimulus_20261119
REPS=(rep01 rep02 rep03 rep04 rep05 rep06 rep07 rep08 rep09 rep10)
i=$SLURM_ARRAY_TASK_ID
rep=${REPS[$((i / 50))]}; draw=$((50 + i % 50))
export PATH=/quobyte/jrigrp/jri/envs/finemap_singer/bin:$PATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MPLCONFIGDIR=${TMPDIR:-/tmp}/mpl-$SLURM_JOB_ID
cd $R
echo "task $i: $rep draw $draw on $(hostname)"
python -u scripts/phite_singer_draw.py pipeline posterior $draw ${SLURM_CPUS_PER_TASK:-8} $rep
