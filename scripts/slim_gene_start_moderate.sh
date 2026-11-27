#!/bin/bash -l
set -euo pipefail
module load conda
conda activate /quobyte/jrigrp/jri/envs/finemap_slim
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
root=/quobyte/jrigrp/jri/projects/finemap/finemap_factorial_density10_20261108
# Each requeue gets a fresh output directory; completed result files are never overwritten.
attempt=$(mktemp -d "$root/gene_start_moderate_analysis/attempts/${SLURM_ARRAY_TASK_ID}_XXXXXX")
python -u "$root/scripts/slim_gene_start_moderate.py" --root "$root" --out "$attempt" --task "$SLURM_ARRAY_TASK_ID"
for folder in "$attempt"/*; do
    condition=${folder##*/}
    mkdir -p "$root/gene_start_moderate_analysis/completed/$condition"
    for file in "$folder"/*; do
        destination="$root/gene_start_moderate_analysis/completed/$condition/${file##*/}"
        if [ ! -e "$destination" ]; then ln -s "$file" "$destination"; fi
    done
done
