#!/bin/bash -l
# Run once from the new experiment root on Farm.
set -euo pipefail
set -o noclobber
bash -l scripts/slim_gene_recombination_farm.sh smoke
bash -l scripts/slim_gene_recombination_farm.sh prepare
simulation_job=$(sbatch --parsable --account=jrigrp --partition=low \
    --job-name=finemap-slim200 --array=0-19%10 --cpus-per-task=1 --mem=16G \
    --time=1-00:00:00 --no-requeue --chdir="$PWD" \
    --output='logs/simulation_%A_%a.log' \
    --wrap='bash -l scripts/slim_gene_recombination_farm.sh run --task "$SLURM_ARRAY_TASK_ID"')
printf 'simulation_array=%s\n' "$simulation_job" > submission.txt
plot_job=$(sbatch --parsable --account=jrigrp --partition=low \
    --job-name=finemap-slim200-plot --cpus-per-task=1 --mem=4G \
    --time=01:00:00 --dependency="afterok:$simulation_job" --kill-on-invalid-dep=yes \
    --chdir="$PWD" --output='logs/plot_%j.log' \
    --wrap='bash -l scripts/slim_gene_recombination_farm.sh collect')
printf 'plot_job=%s\n' "$plot_job" >> submission.txt
cat submission.txt
squeue -j "$simulation_job,$plot_job" -o '%.20i %.9P %.24j %.8T %.10M %R'
