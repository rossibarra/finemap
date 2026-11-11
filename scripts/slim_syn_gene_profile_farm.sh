#!/bin/bash -l
# Slurm array wrapper for slim_syn_gene_profile.py; run from the deployment root.
# Each (re)queue writes to a fresh attempt folder; completed files are linked into
# syn_gene_profile/completed/CONDITION/ and never overwritten.
set -euo pipefail
module load conda
conda activate /quobyte/jrigrp/jri/finemap_slim_200_20261106/env
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
root=$PWD
mkdir -p "$root/syn_gene_profile/attempts"
attempt=$(mktemp -d "$root/syn_gene_profile/attempts/${SLURM_ARRAY_TASK_ID}_XXXXXX")
python -u scripts/slim_syn_gene_profile.py --design inputs --trees success/factorial \
    --out "$attempt" --task "$SLURM_ARRAY_TASK_ID"
for folder in "$attempt"/*; do
    mkdir -p "$root/syn_gene_profile/completed/${folder##*/}"
    for file in "$folder"/*; do
        destination="$root/syn_gene_profile/completed/${folder##*/}/${file##*/}"
        [ -e "$destination" ] || ln -s "$file" "$destination"
    done
done
