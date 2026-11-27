#!/bin/bash -l
#SBATCH -J phite-singer-ctl -A jrigrp -p high -c 1 --mem=8G -t 3-00:00:00
#SBATCH -o logs/singer_controller_%j.out
# SINGER chunks for all 10 replicates via the snakemake slurm profile, then submit
# the posterior-merge array (draws 50-99) and the SINGER ARG concatenation.
# Submit from the deployment root.
set -euo pipefail
R=/quobyte/jrigrp/jri/projects/finemap/finemap_phite_strong_mimulus_20261119
export PATH=/quobyte/jrigrp/jri/envs/finemap_singer/bin:$PATH
cd $R/pipeline
# Targets must come first: --configfile and --rerun-triggers take several values.
smk() { snakemake "$@" --profile ../profile --configfile config/singer_phite.yaml --rerun-triggers mtime; }
echo "[$(date)] chunking"
smk $(for i in $(seq -w 1 10); do echo results/rep$i/chunks.done; done)
echo "[$(date)] SINGER on $(ls results/rep*/chunks/*.yaml | wc -l) chunks"
smk $(ls results/rep*/chunks/*.yaml | sed 's/\.yaml$/.singer.done/')
n=$(ls results/rep*/chunks/*.yaml | wc -l); d=$(ls results/rep*/chunks/*.singer.done | wc -l)
echo "[$(date)] $d of $n chunks done"
[ "$d" -eq "$n" ]
cd $R
arr=$(sbatch --parsable scripts/phite_singer_draw.sh)
echo "posterior array $arr"
cmb=$(sbatch --parsable --dependency=afterok:$arr --array=50-99 scripts/phite_combine.sh singer)
echo "combine array $cmb"
echo "$cmb" > logs/singer_combine_jobid.txt
