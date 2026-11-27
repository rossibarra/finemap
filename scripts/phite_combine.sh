#!/bin/bash -l
#SBATCH -J phite-combine -A jrigrp -p high -c 1 --mem=24G -t 0-04:00:00 --requeue
#SBATCH -o logs/combine_%x_%A_%a.out
# usage: sbatch --array=50-99 phite_combine.sh singer   (one SINGER draw per task)
#        sbatch phite_combine.sh truth
set -euo pipefail
R=/quobyte/jrigrp/jri/projects/finemap/finemap_phite_strong_mimulus_20261119
export PATH=/quobyte/jrigrp/jri/envs/finemap_singer/bin:$PATH
cd $R
src=$1
mkdir -p args/$src
if [ "$src" = truth ]; then
  out=args/truth/combined.truth.tsz
  inputs=$(for i in $(seq -w 1 10); do echo rep$i=data/truth/rep$i.trees; done)
else
  d=$SLURM_ARRAY_TASK_ID
  out=args/singer/combined.$d.tsz
  inputs=$(for i in $(seq -w 1 10); do echo rep$i=posterior/bp/rep$i/trees/rep$i.$d.tsz; done)
fi
[ -e "$out" ] && { echo "$out exists"; exit 0; }
python -u scripts/phite_combine_args.py $out phite_inputs/chrom_offsets.txt $inputs
