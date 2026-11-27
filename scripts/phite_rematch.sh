#!/bin/bash
# Re-run matching -> Phi-SFS -> verify for every comparison of one ARG source with a
# different number of optimizer restarts, reusing its candidates and targets.
# Outputs go to matches|work|phi|verify/NAME_rRESTARTS.
# usage (login node, deployment root): scripts/phite_rematch.sh SOURCE RESTARTS
set -euo pipefail
R=/quobyte/jrigrp/jri/projects/finemap/finemap_phite_strong_mimulus_20261119
S=$1; K=$2
P=$R/PhiTE; I=$R/phite_inputs; O=$R/phite/$S; L=$R/logs/phite_$S
cd $P
sb() { sbatch --parsable -o "$L/%x-%j.out" -e "$L/%x-%j.err" "$@"; }
while read -r name focal seed; do
  A=$I/focal/$focal.pos; n=${name}_r$K
  for d in matches work phi verify; do [ -e $O/$d/$n ] && { echo "$O/$d/$n exists"; exit 1; }; done
  jm=$(sb --export=ALL,STORE=$O/age_interval_store,TARGET=$O/targets/$name,OUTPUT=$O/matches/$n,CANDIDATE_ROWS=$O/candidates/$name.npy,WORK_DIR=$O/work/$n,A_TYPE=SNP,A_POSITIONS=$A,VCF_ELIGIBILITY=$O/vcf_eligibility,SEED=$seed,RESTARTS=$K \
    slurm/run_bootstrap_matching.sbatch)
  jp=$(sb --dependency=afterok:$jm \
    --export=ALL,TARGET=$O/targets/$name,MATCHES=$O/matches/$n,VCF=$I/genome.vcf.gz,ANCESTRAL=$O/ancestral_states,OUTPUT=$O/phi/$n,A_TYPE=SNP \
    slurm/run_phi_sfs.sbatch)
  jv=$(sb --dependency=afterok:$jp \
    --export=ALL,CANDIDATES=$O/candidates/$name.npy,TARGET=$O/targets/$name,MATCHES=$O/matches/$n,PHI=$O/phi/$n,OUTPUT=$O/verify/$n \
    $R/scripts/phite_verify.sh)
  echo "$S $n match $jm phi $jp verify $jv"
done <<'LIST'
intergenic_vs_genome  intergenic_all       1101
syn_vs_genome         syn                  1102
nonsyn_vs_genome      nonsyn               1103
nonsyn_vs_syn         nonsyn               1104
selig_vs_intergenic   intergenic_selected  1105
LIST
