#!/bin/bash
# Submit the PhiTE chain for one ARG source with the PhiTE repository's own launchers.
# usage (login node, deployment root): scripts/phite_chain.sh SOURCE [AFTER_JOBID]
#   SOURCE       truth | singer   (ARGs in args/SOURCE/*.tsz)
#   AFTER_JOBID  job (or array) that must succeed before the interval store starts
# Steps 1-3 (store, ancestral table, VCF eligibility) are shared by all comparisons;
# each comparison then gets candidate rows, target + 500 disjoint matched sets,
# Phi-SFS and the verifier. Focal sets come from phite_inputs/focal/.
# RESTARTS (env, default 10): optimizer restarts per matched set. The default of 3
# left only 331-470 of 500 sets passing convergence QC on the truth ARGs (Phi-SFS
# needs >= 450); see phite_rematch.sh.
set -euo pipefail
RESTARTS=${RESTARTS:-10}
R=/quobyte/jrigrp/jri/projects/finemap/finemap_phite_strong_mimulus_20261119
S=$1; AFTER=${2:-}
P=$R/PhiTE; I=$R/phite_inputs; O=$R/phite/$S; L=$R/logs/phite_$S
[ -e "$O" ] && { echo "$O exists"; exit 1; }
mkdir -p $O/candidates $O/targets $O/matches $O/work $O/phi $O/verify $L
cd $P   # launchers default PROJECT to the submission directory
sb() { sbatch --parsable -o "$L/%x-%j.out" -e "$L/%x-%j.err" "$@"; }

j1=$(sb ${AFTER:+--dependency=afterok:$AFTER} \
  --export=ALL,TREES="$R/args/$S/*.tsz",CHROM_OFFSETS=$I/chrom_offsets.txt,OUTPUT=$O/age_interval_store \
  slurm/run_interval_store.sbatch)
j2=$(sb --dependency=afterok:$j1 \
  --export=ALL,STORE=$O/age_interval_store,TREES="$R/args/$S/*.tsz",OUTPUT=$O/ancestral_states \
  slurm/run_ancestral_table.sbatch)
j3=$(sb --dependency=afterok:$j2 \
  --export=ALL,VCF=$I/genome.vcf.gz,STORE=$O/age_interval_store,ANCESTRAL=$O/ancestral_states,OUTPUT=$O/vcf_eligibility \
  slurm/run_vcf_eligibility.sbatch)
echo "$S store $j1 ancestral $j2 eligibility $j3"

# name  focal-set  control-universe  seed
while read -r name focal universe seed; do
  A=$I/focal/$focal.pos
  jc=$(sb --dependency=afterok:$j3 \
    --export=ALL,STORE=$O/age_interval_store,SNP_POSITIONS=$I/pos/$universe.pos,ALL_TE_POSITIONS=$A,A_POSITIONS=$A,VCF_ELIGIBILITY=$O/vcf_eligibility,OUTPUT=$O/candidates/$name.npy \
    slurm/run_candidate_rows.sbatch)
  jm=$(sb --dependency=afterok:$jc \
    --export=ALL,STORE=$O/age_interval_store,TARGET=$O/targets/$name,OUTPUT=$O/matches/$name,CANDIDATE_ROWS=$O/candidates/$name.npy,WORK_DIR=$O/work/$name,A_TYPE=SNP,A_POSITIONS=$A,VCF_ELIGIBILITY=$O/vcf_eligibility,SEED=$seed,RESTARTS=$RESTARTS \
    slurm/run_bootstrap_matching.sbatch)
  jp=$(sb --dependency=afterok:$jm \
    --export=ALL,TARGET=$O/targets/$name,MATCHES=$O/matches/$name,VCF=$I/genome.vcf.gz,ANCESTRAL=$O/ancestral_states,OUTPUT=$O/phi/$name,A_TYPE=SNP \
    slurm/run_phi_sfs.sbatch)
  jv=$(sb --dependency=afterok:$jp \
    --export=ALL,CANDIDATES=$O/candidates/$name.npy,TARGET=$O/targets/$name,MATCHES=$O/matches/$name,PHI=$O/phi/$name,OUTPUT=$O/verify/$name \
    $R/scripts/phite_verify.sh)
  echo "$S $name candidates $jc match $jm phi $jp verify $jv"
done <<'LIST'
intergenic_vs_genome  intergenic_all       all_snp         1101
syn_vs_genome         syn                  all_snp         1102
nonsyn_vs_genome      nonsyn               all_snp         1103
nonsyn_vs_syn         nonsyn               syn             1104
selig_vs_intergenic   intergenic_selected  intergenic_all  1105
LIST
