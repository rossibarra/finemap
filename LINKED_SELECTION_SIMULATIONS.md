# Linked selection simulations

## Purpose

Purifying selection on genes lowers diversity at linked neutral sites (background selection). How far that effect reaches, and how strongly it depends on local recombination rate, depends on the fine-scale shape of the recombination map as well as on its broad-scale rate. In many plants crossovers are concentrated in and around genes rather than spread evenly. Recombination is then highest exactly where selected sites are densest. These simulations ask whether that concentration changes the relationship between diversity and recombination rate that we would infer from a broad-scale map.

Each simulation pairs two maps that have **identical genetic length in every 1 Mb bin** but differ in how crossovers are placed within it:

- **Diffuse:** a single constant rate across each Mb.
- **Mimulus:** crossovers enriched around genes, shaped to mimic the recombination landscape of *Mimulus*. The rest of each Mb is at a uniform lower background rate.

The two maps share the genes, the selection model and the per-Mb cM. Any difference in diversity between them therefore comes from the fine-scale placement of crossovers relative to genes.

The Mimulus comparison is motivated by Madrigal Roca & Kelly (2026), who found strong linked selection on silent variation within *Mimulus guttatus* genes: synonymous polymorphism tracks nonsynonymous polymorphism, and both fall as intragenic recombination declines. If crossovers cluster at the 5′ ends of genes, linked selection should vary *along* a gene, not just between genes. Synonymous diversity should then be highest near the TSS, where recombination is highest, and fall toward the 3′ end. The diffuse map predicts a flat profile. The [synonymous diversity analysis](#synonymous-diversity-along-genes) tests this.

> Madrigal Roca LJ, Kelly JK. 2026. The dynamics of silent variation in *Mimulus guttatus*: codon usage bias and linked selection. bioRxiv. [doi.org/10.64898/2026.05.18.725996](https://doi.org/10.64898/2026.05.18.725996)

## Simulated chromosome

![Mimulus recombination model](results/slim_mimulus_recombination_cartoon.png)

**A. Crossovers around a generic gene.** The local rate is multiplied by a fixed profile around every gene. The profile has three parts:

- **Upstream of the TSS:** a rising rate over 3 kb, in absolute-distance bins (2–3 kb, 1–2 kb, 500–1000 bp, 200–500 bp and 0–200 bp). It is close to background at 2–3 kb and about 15× background in the 200 bp before the TSS.
- **Gene body:** ten bins scaled to gene length. The rate peaks at about 25× background in the first tenth of the gene and stays at about 6–15× through the rest of the body.
- **Downstream of the TES:** about 10× in the first 200 bp, about 3× out to 1 kb, then background.

The profile is a step function that floors at background (1×), so no part of a gene's neighbourhood has a lower rate than the intergenic background.

**B. Along the chromosome.** The chromosome is 10 Mb long and carries 200 genes of 5 kb each. Genes per Mb run 40, 30, 18, 8, 4, 4, 8, 18, 30, 40, so the chromosome is gene-rich at both ends and gene-poor in the middle. The diffuse map gives each Mb a genetic length proportional to 10^[2, 1.5, 1, 0.5, 0, 0, 0.5, 1, 1.5, 2]. This means a 100-fold range in rate (343, 108, 34, 11 and 3.4 cM per Mb from the ends to the centre, 1000 cM in total), with the highest rates in the gene-rich ends.

The Mimulus map places the gene profile from panel A around every gene. Within each Mb it then solves for the background rate that gives that Mb exactly the same cM as the diffuse map. As a result, the share of each Mb's cM that falls within 3 kb of a gene follows gene density: about 86% in 40-gene bins, 79% at 30 genes, 66% at 18, 43% at 8 and 26% in 4-gene bins.

**C, D. Zooms.** In gene-dense regions, crossovers concentrate in regular peaks over genes, with intergenic background about 4× below the diffuse rate. In gene-sparse regions the background is close to the diffuse rate, and the two maps differ mainly at the few genes.

## Model and parameters

| Parameter | Value |
|---|---|
| Software | SLiM 5, Wright–Fisher model with tree-sequence recording |
| Population size N | 5,000 diploids, constant |
| Generations | 50,000 (10N) |
| Chromosome length | 10 Mb |
| Genes | 200 × 5 kb, with the per-Mb counts above (same layout in every condition) |
| Mutation rate μ | 1 × 10⁻⁶ per bp per generation (θ = 4Nμ = 0.02) |
| Selected sites | New mutations in genes at rate 0.75μ (the nonsynonymous share). Intergenic sequence has no selected sites |
| Distribution of fitness effects | Gamma, shape 0.2, all deleterious |
| Dominance h | 0.25 |
| Selection strengths (mean s) | weak −0.0033, same −0.01, strong −0.03. Mean 2Ns = 33, 100, 300 |
| Mean recombination rate | 1 × 10⁻⁶ per bp (= μ), 1000 cM per chromosome |
| Recombination maps | diffuse or Mimulus, with identical cM in every Mb |

**Conditions.** Three selection strengths × two maps = six conditions, with 10 replicates each (60 runs). Every run has its own seed (1,130,000 + task number). Tasks are numbered in blocks of ten in the order `weak_diffuse`, `weak_mimulus`, `same_diffuse`, `same_mimulus`, `strong_diffuse`, `strong_mimulus`.

**Post-processing**, done once per replicate after the forward simulation:

1. Sample 100 diploids from the final generation.
2. Recapitate with msprime, using ancestral Ne = N and the same recombination map.
3. Overlay neutral mutations with msprime (JC69 model): synonymous sites in genes at 0.25μ and intergenic sites at μ.
4. Compute π separately for synonymous, intergenic and nonsynonymous (the SLiM mutations) sites in 1,000 windows of 10 kb. Each class is normalized by its own number of opportunities. The window's mean recombination rate is reported with it.

## Synonymous diversity along genes

For each replicate, [slim_syn_gene_profile.py](scripts/slim_syn_gene_profile.py) computes synonymous π in 100 bp bins from each gene's TSS to its TES (50 bins per gene). It reuses the replicate's own sample, recapitation and synonymous mutations, and its totals match the runner's 10 kb windows exactly. Genes are grouped by the gene density of their Mb:

- **Gene-dense:** 30–40 genes per Mb. These Mb have high cM, and under the Mimulus map most of their crossovers fall near genes.
- **Gene-sparse:** 4–18 genes per Mb.

Bins are first averaged over the genes in each group within a replicate. [plot_slim_syn_gene_profile.R](scripts/plot_slim_syn_gene_profile.R) then fits a GAM of π<sub>syn</sub> on distance from the TSS for each condition, with 95% bands from resampling replicates.

*Figure pending:* the runs submitted on 2026-11-11 are still in progress, and `results/linked_selection_syn_gene_profile.png` will be added here when they finish.

## Run details

**Checkpointing.** Each run saves an immutable, checksummed tree-sequence checkpoint every 1,000 generations, so a run preempted on the Slurm `low` partition resumes from its last checkpoint. Each segment between checkpoints uses a deterministic seed derived from the run seed and the generation. Results are reproducible, but they do not follow the same random-number trajectory as an uninterrupted run.

## Files

| File | Role |
|---|---|
| [scripts/slim_mimulus.py](scripts/slim_mimulus.py) | Builds the six-condition design (genes, both maps, parameters, `tasks.json`) and runs a small smoke test. It starts from the density10 design. |
| [scripts/slim_density10_checkpoint.py](scripts/slim_density10_checkpoint.py), [.slim](scripts/slim_density10_checkpoint.slim) | Checkpointed SLiM runner and model, shared with the density10 experiments. `FINEMAP_CHECKPOINT_ROOT` selects the checkpoint folder. |
| [scripts/slim_analysis_common.py](scripts/slim_analysis_common.py) | Recapitation, neutral overlay and windowed π. |
| [scripts/setup_slim_mimulus.py](scripts/setup_slim_mimulus.py) | Writes the requeue worker's recovery plan in the cluster deployment folder. |
| [scripts/slim_mimulus_farm.sh](scripts/slim_mimulus_farm.sh) | Slurm array wrapper for the Farm cluster. |
| [scripts/plot_slim_mimulus_cartoon.R](scripts/plot_slim_mimulus_cartoon.R) | Draws the figure above from a design folder. |
| [scripts/slim_syn_gene_profile.py](scripts/slim_syn_gene_profile.py), [_farm.sh](scripts/slim_syn_gene_profile_farm.sh) | Synonymous π in 100 bp bins along each gene, and its Slurm array wrapper. |
| [scripts/plot_slim_syn_gene_profile.R](scripts/plot_slim_syn_gene_profile.R) | Plots synonymous π against distance from the TSS. |

To build the design (the crossover table that shapes the gene profile is not distributed with this repository):

```bash
python scripts/slim_mimulus.py prepare --crossovers CROSSOVER_TABLE.tsv \
    --out results/slim_mimulus_design_YYYYMMDD
python scripts/slim_mimulus.py smoke --crossovers CROSSOVER_TABLE.tsv   # tiny N, 200 generations
Rscript --vanilla scripts/plot_slim_mimulus_cartoon.R results/slim_mimulus_design_YYYYMMDD \
    results/slim_mimulus_recombination_cartoon
```

To run on Farm, from a deployment folder that contains `scripts/` and the design:

```bash
python scripts/setup_slim_mimulus.py
sbatch --array=0-59 -p low -A jrigrp -c 1 --mem=32G -t 2-00:00:00 --requeue \
    -J finemap-mimulus -o logs/%A_%a.out -e logs/%A_%a.err scripts/slim_mimulus_farm.sh
```

Each completed replicate writes a `.trees`, a windowed `.tsv` of π and recombination rate, and a `.qc.json`.

The gene profiles run as a second array. Each task starts after the matching simulation task succeeds:

```bash
sbatch --array=0-59 --dependency=aftercorr:SIMULATION_JOB_ID -p low -A jrigrp -c 1 --mem=16G \
    -t 0-06:00:00 --requeue -J syn-gene-profile -o logs/syn_%A_%a.out -e logs/syn_%A_%a.err \
    scripts/slim_syn_gene_profile_farm.sh
Rscript --vanilla scripts/plot_slim_syn_gene_profile.R syn_gene_profile/completed \
    results/linked_selection_syn_gene_profile
```

## Status

Ten replicates of all six conditions were submitted on 2026-11-11 (Farm array 40587738). A run takes roughly 12–25 hours. The synonymous gene-profile array (40587978) waits on it, task by task.
