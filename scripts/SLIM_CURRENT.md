# Current SLiM experiments

Only two simulation designs remain in the working tree: density10 and its extension
with selection at 1% of intergenic bases. Older versions are recoverable from the
pre-cleanup commit `a532bbc` and `.slim-cleanup-20261110.bak/`.

## Shared design

A 10 Mb chromosome with 200 genes of 5 kb; per-Mb gene counts are
40, 30, 18, 8, 4, 4, 8, 18, 30, 40. The five symmetric broad recombination
weights are 100, sqrt(1000), 10, sqrt(10), 1. Gene density varies 10-fold;
broad recombination varies 100-fold. All treatments share gene positions and
per-Mb genetic lengths. Recombination treatments are diffuse, 50% in upstream
hotspots, and 95% in upstream hotspots. Hotspots span the 500 bp immediately
upstream of genes; hotspot fractions apply within each Mb.

N=5000 diploids, mu=1e-6, nominal theta0=0.02, 50000 generations, h=0.25.
Negative gamma selection has shape 0.2 and means -0.01/3, -0.01, and -0.03.
Coding opportunities are fractional synonymous:nonsynonymous 1:3.

## Density10

- Preparation: `slim_factorial_density10.py prepare --out NEW_DIRECTORY`.
- Checkpoint runner: `slim_density10_checkpoint.py run --out ATTEMPT --task ID`.
- Task manifest/worker: `setup_slim_density10.py`, `slim_requeue_worker.py`,
  and `slim_requeue_worker.sh`. The setup now selects the checkpoint runner.
- Checkpoint model/test: `slim_density10_checkpoint.slim`,
  `test_slim_density10_checkpoint.py`.
- Retained inputs: `results/slim_factorial_density10_design_20261108/`.
- Ten replicates per scenario were originally requested. Farm array 40554975's
  final three running tasks were cancelled at the user's request. Results and
  checkpoints on Farm remain untouched by local cleanup.

`slim_factorial.slim` remains necessary for the preparation script's original
smoke/run interface. Use the checkpoint runner and worker for production.

## Intergenic 1% extension

- Preparation: `prepare_slim_intergenic1.py --source DENSITY10_INPUTS --out NEW_DIRECTORY`.
- Driver/model: `slim_intergenic1_checkpoint.py`, `slim_intergenic1_checkpoint.slim`.
- Setup/worker: `setup_slim_intergenic1.py`, `slim_intergenic1_worker.py`,
  `slim_intergenic1_farm.sh`.
- Test: `test_slim_intergenic1_checkpoint.py`.
- Analysis: `analyze_slim_intergenic1.py`.
- Retained inputs: `results/slim_intergenic1_design_20261110/`.

Exactly 90,000 uniformly sampled intergenic bases are selected, with a shared
fixed layout across all scenarios. Their mutations occur at mu and use the
corresponding nonsynonymous DFE and dominance. Neutral intergenic diversity
excludes these bases; selected-intergenic diversity is reported separately.
Five replicates per scenario were prepared. Array 40578566 was cancelled shortly
after submission at the user's request. Do not resubmit without instruction.

Both checkpoint runners save every 1000 generations in immutable bundles,
resume in fresh attempt directories, and use deterministic segment seeds.
They retain all checkpoints and reject incompatible inputs. Slurm requeue must
remain enabled. Production wrappers currently reference the existing Farm
conda environment; they are not generic local launch scripts.

## Shared analysis and figures

`slim_analysis_common.py` contains the existing diversity analysis and table
writer, extracted without changing their scientific behavior.
`slim_fit_helpers.R` contains the approved nonlinear least-squares fit.

Latest diversity-versus-recombination plot:

```bash
Rscript --vanilla scripts/plot_slim_density10_six_reps.R \
  results/slim_density10_six_rep_20261110/input_complete NEW_OUTPUT_DIRECTORY
```

Rows are diffuse/50%/95%; columns are weak/original/strong. Pooled 10 kb windows
are semitransparent points. Curves fit pi(r)=theta_hat exp(-u_hat/r), with a free
asymptote, positive u, and dotted theta0=0.02. Shared y limits are 0–0.03;
off-scale observations remain in fitting and are counted in each panel.

Synonymous diversity versus distance from the gene's 5' end:

```bash
Rscript --vanilla scripts/plot_slim_gene_start_nine_gam_final.R \
  results/slim_gene_start_nine_six_20261110/input NEW_OUTPUT_DIRECTORY
```

This figure uses the same six replicates per scenario, 100 bp gene-body bins,
replicate means across 200 genes, REML cubic-regression-spline GAMs, and 500
whole-replicate bootstrap resamples for pointwise 95% bands. The gene-body
range is 0–5 kb; upstream hotspots are outside it. The local manifest for
`slim_gene_start_nine.py` is `gene_start_nine_six_manifest.tsv`. The earlier
weak/moderate/strong two-panel figures and their raw profiles are also retained.

The full-width chromosome cartoon and its generator remain available:
`plot_slim_density10_chromosomes_fullwidth.R` and
`output/pdf/slim_density10_three_rep_20261109/chromosome_maps_fullwidth.{png,pdf}`.

New outputs must use new directories. Initialize conda and activate the
repository's `finemap` environment before Python/project commands. Checkpoint
behavioral tests require SLiM, pyslim, msprime and tskit; gene-profile plotting
requires R with mgcv. No Farm files or jobs are changed by this cleanup.

## Mimulus recombination model

- Preparation: `slim_mimulus.py prepare --crossovers TABLE --out NEW_DIRECTORY`
  (reads the density10 design by default; `slim_mimulus.py smoke --crossovers TABLE`
  runs a tiny check in a temp dir).
- Runner: the density10 checkpoint runner, with a separate checkpoint root:
  `slim_density10_checkpoint.py run --out ATTEMPT --task ID --checkpoint-root checkpoints_mimulus_v1`.
- Retained inputs: `results/slim_mimulus_design_20261111/` (includes a copy of the
  Mimulus crossover table, the derived profile, and per-Mb validation).

Replaces the 50%/95% hotspot treatments with one empirical map. Per-bp crossover
enrichment over background is estimated from Mimulus crossover positions relative
to the nearest gene (723 crossovers): absolute-distance bins to 3 kb upstream of
the TSS and downstream of the TES, plus ten scaled gene-body deciles. Background
is the pooled 2-3 kb flanks; multipliers below 1 are floored at 1. Gene-body
densities use the harmonic mean length of crossover-containing genes (2.3 kb) to
correct their length bias. Multipliers: upstream 1, 1.4, 4.1, 6.0, 15.4
(-3 kb to TSS); body deciles 24.9, 23.3, 14.9, 12.1, 10.0, 5.6, 11.8, 10.0,
14.0, 12.1; downstream 9.6, 2.9, 2.9, 1, 1 (TES to +3 kb). Within each Mb the
background is solved so cM matches the density10 broad map. The resulting share
of each Mb's cM within 3 kb of genes therefore follows gene density: 86% in
40-gene bins, 26% in 4-gene bins.

Genes, per-Mb cM, N, mu, h and DFEs are identical to density10, so the
diffuse maps are the density10 broad maps. Conditions: {weak,same,strong} x
{diffuse,mimulus}, 10 replicates each (tasks 0-59), seeds 1130000 + task.
Gene conversion is not modelled. Farm setup: `setup_slim_mimulus.py`,
`slim_mimulus_farm.sh` (sets `FINEMAP_CHECKPOINT_ROOT`). Submitted as Farm array
40587738; see `results/slim_mimulus_20261111_submission.md`.
