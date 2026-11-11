# Proposed local simulation cleanup

Scope: this repository only. No Farm files or jobs will be changed.
No deletion or modification has been performed yet. Listed scripts are untracked;
simulation results are untracked/ignored. Existing files require the user's choice
under the supplied AGENTS.md rules. Backups will be kept in one dedicated local
backup directory with `.bak` suffixes; symlinks, if encountered, will be preserved
as links and their targets will not be modified. No symlinks were found in the
simulation results inspected.

## Keep

- Density10 inputs: `results/slim_factorial_density10_design_20261108/`.
- Intergenic 1% inputs: `results/slim_intergenic1_design_20261110/`.
- Latest diversity-versus-recombination figure, complete input data, and fits:
  `results/slim_density10_six_rep_20261110/input_complete/` and `plots/`.
- All synonymous-diversity-versus-gene-start outputs, raw data, fits, and plotting
  scripts: `results/slim_gene_start_{strong,moderate,weak}_20261109/` and
  `results/slim_gene_start_nine_six_20261110/`.
- Full-width chromosome cartoon:
  `output/pdf/slim_density10_three_rep_20261109/chromosome_maps_fullwidth.{png,pdf}`.
- Density10 and intergenic1 model preparation, checkpoint runners, workers,
  checkpoint tests, and current gene-start analysis/plotting scripts.
- `results/slim_factorial_density10_20261108_submission.md` and
  `results/slim_density10_checkpoint_deployment_20261109.md` as historical records.
- All unrelated finemap scripts, inputs, and results.

## Remove obsolete scripts and documentation

- `scripts/run_slim_gene_recombination.py`
- `scripts/run_slim_gene_recombination_200.py` (after shared-function extraction)
- `scripts/slim_gene_recombination.slim`
- `scripts/slim_gene_recombination_farm.py`
- `scripts/slim_gene_recombination_farm.sh`
- `scripts/submit_slim_gene_recombination_farm.sh`
- `scripts/slim_factorial.py`
- `scripts/slim_factorial_100fold.py`
- `scripts/slim_factorial_farm.sh`
- `scripts/plot_slim_broad_completed.py`
- `scripts/plot_slim_factorial.R`
- `scripts/plot_slim_factorial_two_reps.R`
- `scripts/plot_slim_factorial_two_reps_zoom.R`
- `scripts/plot_slim_density10_three_reps.R`
- `scripts/plot_slim_density10_chromosomes.R` (retain fullwidth version)
- `scripts/plot_slim_hellmann_gam.R`
- `scripts/plot_slim_hellmann_gam_neutral.R`
- `scripts/plot_slim_preliminary_four.R`
- `scripts/plot_slim_final.R` (after shared LS-function extraction)
- `scripts/plot_slim_gene_start_nine_gam.R` (failed draft; retain `_final.R`)
- `scripts/SLIM_GENE_RECOMBINATION.md`
- `scripts/SLIM_FINAL_PLOT_STYLE.md` (replace with current overview below)

## Remove obsolete results and redundant intermediate downloads

- `results/slim_broad_completed_20261107/`
- `results/slim_preliminary_four_20261107/`
- `results/slim_factorial_two_rep_20261108/`
- `results/slim_factorial_100fold_design_20261108/`
- `results/slim_density10_three_rep_20261109/`
- `results/slim_gene_recombination/`
- `results/slim_gene_recombination_200/`
- `results/slim_gene_recombination.pid`
- `results/slim_gene_recombination.run.log`
- `results/slim_gene_recombination_200.pid`
- `results/slim_gene_recombination_200.run.log`
- `results/slim_gene_recombination_farm_submission.txt`
- `results/slim_factorial_20261107_submission.md`
- `results/slim_recovery_20261108_submission.md`
- `results/slim_density10_six_rep_20261110/input/` (partial failed download)
- `results/slim_density10_six_rep_20261110/selected_data.tar`
- `results/slim_density10_six_rep_20261110/selected_complete_data.tar`
- `results/slim_density10_six_rep_20261110/.DS_Store`
- The redundant `profiles.tar` in each of the four retained gene-start results
  directories (all extracted inputs remain).
- `output/pdf/slim_density10_three_rep_20261109/chromosome_maps.png`
- `output/pdf/slim_density10_three_rep_20261109/chromosome_maps.pdf`
- `output/pdf/slim_density10_three_rep_20261109/diversity_and_chromosome_maps.pdf`
- `output/pdf/slim_density10_three_rep_20261109/diversity_and_chromosome_maps_fullwidth.pdf`
  (these combined PDFs contain the superseded three-replicate figure).
- `Rplots.pdf` (stray plotting output).

## Refactor retained scripts before removing their dependencies

Create `scripts/slim_analysis_common.py` with the existing `analyze()` and
`write_rows()` implementations, unchanged scientifically. Update imports in:

- `scripts/slim_factorial_density10.py`
- `scripts/slim_density10_checkpoint.py`
- `scripts/analyze_slim_intergenic1.py`
- `scripts/prepare_slim_intergenic1.py`

Create `scripts/slim_fit_helpers.R` with the existing `fit_class()` LS function.
Update `scripts/plot_slim_density10_six_reps.R` to load this helper instead of
parsing the obsolete plotting program.

Point `scripts/setup_slim_density10.py` at the checkpoint-enabled driver, matching
the deployed Farm restart behavior. Retain `scripts/slim_factorial.slim`, which
is still used by the density10 preparation driver's original smoke/run interface.

Create the missing local `scripts/gene_start_nine_six_manifest.tsv` from the
retained six-replicate manifest so the gene-start analysis is reproducible locally.
Create `scripts/SLIM_CURRENT.md` documenting the two retained models, their
entrypoints, current figure styles, outputs, and cancelled Farm arrays. The
intergenic array 40578566 and final three density10 tasks were cancelled at the
user's request; no submission command will be run during cleanup.

## Checks

- Verify targets have not changed since inventory; apply the chosen commit and
  backup policy only to the listed targets.
- Validate retained Python imports and R parsing without overwriting results.
- Recreate density10/intergenic1 inputs under a temporary directory and compare
  biological inputs with retained designs.
- Render the retained six-replicate LS and nine-scenario GAM scripts into temporary
  directories and check their dependencies and output.
- Confirm all retained result data and plots are still present, no retained code
  references deleted scripts, and no unrelated files were changed.
