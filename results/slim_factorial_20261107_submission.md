# Factorial SLiM experiment submitted November 7, 2026

- Host: `farm`, user `jri`; account `jrigrp`; partition `low`.
- Directory: `/quobyte/jrigrp/jri/finemap_factorial_20261107`.
- Simulation array: **40543166**, tasks 0–89, concurrency ceiling 90.
- Approved-style plotting job: **40543167**, dependent on all simulations succeeding.
- Each simulation requests 1 CPU, 32 GB RAM, and 48 hours. No checkpoints or automatic requeue.
- Existing simulations are untouched.

## Design

Nine conditions, ten independent replicates each. All use N=5,000 diploids,
50,000 generations, mu=10^-6, nominal theta=0.02, h=0.25, and sample 100 diploids.
The 10 Mb chromosome contains 200 genes of 5 kb. Gene counts per Mb are
92, 8, 0, 0, 0, 0, 0, 0, 8, 92 in **all** conditions. Coordinates exactly match
the previous hotspot model, as verified by byte comparison on Farm.

Selection is s = -Gamma(shape=0.2, scale):

| Treatment | Mean s | Gamma scale |
|---|---:|---:|
| weak | -0.0033333333 | 0.0166666667 |
| same | -0.01 | 0.05 |
| strong | -0.03 | 0.15 |

Each selection treatment uses broad recombination, 95% of crossovers in the
500 bp immediately upstream of genes, and 50% in those same hotspot windows.
Within either hotspot treatment every gene's hotspot has the same strength.
Fractions are chromosome-wide, not necessarily the fraction in each Mb.
Residual background recombination is adjusted per bin so the **total genetic
length of every 1 Mb bin matches exactly across all nine treatments**.
Total chromosome length is approximately 1,000 cM. The five symmetric broad
rate weights remain 1000:100:10:1:0.1.

Site classes, neutral mutation overlay, tree-sequence sampling and recapitation,
and 10 kb diversity calculations use the previous analysis implementation.
Coding opportunities are fractional 1:3 synonymous:nonsynonymous, not a codon model.
All nine treatments passed small-population end-to-end checks before submission.

## Files and jobs

Task order: weak_broad, weak_hotspot95, weak_hotspot50, same_broad,
same_hotspot95, same_hotspot50, strong_broad, strong_hotspot95, strong_hotspot50;
ten consecutive tasks per condition, replicates 1–10. Seeds are 730000 + task ID.
Remote `results/tasks.json` and per-condition `parameters.json` record inputs.
`results/map_validation.tsv` records every treatment's per-Mb map total.
Plots will be written under `approved_plots/`, using the saved style with
selection/map-specific titles, equation legend, and theta0 reference.

```bash
ssh farm 'squeue -j 40543166,40543167'
ssh farm 'sacct -X -j 40543166,40543167 --format=JobID,State,Elapsed,ExitCode'
```
