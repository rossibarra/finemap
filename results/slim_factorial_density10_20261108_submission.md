# Density10 SLiM factorial experiment

Submitted Farm array **40554975**, tasks 0–89, on November 8, 2026.
Remote root: `/quobyte/jrigrp/jri/finemap_factorial_density10_20261108`.
Partition low, account jrigrp, 1 CPU and 32 GB per task, 48-hour limit,
concurrency ceiling 90, Requeue=1. Preempted tasks restart from generation one
in unique attempt directories; no checkpoints. Completed results are published
under `success/factorial/` and inputs are preserved under `inputs/`.

Ten replicates for each combination of diffuse, hotspot50, hotspot95 maps
and weak, same, strong selection (nine conditions, 90 simulations).
Task blocks are weak_broad, weak_hotspot95, weak_hotspot50, same_broad,
same_hotspot95, same_hotspot50, strong_broad, strong_hotspot95, strong_hotspot50.
Seeds are 930000 + task index.

All conditions share 200 genes of 5 kb on 10 Mb, with per-Mb counts
40, 30, 18, 8, 4, 4, 8, 18, 30, 40. Broad recombination weights are
10 raised to [2, 1.5, 1, 0.5, 0, 0, 0.5, 1, 1.5, 2], normalized to
mean recombination 1e-6 per link. Total chromosome length is approximately
1,000 cM. Per-Mb genetic lengths match across all conditions. Hotspots are
500 bp immediately upstream of genes, receiving 50% or 95% of each bin's
recombination. Hotspot strength is equal within bins, varying approximately
10-fold across the chromosome. Gene density varies 10-fold and broad mean
recombination varies 100-fold.

N=5000, mu=1e-6, theta=0.02, 50000 generations, h=0.25.
Negative gamma selection has shape 0.2 and mean -0.01 times 1/3, 1, or 3.
Sampling, neutral overlay, and 10 kb window analysis follow the prior pipeline.
All nine short end-to-end smoke runs passed before submission. Validation
also checked identical gene coordinates and matching per-Mb genetic lengths.
Previous experiment outputs have been retained. No dependent plotting job
was submitted with this array; the approved plotting script is staged remotely.
