# Approved final simulation figure style

Saved at the user's request, November 7, 2026. Use `plot_slim_final.R` for the
final figures when all 10 replicates of each scenario have completed.

- Three panels: synonymous, intergenic, nonsynonymous pi per class opportunity.
- Pool the 10 replicates; show individual 10 kb windows, not replicate means.
- Blue-gray points, alpha 0.10, without jitter; logarithmic recombination axis in cM/Mb.
- Red nonlinear least-squares curve: pi_hat(r) = theta0_hat exp(-u_hat/r).
- Free fitted asymptote, distinct from the dotted reference theta0 = 4Nmu = 0.02.
- No GAM, straight-line regression, or confidence ribbon. Panel-specific R-squared.
- Diffuse title: **Diffuse recombination**.
- Diffuse subtitle: **no gene density/recombination correlation**.
- Hotspot defaults: **Gene-associated recombination** and
  **positive gene density/recombination correlation**.
- Mathematical equation in the legend, not the model author's name.
- Shared x/y limits across scenarios when generated together; curves remain
  restricted to each diversity class's observed recombination range.
- PNG (2800 x 1050, 220 dpi), PDF, fitted coefficients, and saved model objects.

Run on the completed result directories (base R only):

```bash
Rscript --vanilla scripts/plot_slim_final.R INPUT_ROOT NEW_OUTPUT_DIRECTORY both
```

`INPUT_ROOT` must contain `broad/` and `hotspots/`, each with the ten
`replicate_01.tsv` through `replicate_10.tsv` files. Missing replicates cause an
error. Existing output directories are never overwritten. For a single scenario,
pass `broad` or `hotspots` instead of `both`; a flat input directory is also accepted.

Farm experiment: `/quobyte/jrigrp/jri/finemap_slim_200_20261106/results`.
The original Farm plotting job still produces its initial diagnostic plots;
use this saved script for the approved final figures.
