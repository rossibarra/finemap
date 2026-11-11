# Gene-associated recombination experiment

Run from the repository root, after initializing conda and activating `finemap`.
Dependencies: SLiM 5, numpy, matplotlib, tskit, msprime, and pyslim. The latter
was installed separately in `/tmp/finemap-slim-deps` for this experiment, without
changing the conda environment. That temporary installation may need recreating
after system cleanup.

```bash
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate finemap
PYTHONPATH=/tmp/finemap-slim-deps MPLCONFIGDIR=/tmp/finemap-mpl \
  python scripts/run_slim_gene_recombination.py \
  --out results/slim_gene_recombination --jobs 2
```

The output directory must not exist. Existing results are never overwritten.
Default settings are 10 replicates per scenario, 5,000 diploid Wright–Fisher
individuals, 50,000 generations (10N), and a final sample of 100 diploids.
The census size supplies the nominal Ne; linked selection can change realized Ne.
Mutation rate is 10^-6, so nominal 4Nμ = 0.02. All coordinates in BED/result
files are zero-based, half-open; generated SLiM inputs use inclusive endpoints.

## Maps and genes

The chromosome is 10 Mb and has 100 genes of 5 kb each. Both scenarios have
the same total genetic length in **each** 1 Mb bin, approximately 1,000 cM
over the chromosome. The symmetric broad-rate weights are
`1000, 100, 10, 1, 0.1, 0.1, 1, 10, 100, 1000`, normalized to mean r = μ.
The coordinate-zero boundary has no recombination link; this is handled
explicitly when matching map totals and calculating window rates.

* **Broad:** 10 equally spaced genes per Mb; recombination is constant within
  each Mb. There are five distinct broad rates.
* **Hotspots:** gene counts are `46, 4, 0, 0, 0, 0, 0, 0, 4, 46` per Mb.
  Every gene has one 500 bp hotspot immediately upstream, all with the same
  absolute rate (approximately 1.9 × 10^-4). Together they contain 95% of
  chromosome-wide recombination. A nonnegative, bin-specific background rate
  accounts for the remainder and makes each bin's total match exactly.

Genes and hotspots do not overlap. Gene positions and maps are fixed across
replicates. The strong broad gradient plus identical hotspot strengths forces
genes toward the ends: the middle 6 Mb contains no genes in the hotspot model.
The contrast therefore changes gene density as well as recombination placement;
it does not isolate hotspot placement alone.

## Selection and diversity

Nonsynonymous effects are s = -Gamma(shape=0.2, scale=0.05), giving mean
s = -0.01; dominance h = 0.5. Effects are drawn independently for each new
mutation. These are **fractional coding opportunities**, not a codon model:
25% synonymous and 75% nonsynonymous. SLiM simulates selected mutations in
coding regions at 0.75μ, using tree-sequence recording. Neutral mutation rates
are 0.25μ in genes and μ outside genes, overlaid afterward using msprime's JC69
model on integer nucleotide coordinates. Dividing by the corresponding
fractional opportunities gives class-specific π. Synonymous and nonsynonymous
sites are not explicitly partitioned by codon position.

After the forward run, the sample is simplified while retaining ancestral
roots. Any remaining ancestry is recapitated with the scenario's recombination
map and ancestral N=5,000. Recapitation is neutral; the QC file records the
uncoalesced genomic fraction before recapitation, which should be checked for
material residual ancestry. The 10N forward duration is a burn-in choice, not
proof of equilibrium or convergence.

Each 10 kb window reports π as sample pairwise differences divided by that
class's opportunities, including invariant sites in the denominator. Windows
without opportunities for a class have NaN, not zero. Nonsynonymous differences
use the selected mutations retained by SLiM; neutral mutations are added on
separate copies of the same ancestry. Plots show all windows and black ticks
for opportunity-weighted replicate means at each distinct window rate.

Outputs include input maps and genes, parameters, per-replicate SLiM logs,
full final tree sequences, diversity tables, runtime/ancestry QC, a combined
table, and PNG/PDF plots. Seeds are deterministic and independent across runs.
Short runs using `--generations` are software checks, not equilibrium results.

Reference workflow: https://tskit.dev/pyslim/docs/latest/tutorial.html
