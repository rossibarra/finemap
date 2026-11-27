# Diversity Around Genes in the NAM Founders and a Background Selection Fit

Nucleotide diversity (π) at all callable sites in the 26 maize NAM founder genomes, measured as a function of *genetic* distance to the nearest transcription start site (TSS), corrected for missing data under a deletion model, and fitted with the classic single-locus background selection (BGS) model. A second, genome-wide BGS model is fitted to π in 100 kb windows as a function of local recombination rate. Genetic distances and rates come from the hierarchical FineMap (`data/finemap_hierarchical_v5.bed`). A coarser NAM-derived map is used only for comparison.

**Main result.**

- **At genes.** π is reduced by about 43% at genes (B = 0.57) and recovers over roughly 0.1 cM. The single-locus BGS model fits well and gives an expected neutral diversity far from genes of π₀ = 0.0212 (95% CI 0.0192–0.0240).
- **Genome-wide.** The classic model π = π₀e<sup>−u/r</sup>, fitted to π against window recombination rate, gives π₀ = 0.0189 (0.0183–0.0195) and an average reduction of about 26% (mean B = 0.74).
- **Scope.** These estimates describe the 42% of the genome that is callable across founders. The excluded sequence is probably less conserved and more diverse, and it is concentrated in high-recombination regions (see [Caveats](#caveats)). So π₀ is likely an underestimate of genome-wide neutral diversity.

![Single-locus BGS fit to pi vs genetic distance to the nearest TSS](results/nam_pi_20261120/bgs_fit_finemap_delcorr.png)

**All π values in this report are deletion-corrected.** Every missing call is treated as a neutral derived deletion, and each site's pairwise differences are rescaled by the expected deletion-induced reduction c(m, n) derived from Ramos-Onsins et al. (2026). This applies to the TSS-distance curve, the single-locus BGS fit and the genome-wide BGS fit. How c(m, n) is calculated is set out in [Missing Data as Derived Deletions](#missing-data-as-derived-deletions).

## Table of Contents

- [Data](#data)
- [Estimator of π](#estimator-of-π)
- [Missing Data as Derived Deletions](#missing-data-as-derived-deletions)
- [Distance to the Nearest TSS](#distance-to-the-nearest-tss)
- [Single-Locus Background Selection Model](#single-locus-background-selection-model)
- [Fitting and Uncertainty](#fitting-and-uncertainty)
- [Genome-Wide BGS vs Recombination Rate](#genome-wide-bgs-vs-recombination-rate)
- [Results](#results)
- [Mutation Rate and Derived Quantities](#mutation-rate-and-derived-quantities)
- [Comparison with the Coarser NAM Map](#comparison-with-the-coarser-nam-map)
- [Caveats](#caveats)
- [Scripts](#scripts)
- [Reproducing the Analysis](#reproducing-the-analysis)
- [References](#references)

## Data

**Genotypes.** Per-chromosome all-sites VCFs on Farm (`/quobyte/jrigrp/DATA/ACTIVE/arg-ne_data/maize/6mis_argprpe/sites/combined.{1..10}.all_sites.vcf`).

- **Samples.** One haploid allele per sample for the 25 non-B73 NAM founder assemblies (B97, CML103, CML228, CML247, CML277, CML322, CML333, CML52, CML69, HP301, Il14H, Ki11, Ki3, Ky21, M162W, M37W, Mo18W, Ms71, NC350, NC358, Oh43, Oh7B, P39, Tx303, Tzi8; Hufford et al. 2021), aligned to B73 v5.
- **B73.** A `REF` column carries the B73 base. It is never missing and always `0`. We treat it as the 26th founder, so n = 26 haplotypes.
- **Invariant sites** are retained, which is what makes callable-site denominators known.

**These VCFs are unpublished and not distributed with this repository.**

Upstream filtering (from the `site_summary.tsv` files), summed over chromosomes 1–10:

| Quantity | Sites |
|----------|-------|
| Reference length | 2,131,846,805 |
| Retained sites (≤ 6 of 25 non-reference samples missing) | 904,011,088 (42.4%) |
| … of which variable | 51,554,740 |
| Masked for missingness (> 6 missing) | 1,196,193,157 |
| Masked, no alignment | 27,834,674 |
| Masked, non-ACGT reference | 3,807,886 |

All 904,011,088 retained sites have at least 2 called haplotypes and therefore contribute to π.

**Genetic map.** The hierarchical FineMap, `data/finemap_hierarchical_v5.bed` from this repository (see [README.md](README.md)).

- **What it is.** Crossover intervals from four published populations are treated as interval-censored under a shared chromosome-wide rate function. The log-rate is piecewise constant in 100 kb bins with a Gaussian random-walk penalty that partially pools neighbouring bins.
- **Scaling.** Each chromosome is fitted by MAP and scaled to its Ogut genetic length.
- **Windows.** The map tiles each chromosome in the same 21,325 uniform 100 kb windows used for windowed π, with cM defined at every window edge.
- **Interpolation.** cM at any position is linearly interpolated between window edges.

This is not the default interval-density map, `finemap_v5.bed`. That map resolves kb-scale structure dominated by a few narrow intervals and has no rate in regions without crossover coverage.

**Comparison map.** `nam_te/singer/test_results/hapmap/all.chr.hapmap` on Farm, in HapMap format, with 6,428 markers (about one per 330 kb) and 1,467 cM in total. Cumulative cM was interpolated onto the same 100 kb windows by [scripts/hapmap_to_windows.py](scripts/hapmap_to_windows.py). The 116 windows outside the outermost markers are undefined. It is used only in [Comparison with the Coarser NAM Map](#comparison-with-the-coarser-nam-map).

**Annotation.** MaizeGDB `Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.gff3.gz`. Each protein-coding gene contributes one transcript: the one flagged `canonical_transcript=1`, falling back to the longest CDS, chosen exactly as in [scripts/degenerate_sites.py](scripts/degenerate_sites.py). That gives 39,035 TSSs on chromosomes 1–10. The TSS is the 5′ end of the transcript: its start on the `+` strand, its end on the `−` strand.

## Estimator of π

π is computed with the same estimator pixy uses (Korunes & Samuk 2021), adapted to haploid calls. At site s with n<sub>s</sub> called haplotypes and c<sub>s,a</sub> copies of allele a:

$$
d_s = \frac{n_s^2 - \sum_a c_{s,a}^2}{2}, \qquad p_s = \binom{n_s}{2} = \frac{n_s(n_s-1)}{2}
$$

Here d<sub>s</sub> is the number of differing pairs and p<sub>s</sub> the number of pairwise comparisons. Over any set of sites S (a window, or a distance bin),

$$
\hat\pi_S = \frac{\sum_{s\in S} d_s}{\sum_{s\in S} p_s}.
$$

Invariant sites add to the denominator only. Sites with n<sub>s</sub> < 2 add to neither.

## Missing Data as Derived Deletions

Under missingness that is unrelated to genotype, the ratio of sums is unbiased per site. In an alignment-based VCF, however, a missing call is usually presence/absence variation relative to B73.

Ramos-Onsins et al. (2026, §3.4) treat the case of a neutral, single-origin deletion carried by i of n sampled haplotypes. Inside it, SNPs exist only on the n − i non-deleted haplotypes, and their spectrum is not the standard neutral one (their eq. 10). π computed over the surviving haplotypes is therefore biased below θ, "even if the estimators already account for the reduced number of sequences", and the bias grows with deletion frequency.

**Assumption used here.** Every missing call is a neutral derived deletion carried by the missing haplotypes, with B73 carrying the ancestral state. At a site with m<sub>s</sub> = 26 − n<sub>s</sub> missing haplotypes, define

$$
c(m, n) = \frac{\mathbb{E}[\hat\pi \mid m \text{ of } n \text{ carry the deletion}]}{\theta}, \qquad c(0, n) = 1,
$$

so that E[d<sub>s</sub>] = θ · p<sub>s</sub> · c(m<sub>s</sub>, n). The corrected estimator

$$
\hat\pi^{\text{del}}_S = \frac{\sum_{s\in S} d_s / c(m_s, n)}{\sum_{s\in S} p_s}
$$

then has expectation θ under the model. This is the renormalisation of Ramos-Onsins et al. (2026, eq. 16) applied separately to each missingness class.

**Computing c(m, n).** The closed-form spectra in the preprint (eq. 6) were not transcribed. Instead, c was computed from standard-coalescent genealogies (no recombination, constant size), which is exactly the setting of the analytical result ([scripts/deletion_pi_correction.py](scripts/deletion_pi_correction.py)):

- The deletion arises once, on a branch b that subtends exactly m sampled leaves. Conditioning on the sample count m, b is chosen with probability proportional to its length L<sub>b</sub>.
- π among the remaining n − m leaves is their mean pairwise branch length Π<sub>b</sub>. With s<sub>e</sub> the number of retained leaves below edge e of length ℓ<sub>e</sub>,

$$
\Pi_b = \frac{\sum_e \ell_e\, s_e\,(n - m - s_e)}{\binom{n-m}{2}}.
$$

- Averaging over genealogies,

$$
c(m,n) = \frac{\mathbb{E}\!\left[\sum_{b:\,|b|=m} L_b\, \Pi_b\right]}{\mathbb{E}\!\left[\sum_{b:\,|b|=m} L_b\right]\;\mathbb{E}[\Pi_{\text{all}}]}.
$$

Using 2 × 10⁵ simulated trees (msprime), the n = 20 values reproduce the deletion curve of the preprint's Fig. 4, and two independent seeds agree to about 0.003. For n = 26 ([data/deletion_pi_correction_n26.tsv](data/deletion_pi_correction_n26.tsv)):

| m (missing) | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|---|
| c(m, 26) | 1 | 0.978 | 0.956 | 0.935 | 0.908 | 0.883 | 0.863 |

The upstream filter allows at most 6 missing haplotypes, so the correction raises a site's d<sub>s</sub> by at most about 16%.

## Distance to the Nearest TSS

[scripts/pi_tss_distance.py](scripts/pi_tss_distance.py) streams each chromosome's VCF once and assigns every retained site to its nearest TSS in genetic distance, |cM(site) − cM(TSS)|. Distance in cM rather than bp is used because sites far from genes in physical distance are concentrated in gene-poor, low-recombination regions, which confounds a bp-based profile.

Distances are signed by the strand of that TSS's gene (negative = upstream). Fine bins of 10⁻⁴ cM accumulate Σd<sub>s</sub>/c, Σp<sub>s</sub> and site counts separately for each 10 Mb block of each chromosome. For plotting and fitting, bins are folded (upstream and downstream pooled) and merged to 0.002 cM over 0–0.1 cM.

Under FineMap, 904,007,042 sites have a defined genetic distance. Of these, 897,037,288 (99.2%) lie within 0.1 cM of a TSS, so the fitted range covers almost the whole callable genome.

## Single-Locus Background Selection Model

Consider a neutral site at recombination fraction r from a single locus at which deleterious mutations arise at total rate U per generation and act with heterozygous effect t = sh. The expected reduction in neutral diversity at equilibrium is (Charlesworth et al. 1993; Hudson & Kaplan 1995; Nordborg et al. 1996)

$$
B(r) = \frac{\pi(r)}{\pi_0} = \exp\!\left(-\,\frac{U\,t}{2\,\left[t + r(1 - t)\right]^2}\right).
$$

We model each site as affected by its nearest gene only, with r equal to the genetic distance d in Morgans (d<sub>cM</sub>/100, adequate for d ≪ 1 M):

$$
\pi(d) = \pi_0\, \exp\!\left(-\,\frac{U\,t}{2\,\left[t + d(1 - t)\right]^2}\right).
$$

- π₀ is the expected neutral diversity, the asymptote as d → ∞.
- U is the deleterious mutation rate per gene per generation.
- t is the heterozygous selection coefficient.
- At the TSS (d = 0), B(0) = exp(−U / 2t).
- The curve recovers over a genetic distance of order t.

This is the form applied to π around genes in maize by Beissinger et al. (2016).

## Fitting and Uncertainty

[scripts/fit_bgs_tss_distance.py](scripts/fit_bgs_tss_distance.py):

1. **Binned curve.** π̂<sup>del</sup> in 50 bins of 0.002 cM over 0–0.1 cM, with x the bin midpoint.
2. **Bin weights.** σ<sub>j</sub> is the standard deviation of bin j's π̂ across 1,000 block-bootstrap replicates. In each replicate, 10 Mb chromosome blocks are drawn with replacement (multinomial weights over all blocks with data), and Σd and Σp are recomputed with all sites of a block kept together. This respects the strong autocorrelation along chromosomes.
3. **Fit.** Weighted nonlinear least squares (`scipy.optimize.curve_fit`, weights 1/σ<sub>j</sub>²). Parameters are π₀, log₁₀U and log₁₀t, bounded to π₀ ∈ [0, 1], U ∈ [10⁻⁹, 1] and t ∈ [10⁻⁷, 1].
4. **Uncertainty.** The model is refit to each of the 1,000 block-bootstrap replicates (same σ). 95% intervals are bootstrap percentiles for each parameter, for derived quantities, and pointwise for the fitted curve. All 1,000 refits converged.

## Genome-Wide BGS vs Recombination Rate

**Model.** Suppose deleterious mutations arise at density u per bp (per generation) uniformly along a long chromosome, and a neutral site sits in a region with recombination rate r Morgans per bp. Summing the single-locus reduction over selected sites at physical distance x on both sides, with genetic distance r|x|, gives

$$
-\ln B = \int_{-\infty}^{\infty} \frac{u\,t}{2\,(t + r|x|)^2}\,dx = \frac{u\,t}{r}\int_0^{\infty}\frac{dy}{(t+y)^2} = \frac{u}{r},
$$

so

$$
\pi = \pi_0\, e^{-u/r}
$$

(Hudson & Kaplan 1995; Nordborg et al. 1996). The selection coefficient cancels for a long chromosome, and only the ratio of deleterious mutation density to recombination rate matters.

**Data.** π̂<sup>del</sup> was computed in the 21,325 uniform 100 kb windows with [scripts/haploid_pi.py](scripts/haploid_pi.py), using the same estimator and deletion correction as above. Windows with fewer than 5,000 callable sites were dropped by [scripts/pi_vs_recombination.py](scripts/pi_vs_recombination.py), leaving 18,909. Each window's r is its FineMap rate in cM/Mb × 10⁻⁸ Morgans per bp.

**Fitting** ([scripts/fit_bgs_windows.py](scripts/fit_bgs_windows.py)):

1. Least squares on window π, weighting each window by its number of pairwise comparisons Σp (`scipy.optimize.least_squares`). Parameters are π₀ and log₁₀u.
2. 95% intervals from refitting to 500 bootstrap resamples of 5 Mb blocks within chromosomes (431 blocks).
3. For display, windows are grouped into 20 recombination-rate quantile bins. In each bin, observed π is Σd/Σp with a block-bootstrap 95% interval, and the model prediction is the comparison-weighted mean of the window predictions.

The script also fits a version with u proportional to local gene density (canonical TSSs per bp over 1.1 Mb). It fitted worse and is not shown. Its parameters are written to the same `_params.tsv`.

## Results

### Corrected π vs Genetic Distance to the Nearest TSS

![pi vs genetic distance to nearest TSS (deletion-corrected, FineMap)](results/nam_pi_20261120/pi_tss_distance_cM_finemap_delcorr.png)

Black line: deletion-corrected π at all sites. Grey: 95% block-bootstrap interval.

- **Shape.** Observed π̂<sup>del</sup> rises from 0.0117 in the first bin (0–0.002 cM) to about 0.017 by 0.02 cM and 0.018 by 0.03 cM. It reaches 0.019–0.021 at 0.05–0.08 cM, with widening intervals.
- **Site counts** fall from 298 million in the first bin to 0.34 million in the last.

| cM from TSS | Sites | π̂<sup>del</sup> | 95% CI |
|---|---|---|---|
| 0.000–0.002 | 298,433,000 | 0.01172 | 0.01071–0.01272 |
| 0.002–0.004 | 154,144,000 | 0.01362 | 0.01273–0.01465 |
| 0.004–0.006 | 99,558,900 | 0.01437 | 0.01343–0.01547 |
| 0.006–0.008 | 68,165,200 | 0.01490 | 0.01379–0.01605 |
| 0.008–0.010 | 49,847,000 | 0.01542 | 0.01408–0.01681 |
| 0.010–0.012 | 37,647,000 | 0.01544 | 0.01423–0.01679 |
| 0.018–0.020 | 15,158,000 | 0.01686 | 0.01562–0.01813 |
| 0.028–0.030 | 6,845,540 | 0.01812 | 0.01670–0.01948 |
| 0.038–0.040 | 3,661,210 | 0.01793 | 0.01618–0.01969 |
| 0.048–0.050 | 2,096,020 | 0.01918 | 0.01773–0.02067 |
| 0.058–0.060 | 1,263,110 | 0.02070 | 0.01867–0.02313 |
| 0.068–0.070 | 809,030 | 0.02123 | 0.01865–0.02448 |
| 0.078–0.080 | 598,539 | 0.02142 | 0.01924–0.02364 |
| 0.088–0.090 | 444,774 | 0.01886 | 0.01650–0.02163 |
| 0.098–0.100 | 338,264 | 0.01998 | 0.01772–0.02229 |

Selected bins are shown above. All 50 bins are in [pi_tss_distance_cM_finemap_delcorr.tsv](results/nam_pi_20261120/pi_tss_distance_cM_finemap_delcorr.tsv).

### Single-Locus Background Selection Fit

The figure at the top of this report shows the fit. Black is observed π with its 95% interval in grey, blue is the fitted curve with its 95% bootstrap band, and the dashed red line is π₀ with its 95% interval shaded.

**BGS fit** ([parameters](results/nam_pi_20261120/bgs_fit_finemap_delcorr_params.tsv), [bins with fitted values](results/nam_pi_20261120/bgs_fit_finemap_delcorr_bins.tsv)):

| Parameter | Estimate | 95% CI |
|---|---|---|
| π₀, expected neutral π | 0.0212 | 0.0192–0.0240 |
| U, deleterious mutation rate per gene per generation | 3.8 × 10⁻⁴ | 1.7 × 10⁻⁴ – 7.8 × 10⁻⁴ |
| t = sh | 3.3 × 10⁻⁴ | 1.6 × 10⁻⁴ – 6.3 × 10⁻⁴ |
| B(0) = π/π₀ at the TSS | 0.57 | 0.49–0.63 |
| π at the TSS (fitted) | 0.0120 | 0.0108–0.0131 |

**Interpretation.**

- **Depth and width.** Diversity at the TSS is about 57% of the far-from-gene value. The fitted curve recovers half of the deficit by about 0.018 cM and 95% of it by about 0.14 cM.
- **Robustness to the fit range.** 95% recovery lies beyond the fitted range, so the fit was repeated over 0–0.2 cM. That gave π₀ = 0.0211 (0.0192–0.0237) and B(0) = 0.57, essentially unchanged.
- **What is identified.** The data pin down the depth U/2t and the length scale t far better than U or t alone. Their individual intervals span about fourfold, while π₀ and B(0) are tight.
- **U is an upper bound per gene.** The fit attributes the whole trough around each TSS to the nearest gene, although neighbouring, often clustered, genes and nearby regulatory sequence also contribute. See [Mutation Rate and Derived Quantities](#mutation-rate-and-derived-quantities) for what U implies in bp.

**Effect of the deletion correction.** Corrected π is about 3% higher than uncorrected π at the TSS and 5–7% higher beyond about 0.02 cM, because sites far from genes have more missing calls. The correction slightly deepens the trough at genes but does not change the shape of the curve.

**How much of the genome is near a gene.** Under FineMap:

- **Within 0.03 cM of a TSS:** 92.9% of callable sites and 87.9% of reference bp. Only 7.1% of callable sites (12.1% of bp, 259 Mb) are farther away. Measured to any part of a gene (the transcript span) rather than the TSS, 89.0% of bp is within 0.03 cM.
- **Within 0.1 cM:** 99.2% of callable sites. That is inside the distance over which the fitted trough recovers.

### Genome-Wide BGS Fit to π vs Recombination Rate

![Classic BGS fit to windowed pi vs recombination rate (FineMap)](results/nam_pi_20261120/bgs_windows_finemap_delcorr.png)

Black: deletion-corrected π in 20 recombination-rate quantile bins of 100 kb windows, with a 95% block-bootstrap interval in grey. Blue: the classic model π₀e<sup>−u/r</sup>. Dashed red: π₀, with its 95% interval shaded.

| Parameter | Estimate | 95% CI |
|---|---|---|
| π₀, expected neutral π | 0.0189 | 0.0183–0.0195 |
| u, deleterious mutation rate per bp per generation | 3.2 × 10⁻¹⁰ | 2.6 × 10⁻¹⁰ – 3.8 × 10⁻¹⁰ |
| Mean B (comparison-weighted mean of π<sub>pred</sub>/π₀) | 0.74 | |
| Window R² (comparison-weighted) | 0.072 | |

Window R² is low because π in single 100 kb windows is very noisy. The binned curve is the relevant comparison ([parameters](results/nam_pi_20261120/bgs_windows_finemap_delcorr_params.tsv), [binned values](results/nam_pi_20261120/bgs_windows_finemap_delcorr_bins.tsv)).

**Interpretation.**

- **Overall fit.** The classic model tracks the binned curve closely across the rate range. π rises from about 0.0055 at 0.02 cM/Mb to near π₀ above about 1 cM/Mb.
- **Where it misses.**
  - Observed π continues to rise slightly in the highest-rate bins, reaching 0.0203 at 4.6 cM/Mb, above π₀.
  - In the lowest-rate bin the model predicts 0.0040 against an observed 0.0055. As r → 0, e<sup>−u/r</sup> drives π toward zero, which real low-recombination regions do not do.
- **Average effect.** BGS reduces diversity in callable sequence by about 26% on average.
- **Comparison with the single-locus fit.**
  - **π₀:** the two estimates (0.0189 and 0.0212) have only barely overlapping intervals. The single-locus asymptote describes sites far from their nearest gene in cM, while the genome-wide π₀ is the r → ∞ limit of the window curve.
  - **Per-gene effect:** dividing u by the genome-wide density of canonical TSSs (1.8 × 10⁻⁵ per bp) gives about 1.7 × 10⁻⁵ per gene, an order of magnitude below the single-locus U. Again, the single-locus U absorbs the effects of neighbouring genes.

## Mutation Rate and Derived Quantities

Neither fit uses the mutation rate μ. π₀, U, t and u are estimated directly, so μ affects only derived quantities. Two values are shown: 3 × 10⁻⁸, a commonly used maize value, and 7.3 × 10⁻⁸, observed in unpublished mutation-accumulation experiments.

| Derived quantity | μ = 3 × 10⁻⁸ | μ = 7.3 × 10⁻⁸ |
|---|---|---|
| N<sub>e</sub> = π₀/4μ (single-locus π₀ = 0.0212) | 1.8 × 10⁵ | 7.3 × 10⁴ |
| N<sub>e</sub> = π₀/4μ (genome-wide π₀ = 0.0189) | 1.6 × 10⁵ | 6.5 × 10⁴ |
| N<sub>e</sub>·t (single-locus) | 59 | 24 |
| Constrained bp per gene implied by the single-locus U (U/μ) | 12.7 kb | 5.2 kb |
| Constrained fraction of the genome implied by u (u/μ) | 1.07% (23 Mb) | 0.44% (9 Mb) |

- **Selection regime.** N<sub>e</sub>·t is well above 1 under either μ, so the BGS approximation (N<sub>e</sub>s ≫ 1) is appropriate.
- **Single-locus U.** It implies more constrained sequence per gene than coding sequence alone (typically 1–2 kb), especially at the lower μ. That is consistent with U also absorbing regulatory sequence and neighbouring genes.
- **Genome-wide u.** It implies 9–23 Mb of constrained sequence, comparable to the coding fraction of the genome. Because the callable genome under-samples high-recombination regions, u may be underestimated (see [Caveats](#caveats)).

## Comparison with the Coarser NAM Map

The same analyses were run with the NAM-derived HapMap map. Its rates are linearly interpolated between markers about 330 kb apart.

| | FineMap (main) | NAM map |
|---|---|---|
| *Single-locus fit* | | |
| π₀ | 0.0212 (0.0192–0.0240) | 0.0183 (0.0173–0.0195) |
| U per gene | 3.8 × 10⁻⁴ | 8.5 × 10⁻⁵ |
| t = sh | 3.3 × 10⁻⁴ | 7.1 × 10⁻⁵ |
| B(0) | 0.57 (0.49–0.63) | 0.55 (0.45–0.64) |
| Half / 95% recovery distance | 0.018 / 0.14 cM | 0.004 / 0.03 cM |
| *Genome-wide fit* | | |
| π₀ | 0.0189 (0.0183–0.0195) | 0.0172 (0.0166–0.0179) |
| u per bp | 3.2 × 10⁻¹⁰ | 1.25 × 10⁻¹⁰ |
| Mean B | 0.74 | 0.81 |
| Window R² | 0.072 | 0.054 |

- **Depth at genes is the same** under both maps.
- **The trough is about four times wider in cM under FineMap.** FineMap places more recombination around genes than the smoothly interpolated NAM map, so the same physical trough spans more genetic distance.
- **FineMap fits the genome-wide model better** and implies stronger average BGS (mean B 0.74 vs 0.81) and a higher π₀.
- **Selection regime.** Under the NAM map with μ = 7.3 × 10⁻⁸, N<sub>e</sub>·t ≈ 4.5, outside the regime where classic BGS theory holds. FineMap's larger t avoids that inconsistency.

NAM-map outputs: [bgs_fit_nam_delcorr.png](results/nam_pi_20261120/bgs_fit_nam_delcorr.png), [bgs_windows_nam_delcorr.png](results/nam_pi_20261120/bgs_windows_nam_delcorr.png), [pi_tss_distance_cM_nam_delcorr.png](results/nam_pi_20261120/pi_tss_distance_cM_nam_delcorr.png).

## Caveats

- **π₀ is not a selection-free baseline.** Only the nearest gene enters the single-locus model, and the genome-wide model assumes uniform u. Sites far from their nearest gene still feel BGS from all other genes, so neutral diversity in a genome without selection would exceed π₀. A full map-based BGS model summing over all genes (e.g. McVicker et al. 2009) would be needed to estimate that.
- **The deletion model is an assumption.** If missing calls were instead mostly derived *insertions* in B73 and the called lines, Ramos-Onsins et al. (2026, Fig. 4) predict a much larger downward bias at those sites (π/θ ≈ 0.5–0.6 at high insertion frequency). If they reflect alignment failure in divergent haplotypes, the bias is different again.
- **The non-callable genome is excluded, and it is probably more diverse.** The deletion correction applies only to retained sites (≤ 6 missing). The 56% of the genome masked upstream for missingness is excluded entirely. Sequence that fails to align across most founders is likely TE-rich, intergenic and weakly constrained, so it is expected to be *more* diverse than the callable, largely genic sequence. Its exclusion is a selection effect that no per-site reweighting fixes, and it is not uniform:

  | Window recombination quintile (median FineMap cM/Mb) | 0.04 | 0.11 | 0.26 | 0.60 | 1.90 |
  |---|---|---|---|---|---|
  | Mean callable fraction of window | 0.68 | 0.53 | 0.44 | 0.38 | 0.36 |
  | Mean genes per window | 0.8 | 1.2 | 1.8 | 2.4 | 3.7 |

  Callable fraction falls as recombination rises (Spearman ρ = −0.37 across windows). More of the excluded sequence also lies far from genes: 12.1% of reference bp but only 7.1% of callable sites are more than 0.03 cM from a TSS. Consequences:
  - **π₀ is probably an underestimate.** Both fits estimate π₀ from callable sequence. Most of the excluded, more diverse sequence lies where π₀ is estimated: far from genes in the single-locus fit, and in high-recombination windows in the genome-wide fit.
  - **The recombination dependence is probably steeper than estimated.** High-recombination windows lose the most likely-diverse sequence, so their observed π is depressed the most. That flattens the π vs r curve.
  - **B and u are affected in opposite directions.** If π₀ is too low, B(0) and mean B are overestimated, meaning the reduction at genes is underestimated. u is then more likely too small than too large.
  - **Callable π is not genome-wide π.** All π values here describe the callable, mostly genic fraction and should not be read as genome-wide averages.
- **Model assumptions.** Equilibrium, constant population size and complete additivity are assumed, and the single-locus approximation ignores interference among selected sites. Maize domestication bottlenecks and recent expansion violate the first two, so U, t and u should be read as effective parameters.
- **Map resolution.** The hierarchical FineMap is piecewise constant in 100 kb bins with partial pooling, and cM is interpolated linearly within bins. Genetic distances below about 100 kb therefore inherit the local bin rate, and sharp hotspots are smoothed.
- **Genome-wide model.** π₀e<sup>−u/r</sup> assumes u and r are constant over the scale on which BGS acts, and takes each window's rate as its local r. Rates vary along chromosomes, so the model is a first-order description of the rate dependence, not a full map-based BGS calculation.
- **Fit range.** The single-locus fit uses 0–0.1 cM. Extending it to 0.2 cM does not change π₀ or B(0).

## Scripts

All in [scripts/](scripts/). Every script that computes π applies the deletion correction through `--deletion-correction data/deletion_pi_correction_n26.tsv`.

**Inputs**

| Script | What it does |
|---|---|
| [deletion_pi_correction.py](scripts/deletion_pi_correction.py) | Computes c(m, n), the expected π inside a neutral derived deletion carried by m of n haplotypes relative to θ, from msprime genealogies. Writes [data/deletion_pi_correction_n26.tsv](data/deletion_pi_correction_n26.tsv). |
| [hapmap_to_windows.py](scripts/hapmap_to_windows.py) | Converts the NAM HapMap map to 100 kb windows in the FineMap BED format (cM at both edges, cM/Mb), with linear interpolation and NA outside the marker span. Used for the window grid and the NAM comparison. FineMap needs no conversion. |
| [degenerate_sites.py](scripts/degenerate_sites.py) | Supplies the transcript choice: one transcript per protein-coding gene, canonical if flagged, else longest CDS. Imported by the TSS scripts. |
| [syn_tss_profile.py](scripts/syn_tss_profile.py) | Supplies `mrna_spans` (transcript coordinates, used to place TSSs). Imported. |

**Computing π**

| Script | What it does |
|---|---|
| [haploid_pi.py](scripts/haploid_pi.py) | Ratio-of-sums π from haploid all-sites VCFs in a BED of windows, with optional deletion correction. Provides the VCF parser shared by `pi_tss_distance.py`. Produces the windowed π used in the genome-wide fit. |
| [pi_tss_distance.py](scripts/pi_tss_distance.py) | Streams one chromosome's VCF and assigns every callable site to its nearest canonical TSS in bp and in cM (FineMap and NAM map in one pass). Accumulates corrected Σd, Σp and site counts in signed distance bins per 10 Mb block, and writes one `.npz` per chromosome. |
| [pi_vs_recombination.py](scripts/pi_vs_recombination.py) | Joins windowed π to a map, drops windows with fewer than 5,000 callable sites or an undefined rate, and writes the window table (`_windows.tsv.gz`) used by `fit_bgs_windows.py`. |

**Figures, tables and fits**

| Script | What it does |
|---|---|
| [plot_pi_tss_distance.py](scripts/plot_pi_tss_distance.py) | Combines the per-chromosome `.npz` files, folds and rebins distances, computes block-bootstrap intervals, and writes the π vs kb and π vs cM summary (`_summary.tsv`, both maps). |
| [plot_pi_cm_single.py](scripts/plot_pi_cm_single.py) | From that summary, draws the single-map π vs cM figure and writes its table (`pi_tss_distance_cM_finemap_delcorr.png/.tsv`). |
| [fit_bgs_tss_distance.py](scripts/fit_bgs_tss_distance.py) | Fits the single-locus BGS model to π vs cM distance, with block-bootstrap refits. Writes `bgs_fit_finemap_delcorr.png`, `_params.tsv` and `_bins.tsv`. |
| [fit_bgs_windows.py](scripts/fit_bgs_windows.py) | Fits the genome-wide model π₀e<sup>−u/r</sup> to windowed π vs recombination rate, with block-bootstrap refits (plus the gene-density variant, written to the parameter table only). Writes `bgs_windows_finemap_delcorr.png`, `_params.tsv` and `_bins.tsv`. |

**Farm (Slurm) wrappers**

| Script | What it does |
|---|---|
| [pi_tss_distance_farm.sh](scripts/pi_tss_distance_farm.sh) | Array job, one task per chromosome, running `pi_tss_distance.py` with both maps. `OUT_DIR` and `DELETION_CORRECTION` are set by environment variable. |
| [pi_tss_distance_plot.sh](scripts/pi_tss_distance_plot.sh) | Runs `plot_pi_tss_distance.py` on the array output. |
| [nam_pi_farm.sh](scripts/nam_pi_farm.sh) | Array job, one task per chromosome × site class (all, 0D, 4D), running `haploid_pi.py`. Only the all-sites output is used in this report. |
| [nam_pi_analyze.sh](scripts/nam_pi_analyze.sh) | Merges the per-chromosome π tables and runs `pi_vs_recombination.py` for FineMap and the NAM map, producing the window tables. It also runs the coding-site and gene-profile analyses, which are not part of this report. |

## Reproducing the Analysis

Deployment root on Farm: `/quobyte/jrigrp/jri/projects/finemap/finemap_nam_pi_20261120` (`scripts/`, `inputs/`, outputs). `inputs/finemap_hierarchical_v5.bed` is a copy of the repository file. Conda env: `/quobyte/jrigrp/jri/envs/finemap_singer`.

```bash
# inputs
python scripts/hapmap_to_windows.py --hapmap inputs/nam_te_all.chr.hapmap \
    --fai inputs/v5.fa.gz.fai --out inputs/nam_windows_100kb.bed
python scripts/deletion_pi_correction.py --n 26 --reps 200000 --seed 1 \
    --out inputs/deletion_pi_correction_n26.tsv
# inputs/populations.txt: the 26 VCF sample names, each with population "maize"

export DELETION_CORRECTION=inputs/deletion_pi_correction_n26.tsv
# windowed pi and window tables (pi_vs_rec_finemap_delcorr_windows.tsv.gz, ..._nam_...)
PI_DIR=pi_delcorr sbatch --export=ALL --array=0-29 -p low -A jrigrp -c 1 --mem=8G \
    -t 4:00:00 --requeue scripts/nam_pi_farm.sh
PI_DIR=pi_delcorr TAG=_delcorr sbatch --export=ALL --dependency=afterok:<PI_JOB> \
    -p low -A jrigrp -c 1 --mem=16G -t 3:00:00 --requeue scripts/nam_pi_analyze.sh
# pi vs distance to nearest TSS, one task per chromosome (both maps)
OUT_DIR=tss_distance_delcorr sbatch --export=ALL --array=0-9 -p low -A jrigrp -c 1 \
    --mem=8G -t 4:00:00 --requeue scripts/pi_tss_distance_farm.sh
OUT_DIR=tss_distance_delcorr TAG=_delcorr sbatch --export=ALL --dependency=afterok:<TSS_JOB> \
    -p low -A jrigrp -c 1 --mem=8G -t 1:00:00 --requeue scripts/pi_tss_distance_plot.sh

# locally, after copying results/pi_tss_distance_delcorr_summary.tsv to results/nam_pi_20261120/,
# tss_distance_delcorr/chr*.npz to data/pixy/, and results/pi_vs_rec_finemap_delcorr_windows.tsv.gz
# to data/pixy/
R=results/nam_pi_20261120
python scripts/plot_pi_cm_single.py --summary $R/pi_tss_distance_delcorr_summary.tsv \
    --map finemap --out-prefix $R/pi_tss_distance_cM_finemap_delcorr
python scripts/fit_bgs_tss_distance.py --npz data/pixy/tss_distance_delcorr/chr*.npz \
    --map finemap --out-prefix $R/bgs_fit_finemap_delcorr
python scripts/fit_bgs_windows.py --windows data/pixy/pi_vs_rec_finemap_delcorr_windows.tsv.gz \
    --gff data/Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.gff3.gz \
    --out-prefix $R/bgs_windows_finemap_delcorr
# NAM-map comparison: the same three commands with --map nam / the _nam_ window table
```

Per-chromosome jobs take 2–10 minutes each. Each fit, with its bootstrap refits, takes about a minute.

Checks:

- The VCF parser shared with [scripts/haploid_pi.py](scripts/haploid_pi.py) passes `haploid_pi.py --self-test`.
- On a synthetic VCF, the binned Σd, Σp and site counts from `pi_tss_distance.py` equal `haploid_pi.py`'s whole-chromosome totals exactly, both with and without the correction.

## References

- Beissinger, T. M., L. Wang, K. Crosby, A. Durvasula, M. B. Hufford, and J. Ross-Ibarra, 2016. Recent demography drives changes in linked selection across the maize genome. *Nature Plants* 2: 16084.
- Charlesworth, B., M. T. Morgan, and D. Charlesworth, 1993. The effect of deleterious mutations on neutral molecular variation. *Genetics* 134: 1289–1303.
- Hudson, R. R., and N. L. Kaplan, 1995. Deleterious background selection with recombination. *Genetics* 141: 1605–1617.
- Hufford, M. B., et al., 2021. *De novo* assembly, annotation, and comparative analysis of 26 diverse maize genomes. *Science* 373: 655–662.
- Korunes, K. L., and K. Samuk, 2021. pixy: Unbiased estimation of nucleotide diversity and divergence in the presence of missing data. *Molecular Ecology Resources* 21: 1359–1368.
- McVicker, G., D. Gordon, C. Davis, and P. Green, 2009. Widespread genomic signatures of natural selection in hominid evolution. *PLoS Genetics* 5: e1000471.
- Nordborg, M., B. Charlesworth, and D. Charlesworth, 1996. The effect of recombination on background selection. *Genetical Research* 67: 159–174.
- Ramos-Onsins, S. E., J. Ross-Ibarra, M. Cáceres, and L. Ferretti, 2026. Bias in diversity estimators and neutrality tests induced by neutral polymorphic structural variants. *bioRxiv* doi:10.64898/2026.02.26.708357.
- Woodhouse, M. R., et al., 2025. Tools and Resources at the Maize Genetics and Genomics Database (MaizeGDB). *Cold Spring Harbor Protocols* 2025(1). doi:10.1101/pdb.over108430.
