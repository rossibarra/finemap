#!/usr/bin/env python3
"""Fit the classic genome-wide background selection model to windowed pi vs
local recombination rate.

Integrating the single-locus BGS reduction (Nordborg et al. 1996),
exp(-u t / (2 (t + r|x|)^2)) per selected bp at physical distance x, over
selected sites spread at density u per bp on both sides of a neutral site in a
long chromosome with recombination r Morgans per bp gives (Hudson & Kaplan 1995)

    B = exp(-u / r),   pi = pi0 * exp(-u / r),

independent of t. Two versions are fitted:

  uniform  u is the same everywhere (one parameter u per bp)
  genes    u = U_g * g, with g the local density of protein-coding genes (TSSs
           per bp, averaged over a centred neighbourhood of --gene-window
           windows) and U_g the deleterious mutation rate per gene -- directly
           comparable to U from fit_bgs_tss_distance.py

r is the window rate (cM/Mb) * 1e-8. Fitted by least squares on window pi
weighted by each window's number of pairwise comparisons; 95% intervals from
refitting to bootstrap resamples of --block-mb physical blocks within
chromosomes.

  python scripts/fit_bgs_windows.py --windows data/pixy/pi_vs_rec_nam_delcorr_windows.tsv.gz \
      --gff GFF3 --out-prefix results/nam_pi_20261120/bgs_windows_nam_delcorr
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from degenerate_sites import pick_transcripts, read_gff  # noqa: E402
from syn_tss_profile import mrna_spans  # noqa: E402


def gene_density(gff, chroms, window, k):
    """{chrom: TSS-per-bp array per window}, centred rolling mean over k windows."""
    tx_meta, tx_cds = read_gff(gff, set(chroms))
    spans = mrna_spans(gff, set(chroms))
    tss = {c: [] for c in chroms}
    for tx, c, st, _ in pick_transcripts(tx_meta, tx_cds):
        lo, hi = spans[tx]
        tss[c].append(lo if st == "+" else hi)
    out = {}
    for c in chroms:
        idx = (np.array(tss[c]) - 1) // window
        counts = np.bincount(idx, minlength=idx.max() + 1).astype(float)
        out[c] = (pd.Series(counts).rolling(k, center=True, min_periods=1).mean()
                  .to_numpy() / window)
    return out


def model(theta, r, g, kind):
    pi0 = theta[0]
    u = 10 ** theta[1] * (g if kind == "genes" else 1.0)
    return pi0 * np.exp(-u / r)


def fit(df, kind, w, start):
    r = df.rate.to_numpy() * 1e-8
    g = df.g.to_numpy()
    y = df.avg_pi.to_numpy()
    sw = np.sqrt(w)
    res = least_squares(lambda th: sw * (model(th, r, g, kind) - y), start,
                        bounds=([0, -14], [1, 0]))
    return res.x


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--windows", required=True, help="pi_vs_recombination.py _windows.tsv.gz")
    ap.add_argument("--gff", required=True)
    ap.add_argument("--gene-window", type=int, default=11,
                    help="windows averaged for gene density (default 11 = 1.1 Mb)")
    ap.add_argument("--block-mb", type=float, default=5.0)
    ap.add_argument("--n-boot", type=int, default=500)
    ap.add_argument("--n-bins", type=int, default=20)
    ap.add_argument("--seed", type=int, default=20261120)
    ap.add_argument("--out-prefix", required=True)
    a = ap.parse_args()

    df = pd.read_csv(a.windows, sep="\t")
    window = int((df.end - df.start).mode().iloc[0])
    dens = gene_density(a.gff, sorted(df.chrom.unique()), window, a.gene_window)
    df["g"] = [dens[c][s // window] if s // window < len(dens[c]) else 0.0
               for c, s in zip(df.chrom, df.start)]
    df = df[df.rate > 0].reset_index(drop=True)
    w = df.count_comparisons.to_numpy(float)
    w = w / w.mean()

    est = {k: fit(df, k, w, [df.avg_pi.max(), -9.5]) for k in ("uniform", "genes")}

    # block bootstrap, blocks within chromosomes
    blocks = (df.chrom + ":" + (df.start // int(a.block_mb * 1e6)).astype(str)).to_numpy()
    ublocks, inv = np.unique(blocks, return_inverse=True)
    rng = np.random.default_rng(a.seed)
    boot = {k: [] for k in est}
    for _ in range(a.n_boot):
        counts = rng.multinomial(len(ublocks), np.full(len(ublocks), 1 / len(ublocks)))
        wb = w * counts[inv]
        keep = wb > 0
        for k in est:
            boot[k].append(fit(df[keep], k, wb[keep], est[k]))
    boot = {k: np.array(v) for k, v in boot.items()}

    r = df.rate.to_numpy() * 1e-8
    g = df.g.to_numpy()
    rows = []
    for k in est:
        pred = model(est[k], r, g, k)
        ss_res = np.sum(w * (df.avg_pi - pred) ** 2)
        ss_tot = np.sum(w * (df.avg_pi - np.average(df.avg_pi, weights=w)) ** 2)
        b_mean = np.average(pred / est[k][0], weights=w)
        lo = np.quantile(boot[k], 0.025, axis=0)
        hi = np.quantile(boot[k], 0.975, axis=0)
        unit = "per bp" if k == "uniform" else "per gene"
        rows += [(k, "pi0", est[k][0], lo[0], hi[0]),
                 (k, f"u ({unit})", 10 ** est[k][1], 10 ** lo[1], 10 ** hi[1]),
                 (k, "mean B (weighted)", b_mean, np.nan, np.nan),
                 (k, "weighted R2", 1 - ss_res / ss_tot, np.nan, np.nan)]
        df[f"pred_{k}"] = pred
    params = pd.DataFrame(rows, columns=["model", "parameter", "estimate", "ci_low", "ci_high"])
    params.to_csv(f"{a.out_prefix}_params.tsv", sep="\t", index=False, float_format="%.6g")
    print(f"{len(df):,} windows, {len(ublocks)} bootstrap blocks")
    print(params.to_string(index=False, float_format=lambda v: f"{v:.4g}"))

    # binned observed vs predicted by rate quantile
    df["bin"] = pd.qcut(df.rate.rank(method="first"), a.n_bins, labels=False)
    agg = df.groupby("bin").apply(lambda b: pd.Series({
        "rate_median": b.rate.median(),
        "pi_obs": b.count_diffs.sum() / b.count_comparisons.sum(),
        "pred_uniform": np.average(b.pred_uniform, weights=b.count_comparisons),
        "pred_genes": np.average(b.pred_genes, weights=b.count_comparisons),
        "genes_per_Mb": b.g.mean() * 1e6}), include_groups=False)
    bin_of_block = {}
    obs_boot = []
    for _ in range(a.n_boot):
        counts = rng.multinomial(len(ublocks), np.full(len(ublocks), 1 / len(ublocks)))
        wb = counts[inv]
        d = np.bincount(df.bin, weights=df.count_diffs * wb, minlength=a.n_bins)
        p = np.bincount(df.bin, weights=df.count_comparisons * wb, minlength=a.n_bins)
        obs_boot.append(d / p)
    agg["ci_low"], agg["ci_high"] = np.quantile(np.array(obs_boot), [0.025, 0.975], axis=0)
    agg.to_csv(f"{a.out_prefix}_bins.tsv", sep="\t", float_format="%.6g")

    plt.rcParams.update({"font.size": 15})
    fig, ax = plt.subplots(figsize=(7, 4.8))
    pi0 = est["uniform"][0]
    pi0_lo, pi0_hi = np.quantile(boot["uniform"][:, 0], [0.025, 0.975])
    ax.axhspan(pi0_lo, pi0_hi, color="#B44B40", alpha=0.12, lw=0)
    ax.axhline(pi0, color="#B44B40", ls="--", lw=1.5,
               label=rf"expected neutral $\pi_0$ = {pi0:.4f}")
    ax.fill_between(agg.rate_median, agg.ci_low, agg.ci_high, color="0.75", lw=0)
    ax.plot(agg.rate_median, agg.pi_obs, "o-", color="black", lw=2, ms=4, label="observed")
    ax.plot(agg.rate_median, agg.pred_uniform, color="#3A7CA5", lw=2,
            label=r"BGS, $\pi_0 e^{-u/r}$")
    ax.set_xscale("log")
    ax.set_xlabel("recombination rate (cM/Mb)", fontsize=17)
    ax.set_ylabel(r"$\pi$", fontsize=19)
    ax.tick_params(labelsize=14)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False, fontsize=11, loc="lower right")
    fig.tight_layout()
    fig.savefig(f"{a.out_prefix}.png", dpi=200)
    fig.savefig(f"{a.out_prefix}.pdf")
    print(f"wrote {a.out_prefix}.png/.pdf, _params.tsv, _bins.tsv")


if __name__ == "__main__":
    main()
