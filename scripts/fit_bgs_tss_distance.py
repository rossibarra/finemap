#!/usr/bin/env python3
"""Fit the classic single-locus background selection model to pi vs genetic
distance to the nearest TSS (pi_tss_distance.py output).

Model (Nordborg, Charlesworth & Charlesworth 1996): a neutral site at genetic
distance d (Morgans) from a gene with deleterious mutation rate U (per
generation, summed over the gene) and heterozygous selection coefficient t = sh:

    pi(d) = pi0 * exp(-U t / (2 (t + d (1 - t))^2))

pi0 is the expected neutral diversity (pi far from the focal gene). Fitted by
weighted least squares on the folded, rebinned curve (weights = inverse
bootstrap variance of each bin); 95% intervals on pi0, U, t and the fitted curve
come from refitting to bootstrap resamples of 10 Mb chromosome blocks.

Caveat: only the nearest gene is modelled. Every other gene also reduces
diversity, so pi0 is the asymptote for sites far from their nearest gene, still
below the diversity of a genome with no selection at all.

  python scripts/fit_bgs_tss_distance.py --npz data/pixy/tss_distance_delcorr/chr*.npz \
      --map nam --out-prefix results/nam_pi_20261120/bgs_fit_nam_delcorr
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd
from scipy.optimize import curve_fit

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from plot_pi_tss_distance import fold_rebin  # noqa: E402


def bgs(d_cm, pi0, log10_u, log10_t):
    u, t = 10 ** log10_u, 10 ** log10_t
    d = d_cm / 100.0
    return pi0 * np.exp(-u * t / (2 * (t + d * (1 - t)) ** 2))


def fit(x, d, p, sigma, p0):
    pi = d.sum(0) / p.sum(0)
    ok = np.isfinite(pi) & np.isfinite(sigma)
    est, _ = curve_fit(bgs, x[ok], pi[ok], p0=p0, sigma=sigma[ok], maxfev=20000,
                       bounds=([0, -9, -7], [1, 0, 0]))
    return est


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--npz", nargs="+", required=True)
    ap.add_argument("--map", default="nam")
    ap.add_argument("--cm-bin", type=float, default=0.002)
    ap.add_argument("--cm-max", type=float, default=0.1)
    ap.add_argument("--n-boot", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=20261120)
    ap.add_argument("--out-prefix", required=True)
    a = ap.parse_args()

    data = [np.load(f) for f in a.npz]
    arr = np.concatenate([d[a.map] for d in data], axis=1)
    arr = fold_rebin(arr, float(data[0]["cm_bin"]), a.cm_bin, a.cm_max)
    keep = arr[1].sum(1) > 0
    D, P, S = arr[0][keep], arr[1][keep], arr[2][keep]
    nb = len(D)
    x = (np.arange(D.shape[1]) + 0.5) * a.cm_bin

    rng = np.random.default_rng(a.seed)
    w = rng.multinomial(nb, np.full(nb, 1 / nb), size=a.n_boot)
    with np.errstate(invalid="ignore", divide="ignore"):
        pi = D.sum(0) / P.sum(0)
        boot_pi = (w @ D) / (w @ P)
    sigma = np.nanstd(boot_pi, axis=0)

    p0 = [np.nanmax(pi), -4.5, -4.5]
    est = fit(x, D, P, sigma, p0)
    grid = np.linspace(0, a.cm_max, 400)
    boot_est, boot_curve = [], []
    for i in range(a.n_boot):
        try:
            e = fit(x, D * w[i][:, None], P * w[i][:, None], sigma, est)
        except RuntimeError:
            continue
        boot_est.append(e)
        boot_curve.append(bgs(grid, *e))
    boot_est = np.array(boot_est)
    boot_curve = np.array(boot_curve)

    def ci(v):
        return np.quantile(v, [0.025, 0.975])

    rows = []
    for name, val, bv in [("pi0", est[0], boot_est[:, 0]),
                          ("U", 10 ** est[1], 10 ** boot_est[:, 1]),
                          ("t_sh", 10 ** est[2], 10 ** boot_est[:, 2]),
                          ("B_at_TSS", np.exp(-(10 ** est[1]) / (2 * 10 ** est[2])),
                           np.exp(-(10 ** boot_est[:, 1]) / (2 * 10 ** boot_est[:, 2]))),
                          ("pi_at_TSS", bgs(0, *est), boot_curve[:, 0])]:
        lo, hi = ci(bv)
        rows.append((name, val, lo, hi))
    params = pd.DataFrame(rows, columns=["parameter", "estimate", "ci_low", "ci_high"])
    params.to_csv(f"{a.out_prefix}_params.tsv", sep="\t", index=False, float_format="%.6g")
    print(f"{len(boot_est)} of {a.n_boot} bootstrap fits converged")
    print(params.to_string(index=False, float_format=lambda v: f"{v:.4g}"))

    lo_pi, hi_pi = np.nanquantile(boot_pi, [0.025, 0.975], axis=0)
    curve_lo, curve_hi = np.quantile(boot_curve, [0.025, 0.975], axis=0)
    pd.DataFrame({"cM_mid": x, "n_sites": S.sum(0).astype(int), "pi": pi,
                  "ci_low": lo_pi, "ci_high": hi_pi,
                  "bgs_fit": bgs(x, *est)}).to_csv(
        f"{a.out_prefix}_bins.tsv", sep="\t", index=False, float_format="%.6g")

    plt.rcParams.update({"font.size": 15})
    fig, ax = plt.subplots(figsize=(6.8, 4.8))
    pi0_lo, pi0_hi = params.set_index("parameter").loc["pi0", ["ci_low", "ci_high"]]
    ax.axhspan(pi0_lo, pi0_hi, color="#B44B40", alpha=0.12, lw=0)
    ax.axhline(est[0], color="#B44B40", ls="--", lw=1.5,
               label=rf"expected neutral $\pi_0$ = {est[0]:.4f}")
    ax.fill_between(x, lo_pi, hi_pi, color="0.75", lw=0)
    ax.plot(x, pi, color="black", lw=2, label="observed")
    ax.fill_between(grid, curve_lo, curve_hi, color="#3A7CA5", alpha=0.25, lw=0)
    ax.plot(grid, bgs(grid, *est), color="#3A7CA5", lw=2, label="BGS fit")
    ax.set_xlabel("genetic distance to nearest TSS (cM)", fontsize=17)
    ax.set_ylabel(r"$\pi$", fontsize=19)
    ax.tick_params(labelsize=14)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False, fontsize=12, loc="lower right")
    fig.tight_layout()
    fig.savefig(f"{a.out_prefix}.png", dpi=200)
    fig.savefig(f"{a.out_prefix}.pdf")
    print(f"wrote {a.out_prefix}.png/.pdf, _params.tsv, _bins.tsv")


if __name__ == "__main__":
    main()
