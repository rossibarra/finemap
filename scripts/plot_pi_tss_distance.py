#!/usr/bin/env python3
"""Plot pi at all sites vs distance to the nearest TSS, from pi_tss_distance.py output.

Distances are folded (upstream and downstream pooled) and rebinned; pi in a bin
is sum(diffs) / sum(pairs) over all sites in it. 95% bands come from resampling
10 Mb chromosome blocks with replacement. Two figures: physical distance (kb)
and genetic distance (cM, one line per map).

  python scripts/plot_pi_tss_distance.py --npz tss_dist_chr*.npz --out-prefix results/pi_tss
"""
import argparse

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

MAP_STYLE = {"nam": ("#B44B40", "NAM map"), "finemap": ("#3A7CA5", "FineMap hierarchical")}


def fold_rebin(arr, fine, width, maxd):
    """arr (3, blocks, nbin) signed fine bins -> (3, blocks, nout) |distance| bins."""
    nfine = arr.shape[-1]
    centers = (np.arange(nfine) - nfine // 2 + 0.5) * fine
    out_bin = np.floor(np.abs(centers) / width).astype(int)
    nout = int(round(maxd / width))
    ok = out_bin < nout
    res = np.zeros(arr.shape[:2] + (nout,))
    for j in np.flatnonzero(ok):
        res[..., out_bin[j]] += arr[..., j]
    return res


def curve(arr, n_boot, rng):
    d, p = arr[0], arr[1]
    keep = p.sum(1) > 0
    d, p = d[keep], p[keep]
    w = rng.multinomial(len(d), np.full(len(d), 1 / len(d)), size=n_boot)
    with np.errstate(invalid="ignore", divide="ignore"):
        pi = d.sum(0) / p.sum(0)
        boot = (w @ d) / (w @ p)
    lo, hi = np.nanquantile(boot, [0.025, 0.975], axis=0)
    return pi, lo, hi


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--npz", nargs="+", required=True)
    ap.add_argument("--kb-bin", type=float, default=1.0)
    ap.add_argument("--kb-max", type=float, default=100.0)
    ap.add_argument("--cm-bin", type=float, default=0.002)
    ap.add_argument("--cm-max", type=float, default=0.1)
    ap.add_argument("--n-boot", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=20261120)
    ap.add_argument("--out-prefix", required=True)
    a = ap.parse_args()

    data = [np.load(f) for f in a.npz]
    keys = [k for k in data[0].files if k not in ("chrom", "bp_bin", "cm_bin")]
    cat = {k: np.concatenate([d[k] for d in data], axis=1) for k in keys}
    bp_fine, cm_fine = float(data[0]["bp_bin"]), float(data[0]["cm_bin"])
    rng = np.random.default_rng(a.seed)
    rows = []

    fig, ax = plt.subplots(figsize=(5.5, 3.8))
    arr = fold_rebin(cat["bp"], bp_fine, a.kb_bin * 1000, a.kb_max * 1000)
    pi, lo, hi = curve(arr, a.n_boot, rng)
    x = (np.arange(len(pi)) + 0.5) * a.kb_bin
    ax.fill_between(x, lo, hi, color="#52514E", alpha=0.2, lw=0)
    ax.plot(x, pi, color="#52514E", lw=1.5)
    rows += [("bp", "", (i * a.kb_bin), ((i + 1) * a.kb_bin), arr[2, :, i].sum(), pi[i], lo[i], hi[i])
             for i in range(len(pi))]
    ax.set_xlabel("distance to nearest TSS (kb)")
    ax.set_ylabel(r"$\pi$ (all sites)")
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(f"{a.out_prefix}_kb.png", dpi=200)
    fig.savefig(f"{a.out_prefix}_kb.pdf")

    fig, ax = plt.subplots(figsize=(5.5, 3.8))
    for name in [k for k in keys if k != "bp"]:
        arr = fold_rebin(cat[name], cm_fine, a.cm_bin, a.cm_max)
        pi, lo, hi = curve(arr, a.n_boot, rng)
        x = (np.arange(len(pi)) + 0.5) * a.cm_bin
        col, lab = MAP_STYLE.get(name, ("#52514E", name))
        ax.fill_between(x, lo, hi, color=col, alpha=0.2, lw=0)
        ax.plot(x, pi, color=col, lw=1.5, label=lab)
        rows += [("cM", name, i * a.cm_bin, (i + 1) * a.cm_bin, arr[2, :, i].sum(), pi[i], lo[i], hi[i])
                 for i in range(len(pi))]
    ax.set_xlabel("genetic distance to nearest TSS (cM)")
    ax.set_ylabel(r"$\pi$ (all sites)")
    ax.legend(frameon=False)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(f"{a.out_prefix}_cM.png", dpi=200)
    fig.savefig(f"{a.out_prefix}_cM.pdf")

    pd.DataFrame(rows, columns=["unit", "map", "dist_start", "dist_end", "sites", "pi",
                                "ci_low", "ci_high"]).to_csv(
        f"{a.out_prefix}_summary.tsv", sep="\t", index=False, float_format="%.6g")
    print(f"wrote {a.out_prefix}_kb/_cM .png/.pdf and _summary.tsv")


if __name__ == "__main__":
    main()
