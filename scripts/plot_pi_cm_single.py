#!/usr/bin/env python3
"""Single-map figure and table of pi vs genetic distance to the nearest TSS.

Reads the _summary.tsv written by plot_pi_tss_distance.py, keeps the cM rows
for one map, and writes a black-line / grey-CI figure (large labels) plus a
tidy table (cM_start, cM_end, cM_mid, n_sites, pi_delcorr, ci_low, ci_high).

  python scripts/plot_pi_cm_single.py --summary results/pi_tss_distance_delcorr_summary.tsv \
      --map nam --out-prefix results/nam_pi_20261120/pi_tss_distance_cM_nam_delcorr
"""
import argparse

import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--summary", required=True)
    ap.add_argument("--map", default="nam")
    ap.add_argument("--out-prefix", required=True)
    a = ap.parse_args()

    d = pd.read_csv(a.summary, sep="\t")
    g = d[(d["unit"] == "cM") & (d["map"] == a.map)].copy()
    g["cM_mid"] = (g.dist_start + g.dist_end) / 2
    out = g[["dist_start", "dist_end", "cM_mid", "sites", "pi", "ci_low", "ci_high"]].rename(
        columns={"dist_start": "cM_start", "dist_end": "cM_end", "sites": "n_sites",
                 "pi": "pi_delcorr"})
    out["n_sites"] = out.n_sites.astype(int)
    out.to_csv(f"{a.out_prefix}.tsv", sep="\t", index=False, float_format="%.6g")

    plt.rcParams.update({"font.size": 15})
    fig, ax = plt.subplots(figsize=(6.5, 4.6))
    ax.fill_between(out.cM_mid, out.ci_low, out.ci_high, color="0.75", lw=0)
    ax.plot(out.cM_mid, out.pi_delcorr, color="black", lw=2)
    ax.set_xlabel("genetic distance to nearest TSS (cM)", fontsize=17)
    ax.set_ylabel(r"$\pi$", fontsize=19)
    ax.tick_params(labelsize=14)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(f"{a.out_prefix}.png", dpi=200)
    fig.savefig(f"{a.out_prefix}.pdf")
    print(f"wrote {a.out_prefix}.png/.pdf/.tsv")


if __name__ == "__main__":
    main()
