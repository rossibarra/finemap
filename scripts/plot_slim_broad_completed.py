#!/usr/bin/env python3
"""Plot completed broad-map replicates without overwriting existing outputs."""
import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    folder = args.directory
    targets = [folder / f"broad_map_diversity.{ext}" for ext in ["png", "pdf"]]
    summary_path = folder / "broad_map_replicate_means.tsv"
    if any(p.exists() for p in targets + [summary_path]):
        raise SystemExit("Refusing to overwrite plot or summary outputs")
    records = []
    qc = []
    for replicate in range(1, 11):
        with (folder / f"replicate_{replicate:02d}.tsv").open() as f:
            data = list(csv.DictReader(f, delimiter="\t"))
        assert len(data) == 1000
        assert all(r["scenario"] == "broad" and int(r["replicate"]) == replicate for r in data)
        records.extend(data)
        qc.append(json.loads((folder / f"replicate_{replicate:02d}.qc.json").read_text()))
    x = np.array([float(r["recombination_rate"]) * 1e8 for r in records])
    bins = np.round(np.log10(x), 8)
    levels = np.unique(bins)
    assert len(levels) == 5
    replicate_ids = np.array([int(r["replicate"]) for r in records])
    colors = plt.get_cmap("tab10").colors
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.9), sharex=True, sharey=True)
    summary = []
    for ax, category in zip(axes, ["synonymous", "intergenic", "nonsynonymous"]):
        pi = np.array([float(r[f"pi_{category}"]) for r in records])
        opportunities = np.array([float(r[f"{category}_opportunities"]) for r in records])
        valid = np.isfinite(pi) & (opportunities > 0)
        ax.scatter(x[valid], pi[valid], s=7, color="#738294", alpha=.08,
                   linewidths=0, rasterized=True, zorder=1)
        for replicate in range(1, 11):
            xs, means = [], []
            for level in levels:
                take = valid & (replicate_ids == replicate) & (bins == level)
                mean = np.average(pi[take], weights=opportunities[take])
                rate = float(np.mean(x[take]))
                xs.append(rate)
                means.append(mean)
                summary.append([category, replicate, rate, int(take.sum()),
                                float(opportunities[take].sum()), float(mean)])
            ax.plot(xs, means, "o-", color=colors[replicate-1], lw=1,
                    ms=3.5, alpha=.85, zorder=3)
        ax.axhline(.02, color="#555555", ls="--", lw=1, zorder=2)
        ax.set_title(category.capitalize(), fontsize=13)
        ax.set_xscale("log")
        ax.set_xlabel("Recombination rate (cM/Mb)")
        ax.grid(axis="y", color="#dddddd", lw=.6)
        ax.spines[["top", "right"]].set_visible(False)
        ax.set_ylim(bottom=0)
    axes[0].set_ylabel("π per class opportunity")
    fig.suptitle("Broad recombination map · 10 completed replicates", fontsize=16, y=.98)
    fig.text(.5, .91, "10 Mb · 200 genes × 5 kb · N = 5,000 · 50,000 generations", ha="center", fontsize=11)
    handles = [Line2D([0], [0], color=colors[i], marker="o", lw=1, ms=3,
                      label=str(i+1)) for i in range(10)]
    fig.legend(handles=handles, title="Replicate", ncol=10, loc="lower center",
               bbox_to_anchor=(.5, .035), frameon=False, columnspacing=1.3)
    fig.text(.5, .012, "Gray points: individual 10 kb windows. Colored lines: site-opportunity-weighted means. Dashed line: nominal θ = 0.02.",
             ha="center", fontsize=9)
    fig.tight_layout(rect=[0, .17, 1, .88])
    for path in targets:
        fig.savefig(path, dpi=220, bbox_inches="tight")
    plt.close(fig)
    with summary_path.open("x", newline="") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(["class", "replicate", "recombination_cM_per_Mb", "windows",
                         "site_opportunities", "weighted_mean_pi"])
        writer.writerows(summary)
    fractions = [q["uncoalesced_fraction_before_recapitation"] for q in qc]
    print(f"Validated 10,000 windows; uncoalesced fraction before recapitation: {min(fractions):.4%}–{max(fractions):.4%}")
    print("Saved:", *targets, summary_path, sep="\n")
    for category in ["synonymous", "intergenic", "nonsynonymous"]:
        values = [r for r in summary if r[0] == category]
        rates = sorted(set(round(r[2], 7) for r in values))
        print(category, [(rate, round(float(np.mean([r[-1] for r in values if round(r[2], 7) == rate])), 6)) for rate in rates])


if __name__ == "__main__":
    main()
