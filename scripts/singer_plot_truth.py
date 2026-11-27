"""Plot SINGER vs true pair coalescence (output of singer_compare_truth.py).

Usage: singer_plot_truth.py COMPARISON_DIR OUT_DIR
Writes pair_coal_rates.png, pair_coal_ratio.png, windowed_tmrca.png,
windowed_tmrca_scatter.png and summary.tsv.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

cmp_dir, out = Path(sys.argv[1]), Path(sys.argv[2])
out.mkdir(parents=True, exist_ok=True)
TRUTH, SINGER, BAND = "#0b0b0b", "#2a78d6", "#9ec5f4"
plt.rcParams.update({"axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": "#52514e", "axes.labelcolor": "#0b0b0b",
                     "xtick.color": "#52514e", "ytick.color": "#52514e",
                     "axes.grid": True, "grid.color": "#e6e5e0", "grid.linewidth": 0.6,
                     "font.size": 9, "figure.facecolor": "#fcfcfb", "axes.facecolor": "#fcfcfb"})
RUNS = {"paircoal_bp": "paircoal-reweight: false", "paircoal_reweight": "paircoal-reweight: true"}

g = pd.read_csv(cmp_dir / "global_pair_coalescence.tsv", sep="\t")
g["mid"] = np.sqrt(g.bin_lower * g.bin_upper)
truth = g[g.source == "truth"].set_index(["run", "replicate", "bin_lower"])
sing = g[g.source == "singer"]
post = sing.groupby(["run", "replicate", "bin_lower"]).agg(
    mid=("mid", "first"), rate=("rate", "mean"),
    lo=("rate", lambda x: np.quantile(x, 0.05)), hi=("rate", lambda x: np.quantile(x, 0.95)),
    pdf=("pdf", "mean"))
post["truth_rate"] = truth.rate
post["truth_pdf"] = truth.pdf
post = post.reset_index()
post["ratio"] = post.rate / post.truth_rate

# 1. rates: one panel per run, all replicates overlaid
fig, axes = plt.subplots(1, 2, figsize=(9, 3.6), sharey=True)
for ax, (run, title) in zip(axes, RUNS.items()):
    for rep, d in post[post.run == run].groupby("replicate"):
        ax.fill_between(d.mid, d.lo, d.hi, color=BAND, alpha=0.35, lw=0)
        ax.plot(d.mid, d.rate, color=SINGER, lw=1.2, alpha=0.8)
        ax.plot(d.mid, d.truth_rate, color=TRUTH, lw=1.2, alpha=0.8)
    ax.set(xscale="log", yscale="log", title=title, xlabel="generations ago")
axes[0].set_ylabel("pair coalescence rate")
axes[1].plot([], [], color=TRUTH, label="true ARG")
axes[1].plot([], [], color=SINGER, label="SINGER (mean, 90% band over draws 50-99)")
axes[1].legend(frameon=False, loc="lower left")
fig.suptitle("Pair coalescence rates, 10 replicates (strong selection, Mimulus map)", x=0.02, ha="left")
fig.tight_layout()
fig.savefig(out / "pair_coal_rates.png", dpi=200)

# 2. ratio SINGER / truth
fig, axes = plt.subplots(1, 2, figsize=(9, 3.4), sharey=True)
for ax, (run, title) in zip(axes, RUNS.items()):
    d = post[post.run == run]
    for rep, r in d.groupby("replicate"):
        ax.plot(r.mid, r.ratio, color=SINGER, lw=0.8, alpha=0.45)
    m = d.groupby("mid").ratio.mean()
    ax.plot(m.index, m.values, color=SINGER, lw=2, label="mean over replicates")
    ax.axhline(1, color=TRUTH, lw=1)
    ax.set(xscale="log", yscale="log", title=title, xlabel="generations ago")
axes[0].set_ylabel("SINGER rate / true rate")
axes[0].legend(frameon=False)
fig.tight_layout()
fig.savefig(out / "pair_coal_ratio.png", dpi=200)

# 3. windowed TMRCA along the chromosome, one figure per run
w_all = pd.read_csv(cmp_dir / "windowed_tmrca.tsv", sep="\t")
w_all = w_all[(w_all.covered_fraction > 0.5) & w_all.truth.notna() & w_all.singer_mean.notna()]
w_all["mb"] = (w_all.window_start + w_all.window_end) / 2e6
rows = []
for run, title in RUNS.items():
    w = w_all[w_all.run == run]
    reps = sorted(w.replicate.unique())
    fig, axes = plt.subplots(len(reps), 1, figsize=(9, 1.25 * len(reps)), sharex=True, sharey=True)
    for ax, rep in zip(np.atleast_1d(axes), reps):
        d = w[w.replicate == rep]
        ax.fill_between(d.mb, d.singer_mean - 2 * d.singer_sd, d.singer_mean + 2 * d.singer_sd,
                        color=BAND, alpha=0.5, lw=0)
        ax.plot(d.mb, d.singer_mean, color=SINGER, lw=1)
        ax.plot(d.mb, d.truth, color=TRUTH, lw=1)
        r = np.corrcoef(d.truth, d.singer_mean)[0, 1]
        ax.text(0.995, 0.05, f"{rep}  r = {r:.2f}", transform=ax.transAxes, ha="right", fontsize=8)
        rows.append(dict(run=run, replicate=rep, r=r, mean_truth=d.truth.mean(),
                         mean_singer=d.singer_mean.mean(),
                         bias=(d.singer_mean / d.truth).mean() - 1,
                         cover_2sd=np.mean(np.abs(d.singer_mean - d.truth) <= 2 * d.singer_sd)))
    np.atleast_1d(axes)[-1].set_xlabel("position (Mb)")
    fig.supylabel("mean pairwise TMRCA (gen), 100 kb windows")
    fig.suptitle(title + (" (bases weighted by recombination rate)" if "reweight" in run else
                          " (bases weighted equally)"), x=0.02, ha="left", fontsize=10)
    fig.legend(handles=[plt.Line2D([], [], color=TRUTH, label="true ARG"),
                        plt.Line2D([], [], color=SINGER, label="SINGER posterior mean ± 2 sd")],
               frameon=False, loc="upper right", ncol=2)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(out / f"windowed_tmrca_{run}.png", dpi=200)

# 4. scatter, all windows, one panel per run
fig, axes = plt.subplots(1, 2, figsize=(8, 4))
for ax, (run, title) in zip(axes, RUNS.items()):
    w = w_all[w_all.run == run]
    ax.scatter(w.truth, w.singer_mean, s=8, color=SINGER, alpha=0.5, lw=0)
    lim = [min(w.truth.min(), w.singer_mean.min()) * 0.95,
           max(w.truth.max(), w.singer_mean.max()) * 1.05]
    ax.plot(lim, lim, color=TRUTH, lw=1)
    ax.set(xlim=lim, ylim=lim, xlabel="true TMRCA (gen)", ylabel="SINGER posterior mean TMRCA (gen)")
    ax.set_title(f"{title}\nr = {np.corrcoef(w.truth, w.singer_mean)[0, 1]:.2f}", fontsize=9)
fig.tight_layout()
fig.savefig(out / "windowed_tmrca_scatter.png", dpi=200)

summary = pd.DataFrame(rows)
summary.to_csv(out / "summary.tsv", sep="\t", index=False, float_format="%.4g")
post.to_csv(out / "rates_posterior_summary.tsv", sep="\t", index=False, float_format="%.5g")
print(summary.groupby("run")[["r", "bias", "cover_2sd"]].mean().to_string(float_format="%.3f"))

# 5. observed vs expected diversity (identical ARGs, so one figure serves both runs)
ts_file = cmp_dir / "tree_stats_diversity.tsv"
if ts_file.exists():
    t = pd.read_csv(ts_file, sep="\t")
    t["mb"] = (t.window_start + t.window_end) / 2e6
    agg = t.groupby(["replicate", "window_start", "mb"]).agg(
        observed=("observed", "mean"), expected=("expected", "mean"),
        lo=("expected", lambda x: np.quantile(x, 0.05)),
        hi=("expected", lambda x: np.quantile(x, 0.95))).reset_index()
    agg = agg.dropna()
    reps = sorted(agg.replicate.unique())
    fig, axes = plt.subplots(len(reps), 1, figsize=(9, 1.25 * len(reps)), sharex=True, sharey=True)
    for ax, rep in zip(np.atleast_1d(axes), reps):
        d = agg[agg.replicate == rep]
        ax.fill_between(d.mb, d.lo, d.hi, color=BAND, alpha=0.5, lw=0)
        ax.plot(d.mb, d.expected, color=SINGER, lw=1)
        ax.plot(d.mb, d.observed, color=TRUTH, lw=1)
        ax.text(0.995, 0.05, rep, transform=ax.transAxes, ha="right", fontsize=8)
    np.atleast_1d(axes)[-1].set_xlabel("position (Mb)")
    win_kb = int((t.window_end - t.window_start).median() / 1000)
    fig.supylabel(f"π per bp, {win_kb} kb windows")
    fig.suptitle("Observed π (data) vs expected π (mutations simulated on SINGER ARGs)",
                 x=0.02, ha="left", fontsize=10)
    fig.legend(handles=[plt.Line2D([], [], color=TRUTH, label="observed"),
                        plt.Line2D([], [], color=SINGER, label="expected, mean and 90% over draws 50-99")],
               frameon=False, loc="upper right", ncol=2)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(out / "pi_observed_expected.png", dpi=200)

    fig, ax = plt.subplots(figsize=(4.2, 4))
    ax.scatter(agg.observed, agg.expected, s=6, color=SINGER, alpha=0.4, lw=0)
    lim = [min(agg.observed.min(), agg.expected.min()) * 0.95,
           max(agg.observed.max(), agg.expected.max()) * 1.05]
    ax.plot(lim, lim, color=TRUTH, lw=1)
    ax.set(xlim=lim, ylim=lim, xlabel="observed π", ylabel="expected π (posterior mean)")
    ax.set_title(f"{win_kb} kb windows, 10 replicates (r = "
                 f"{np.corrcoef(agg.observed, agg.expected)[0, 1]:.2f})", fontsize=9)
    fig.tight_layout()
    fig.savefig(out / "pi_observed_expected_scatter.png", dpi=200)
    agg["ratio"] = agg.expected / agg.observed
    print("expected/observed pi:", agg.ratio.mean().round(3),
          "| by arm (0-1, 9-10 Mb):", agg[(agg.mb < 1) | (agg.mb > 9)].ratio.mean().round(3),
          "| centre (4-6 Mb):", agg[(agg.mb > 4) & (agg.mb < 6)].ratio.mean().round(3))
