"""Compare SINGER pair coalescence times with the true SLiM ARGs.

Usage: singer_compare_truth.py PIPELINE_DIR TRUTH_DIR OUT_DIR RUN_LABEL=RESULTS_DIR ...

Each RUN_LABEL=RESULTS_DIR is a singer-snakemake output folder; its
config.yaml-derived settings are given by the label suffix (`reweight` in the
label means paircoal-reweight was true). For every replicate the truth is put
through the same masking (and recombination reweighting, if used) and time grid
as the pipeline's coalescence_rates step, so the two are directly comparable.

Writes OUT_DIR/global_pair_coalescence.tsv (truth and per-MCMC-sample pdf and
rates by time bin) and OUT_DIR/windowed_tmrca.tsv (mean pairwise TMRCA in
100 kb windows: truth and posterior mean over post-burnin samples).
"""
import os
import pickle
import sys
from pathlib import Path

import msprime
import numpy as np
import tskit
import tszip
import yaml

pipeline, truth_dir, out = map(Path, sys.argv[1:4])
runs = dict(arg.split("=", 1) for arg in sys.argv[4:])
sys.path.insert(0, str(pipeline / "workflow" / "scripts"))
from validation.utils import (extract_accessible_ratemap, multiply_ratemaps,  # noqa: E402
                              transform_coordinates)

cfg = yaml.safe_load(open(pipeline / "config" / "singer_base.yaml"))
log_min, log_max, n_int = cfg["stats-time-grid"]
grid = np.r_[0, np.logspace(log_min, log_max, n_int + 1), np.inf]
burnin = int(float(cfg["singer-mcmc-burnin"]) * cfg["singer-mcmc-samples"])
draws = os.environ.get("SINGER_DRAWS", "").split()  # e.g. "99"; empty = all post-burnin
samples = [int(x) for x in draws] if draws else list(range(burnin, cfg["singer-mcmc-samples"]))
WINDOW = 100_000
out.mkdir(parents=True, exist_ok=True)


def access_map(inaccessible, recomb, coverage, reweight):
    acc = msprime.RateMap(position=inaccessible.position, rate=1 - inaccessible.rate)
    acc = multiply_ratemaps(acc, coverage)
    return multiply_ratemaps(acc, recomb) if reweight else acc


def global_pdf(ts, acc):
    ts = transform_coordinates(ts, acc)
    pdf = ts.pair_coalescence_counts(time_windows=grid, pair_normalise=True)
    rates = ts.pair_coalescence_rates(time_windows=grid)
    return pdf[1:-1], rates[1:-1]


def windowed_tmrca(ts, acc, edges):
    """Mean pairwise TMRCA per window, each base weighted by `acc` (masked = 0).

    Branch-mode diversity is the mean pairwise branch length, i.e. 2 * TMRCA.
    Windows with zero total weight are NaN.
    """
    ts = transform_coordinates(ts, acc)
    m = acc.get_cumulative_mass(edges)
    m[-1] = ts.sequence_length
    u, inv = np.unique(m, return_inverse=True)
    vals = ts.diversity(mode="branch", windows=u, span_normalise=True) / 2
    out = np.full(len(edges) - 1, np.nan)
    ok = m[1:] > m[:-1]
    out[ok] = vals[inv[:-1][ok]]
    return out


def pad(ts, length):
    """Extend the sequence (no edges in the tail) to the pipeline's length."""
    if ts.sequence_length == length:
        return ts
    tables = ts.dump_tables()
    tables.sequence_length = length
    return tables.tree_sequence()


gfile = open(out / "global_pair_coalescence.tsv", "w")
gfile.write("run\treplicate\tsource\tmcmc_sample\tbin_lower\tbin_upper\tpdf\trate\n")
wfile = open(out / "windowed_tmrca.tsv", "w")
wfile.write("run\treplicate\twindow_start\twindow_end\tcovered_fraction\tweight\t"
            "truth\tsinger_mean\tsinger_sd\n")

only = os.environ.get("SINGER_REPS", "").split()  # e.g. "rep02 rep03"; empty = all
for truth_path in sorted(truth_dir.glob("rep*.trees")):
    rep = truth_path.stem
    if only and rep not in only:
        continue
    truth = tskit.load(truth_path)
    first_res = Path(next(iter(runs.values()))) / rep
    first = tszip.decompress(first_res / "trees" / f"{rep}.{samples[0]}.tsz")
    coverage = extract_accessible_ratemap(first)  # intervals SINGER inferred
    edges = np.r_[np.arange(0, first.sequence_length, WINDOW), first.sequence_length]
    maps = {}
    for label, res in runs.items():
        res = Path(res) / rep
        inacc = pickle.load(open(res / f"{rep}.inaccessible.p", "rb"))
        recomb = pickle.load(open(res / f"{rep}.recomb_rate.p", "rb"))
        truth = pad(truth, inacc.sequence_length)  # pipeline adds one trailing base
        maps[label] = access_map(inacc, recomb, coverage, "reweight" in label)
        unweighted = access_map(inacc, recomb, coverage, False)
        for k in samples:  # the pipeline's own per-sample output
            st = pickle.load(open(res / "stats" / f"{rep}.{k}.coalrate.p", "rb"))
            for lo, hi, p, r in zip(grid[1:-2], grid[2:-1], st["pdf"], st["rates"]):
                gfile.write(f"{label}\t{rep}\tsinger\t{k}\t{lo:g}\t{hi:g}\t{p:.6g}\t{r:.6g}\n")
        pdf, rates = global_pdf(truth, maps[label])
        for lo, hi, p, r in zip(grid[1:-2], grid[2:-1], pdf, rates):
            gfile.write(f"{label}\t{rep}\ttruth\tNA\t{lo:g}\t{hi:g}\t{p:.6g}\t{r:.6g}\n")
    covered = np.diff(unweighted.get_cumulative_mass(edges)) / np.diff(edges)
    # the ARGs are identical across runs: decompress each draw once
    tm = {label: [] for label in runs}
    for k in samples:
        inferred = first if k == samples[0] else tszip.decompress(first_res / "trees" / f"{rep}.{k}.tsz")
        for label, acc in maps.items():
            tm[label].append(windowed_tmrca(inferred, acc, edges))
    for label, acc in maps.items():
        weight = np.diff(acc.get_cumulative_mass(edges))
        t = windowed_tmrca(truth, acc, edges)
        x = np.array(tm[label])
        for a, b, c, w, tv, mv, sv in zip(edges[:-1], edges[1:], covered, weight, t,
                                          x.mean(0), x.std(0)):
            wfile.write(f"{label}\t{rep}\t{a:.0f}\t{b:.0f}\t{c:.4f}\t{w:.6g}\t"
                        f"{tv:.6g}\t{mv:.6g}\t{sv:.6g}\n")
    print(rep, "done", flush=True)
gfile.close()
wfile.close()
