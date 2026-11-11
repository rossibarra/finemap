#!/usr/bin/env python3
"""Run 200-gene paired broad-map / gene-hotspot SLiM experiments in a NEW output directory.

Requires SLiM 5, numpy, matplotlib, tskit, msprime and pyslim. Initialize and
activate the project's conda environment before invoking this script.
Coding sites use fractional synonymous/nonsynonymous opportunities (1:3),
not a nucleotide/codon model. Neutral mutations are overlaid after recapitation.
"""
import argparse
import concurrent.futures
import csv
import json
from pathlib import Path
import subprocess
import time

import numpy as np

LENGTH = 10_000_000
MB = 1_000_000
WINDOW = 10_000


def write_rows(path, rows, header=None):
    with path.open("x", newline="") as out:
        writer = csv.writer(out, delimiter="\t")
        if header:
            writer.writerow(header)
        writer.writerows(rows)


def setup(out, n, generations, replicates):
    mu = 0.02 / (4 * n)
    weights = np.array([1000, 100, 10, 1, .1, .1, 1, 10, 100, 1000])
    broad = weights / weights.mean() * mu
    # SLiM's coordinate 0 is not a recombination breakpoint. Match discrete
    # link totals exactly, including the first bin's one fewer available link.
    links = np.full(10, MB, dtype=int)
    links[0] -= 1
    broad *= mu * (LENGTH - 1) / np.dot(broad, links)
    total = np.dot(broad, links)
    hotspot_rate = .95 * total / (200 * 500)
    counts = {"broad": [20] * 10, "hotspots": [92, 8, 0, 0, 0, 0, 0, 0, 8, 92]}
    config = dict(gene_total=200, N=n, theta=.02, mu=mu, generations=generations,
                  replicates=replicates, length=LENGTH, window=WINDOW,
                  gamma_mean_s=-.01, gamma_shape=.2, dominance=.5,
                  synonymous_fraction=.25, sample_diploids=100,
                  hotspot_length=500, hotspot_rate=hotspot_rate,
                  hotspot_fraction=.95, broad_rates=broad.tolist(),
                  gene_counts=counts, total_cM=100 * total,
                  coordinate_convention="0-based half-open in BED and results",
                  model="fractional coding opportunities; WF census N used as nominal Ne",
                  seeds="SLiM: 172900 + scenario_index*10000 + replicate; overlays: seed+1000000")
    for scenario, per_bin in counts.items():
        folder = out / scenario
        folder.mkdir()
        genes = []
        segments = []
        for b, count in enumerate(per_bin):
            left, right = b * MB, (b + 1) * MB
            # Deterministic spacing; same geometry for every replicate.
            starts = (left + (np.arange(count) + .5) * MB / max(count, 1) - 2500).astype(int)
            genes.extend((int(s), int(s + 5000)) for s in starts)
            if scenario == "broad":
                segments.append((left, right, broad[b]))
            else:
                background = (broad[b] * links[b] - count * 500 * hotspot_rate) / (links[b] - count * 500)
                assert background >= 0
                cursor = left
                for s in starts:
                    segments.extend([(cursor, int(s - 500), background),
                                     (int(s - 500), int(s), hotspot_rate)])
                    cursor = int(s)
                segments.append((cursor, right, background))
        assert len(genes) == 200
        assert all(e - s == 5000 for s, e in genes)
        assert all(genes[i][1] <= genes[i+1][0] - 500 for i in range(len(genes) - 1))
        for b in range(10):
            mass = sum((min(e, (b+1)*MB) - max(s, b*MB, 1)) * r
                       for s, e, r in segments if min(e, (b+1)*MB) > max(s, b*MB, 1))
            assert np.isclose(mass, broad[b] * links[b], rtol=1e-12)
        write_rows(folder / "genes.bed", genes)
        write_rows(folder / "genes.slim.tsv", ((s, e - 1) for s, e in genes))
        write_rows(folder / "recombination.bed", segments)
        write_rows(folder / "recombination.slim.tsv", ((e - 1, r) for s, e, r in segments))
    with (out / "parameters.json").open("x") as f:
        json.dump(config, f, indent=2)
    return config


def analyze(tree_path, folder, config, seed):
    import msprime
    import pyslim
    import tskit

    ts = tskit.load(tree_path)
    genes = np.loadtxt(folder / "genes.bed", dtype=int, ndmin=2)
    segments = np.loadtxt(folder / "recombination.bed", ndmin=2)
    recombination = msprime.RateMap(position=np.r_[segments[:, 0], LENGTH], rate=segments[:, 2])
    alive = pyslim.individuals_alive_at(ts, 0)
    rng = np.random.default_rng(seed)
    chosen = rng.choice(alive, min(config["sample_diploids"], len(alive)), replace=False)
    nodes = np.concatenate([ts.individual(int(i)).nodes for i in chosen])
    ts = ts.simplify(nodes, keep_input_roots=True)
    uncoalesced = sum(t.span for t in ts.trees() if t.num_roots > 1) / LENGTH
    # One tick is exactly one generation in this WF model.
    tables = ts.dump_tables()
    tables.time_units = "generations"
    ts = tables.tree_sequence()
    ts = pyslim.recapitate(ts, ancestral_Ne=config["N"], recombination_rate=recombination,
                          random_seed=seed + 1)
    ts = ts.simplify()
    edges = np.arange(0, LENGTH + 1, WINDOW)
    coding = np.zeros(len(edges) - 1)
    for s, e in genes:
        coding += np.maximum(0, np.minimum(edges[1:], e) - np.maximum(edges[:-1], s))
    # The terminal sentinel base is excluded defensively.
    terminal = [s.id for s in ts.sites() if s.position >= LENGTH - 1]
    selected = ts.delete_sites(terminal)
    nonsyn = selected.diversity(windows=edges, span_normalise=False)
    tables = ts.dump_tables()
    tables.sites.clear()
    tables.mutations.clear()
    ancestry = tables.tree_sequence()
    positions = np.unique(np.r_[0, genes.ravel(), LENGTH])
    midpoints = (positions[:-1] + positions[1:]) / 2
    is_coding = np.zeros(len(midpoints), dtype=bool)
    for s, e in genes:
        is_coding |= (midpoints >= s) & (midpoints < e)
    # Separate overlays; each is normalized by its own opportunity count.
    numerators = []
    for offset, rates in enumerate([np.where(is_coding, .25 * config["mu"], 0),
                                    np.where(is_coding, 0, config["mu"])], 2):
        neutral = msprime.sim_mutations(ancestry,
                    rate=msprime.RateMap(position=positions, rate=rates),
                    model=msprime.JC69(), random_seed=seed + offset,
                    discrete_genome=True)
        numerators.append(neutral.diversity(windows=edges, span_normalise=False))
    rates = np.zeros(len(edges) - 1)
    for s, e, r in segments:
        rates += np.maximum(0, np.minimum(edges[1:], e) - np.maximum(edges[:-1], max(s, 1))) * r
    links = np.diff(edges).astype(float)
    links[0] -= 1
    rates /= links
    denominators = [coding * .25, WINDOW - coding, coding * .75]
    values = [np.divide(a, b, out=np.full_like(a, np.nan), where=b > 0)
              for a, b in zip(numerators + [nonsyn], denominators)]
    return edges, rates, denominators, values, uncoalesced


def run_one(task):
    out, scenario, replicate, config = task
    folder = out / scenario
    seed = 172900 + (scenario == "hotspots") * 10000 + replicate
    stem = folder / f"replicate_{replicate:02d}"
    tree = stem.with_suffix(".trees")
    command = ["slim", "-s", str(seed)]
    definitions = dict(N=config["N"], MU=config["mu"], GENERATIONS=config["generations"],
                       GENES=str(folder / "genes.slim.tsv"),
                       MAP=str(folder / "recombination.slim.tsv"), OUT=str(tree))
    for key, value in definitions.items():
        command += ["-d", f"{key}={json.dumps(value)}"]
    command.append(str(Path(__file__).with_name("slim_gene_recombination.slim")))
    start = time.monotonic()
    with stem.with_suffix(".log").open("x") as log:
        subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
    edges, rates, denominators, values, uncoalesced = analyze(tree, folder, config, seed + 1000000)
    rows = [(scenario, replicate, int(edges[i]), int(edges[i+1]), rates[i],
             denominators[0][i], denominators[1][i], denominators[2][i],
             values[0][i], values[1][i], values[2][i]) for i in range(len(rates))]
    write_rows(stem.with_suffix(".tsv"), rows,
               ["scenario", "replicate", "start", "end", "recombination_rate",
                "synonymous_opportunities", "intergenic_opportunities", "nonsynonymous_opportunities",
                "pi_synonymous", "pi_intergenic", "pi_nonsynonymous"])
    with stem.with_suffix(".qc.json").open("x") as f:
        json.dump(dict(seconds=time.monotonic()-start, seed=seed,
                       uncoalesced_fraction_before_recapitation=uncoalesced), f, indent=2)
    print(f"Completed {scenario} replicate {replicate}: {time.monotonic()-start:.1f}s; "
          f"uncoalesced before recapitation={uncoalesced:.4f}", flush=True)
    return rows


def plot(out, rows):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(2, 3, figsize=(13, 8), sharex=True, sharey="col")
    classes = ["Synonymous", "Intergenic", "Nonsynonymous"]
    for row, scenario in enumerate(["broad", "hotspots"]):
        data = np.asarray([r[4:] for r in rows if r[0] == scenario], dtype=float)
        for col, label in enumerate(classes):
            ax = axes[row, col]
            x, y = data[:, 0] * 1e8, data[:, 4+col]
            valid = np.isfinite(y)
            ax.scatter(x[valid], y[valid], s=5, alpha=.12, rasterized=True)
            # Each black point summarizes one replicate at one rate. Rounding
            # groups floating-point equivalents, not biologically distinct rates.
            subset = [r for r in rows if r[0] == scenario]
            replicate_ids = np.array([r[1] for r in subset])
            rate_keys = np.round(np.log10(x), 8)
            for replicate in np.unique(replicate_ids):
                for key in np.unique(rate_keys[valid]):
                    take = valid & (replicate_ids == replicate) & (rate_keys == key)
                    if np.any(take):
                        opportunity = data[take, 1+col]
                        ax.scatter(np.mean(x[take]), np.average(y[take], weights=opportunity),
                                   color="black", marker="_", s=35, alpha=.7)
            ax.set_xscale("log")
            ax.set_title(f"{'Broad map' if row == 0 else 'Gene hotspots'}: {label}")
            ax.set_ylabel("π per class opportunity")
            ax.set_xlabel("10 kb mean recombination (cM/Mb)")
            ax.grid(alpha=.15)
    fig.suptitle("10 Mb chromosome • 200 genes • gamma deleterious effects • 10 kb windows\n"
                 "Colored points: windows; black ticks: opportunity-weighted replicate means at each rate")
    fig.tight_layout()
    fig.savefig(out / "diversity_vs_recombination.png", dpi=200)
    fig.savefig(out / "diversity_vs_recombination.pdf")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--population", type=int, default=5000)
    parser.add_argument("--generations", type=int, default=50000)
    parser.add_argument("--replicates", type=int, default=10)
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    config = setup(out, args.population, args.generations, args.replicates)
    tasks = [(out, s, r, config) for s in ["broad", "hotspots"] for r in range(1, args.replicates+1)]
    rows = []
    with concurrent.futures.ProcessPoolExecutor(max_workers=args.jobs) as executor:
        for result in executor.map(run_one, tasks):
            rows.extend(result)
    write_rows(out / "all_windows.tsv", rows,
               ["scenario", "replicate", "start", "end", "recombination_rate",
                "synonymous_opportunities", "intergenic_opportunities", "nonsynonymous_opportunities",
                "pi_synonymous", "pi_intergenic", "pi_nonsynonymous"])
    plot(out, rows)


if __name__ == "__main__":
    main()
