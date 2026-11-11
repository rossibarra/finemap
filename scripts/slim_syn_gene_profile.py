#!/usr/bin/env python3
"""Synonymous diversity in 100 bp bins along each gene, by distance from the TSS.

Reproduces the neutral overlay of slim_analysis_common.analyze exactly (same
sample, recapitation and synonymous mutations, seeded from the task seed), then
tallies synonymous pi in 100 bp bins from each gene's 5' end. Each row also
records how many genes share that gene's 1 Mb bin, so profiles can be split
by gene density. Works for any design whose tasks.json lists task_id,
condition, replicate and seed (e.g. slim_mimulus.py, density10).

  python scripts/slim_syn_gene_profile.py --design DESIGN --trees success/factorial \
      --out OUTDIR --task ID
"""
import argparse
import csv
import gzip
import json
from pathlib import Path
import numpy as np
import msprime
import pyslim
import tskit

L = 10_000_000
BIN = 100


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--design", type=Path, required=True, help="folder with tasks.json and condition folders")
    p.add_argument("--trees", type=Path, required=True, help="folder holding CONDITION/replicate_XX.trees")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--task", type=int, required=True)
    a = p.parse_args()
    task = json.loads((a.design / "tasks.json").read_text())[a.task]
    assert task["task_id"] == a.task
    condition, rep = task["condition"], task["replicate"]
    seed = task["seed"] + 1_000_000          # analysis seed used by the runner
    folder = a.design / condition
    config = json.loads((folder / "parameters.json").read_text())
    genes = np.loadtxt(folder / "genes.bed", dtype=int, ndmin=2)
    segments = np.loadtxt(folder / "recombination.bed", ndmin=2)
    assert all((e - s) % BIN == 0 for s, e in genes)

    # Same steps and seeds as slim_analysis_common.analyze.
    ts = tskit.load(a.trees / condition / f"replicate_{rep:02d}.trees")
    recombination = msprime.RateMap(position=np.r_[segments[:, 0], L], rate=segments[:, 2])
    alive = pyslim.individuals_alive_at(ts, 0)
    chosen = np.random.default_rng(seed).choice(alive, min(config["sample_diploids"], len(alive)), replace=False)
    nodes = np.concatenate([ts.individual(int(i)).nodes for i in chosen])
    ts = ts.simplify(nodes, keep_input_roots=True)
    tables = ts.dump_tables(); tables.time_units = "generations"; ts = tables.tree_sequence()
    ts = pyslim.recapitate(ts, ancestral_Ne=config["N"], recombination_rate=recombination,
                           random_seed=seed + 1).simplify()
    tables = ts.dump_tables(); tables.sites.clear(); tables.mutations.clear()
    ancestry = tables.tree_sequence()
    positions = np.unique(np.r_[0, genes.ravel(), L])
    midpoints = (positions[:-1] + positions[1:]) / 2
    coding = np.zeros(len(midpoints), dtype=bool)
    for s, e in genes:
        coding |= (midpoints >= s) & (midpoints < e)
    neutral = msprime.sim_mutations(ancestry, rate=msprime.RateMap(position=positions,
                                    rate=np.where(coding, .25 * config["mu"], 0)),
                                    model=msprime.JC69(), random_seed=seed + 2, discrete_genome=True)

    edges = np.unique(np.r_[0, L, np.concatenate([np.arange(s, e + 1, BIN) for s, e in genes])])
    counts = neutral.diversity(windows=edges, span_normalise=False)
    per_mb = np.bincount(genes[:, 0] // 1_000_000, minlength=10)
    rows = []
    for g, (s, e) in enumerate(genes):
        idx = np.searchsorted(edges, np.arange(s, e, BIN))
        assert np.all(edges[idx + 1] - edges[idx] == BIN)
        pi = counts[idx] / (.25 * BIN)          # per synonymous opportunity
        rows += [(condition, rep, g + 1, int(s), int(per_mb[s // 1_000_000]), j * BIN, (j + 1) * BIN, float(v))
                 for j, v in enumerate(pi)]
    out = a.out / condition
    out.mkdir(parents=True, exist_ok=True)
    with gzip.open(out / f"replicate_{rep:02d}_syn_gene_profile.tsv.gz", "xt") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["condition", "replicate", "gene", "gene_start", "genes_in_Mb",
                    "distance_start", "distance_end", "pi_synonymous"])
        w.writerows(rows)
    print(f"Completed {condition} replicate {rep}; mean synonymous pi={np.mean([r[-1] for r in rows]):.6f}",
          flush=True)


if __name__ == "__main__":
    main()
