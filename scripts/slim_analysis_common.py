"""Shared analysis for the retained 10 Mb SLiM experiments."""
import csv
import numpy as np
LENGTH=10_000_000
WINDOW=10_000

def write_rows(path, rows, header=None):
    with path.open("x", newline="") as out:
        writer = csv.writer(out, delimiter="\t")
        if header:
            writer.writerow(header)
        writer.writerows(rows)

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
