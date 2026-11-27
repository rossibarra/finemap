"""Build SINGER inputs and matching truth ARGs from finished SLiM replicates.

For each replicate: sample diploids, recapitate, and add neutral mutations
(synonymous 0.25*mu in genes, mu outside genes). Then keep the SLiM
deleterious mutations (0.75*mu in genes), so the total rate is mu everywhere.
Writes, per replicate (named repXX):
  input/repXX.vcf.gz    phased diploid VCF; REF is the ancestral allele
  input/repXX.hapmap    recombination map; 1-based, ends past the last base
  truth/repXX.trees     true ARG for the same samples, shifted by +1 so its
                        coordinates match the pipeline's tree sequences

Usage: singer_prepare_inputs.py SUCCESS_DIR DESIGN_DIR OUT_DIR N_DIPLOIDS SEED
"""
import gzip
import sys
from pathlib import Path

import msprime
import numpy as np
import pyslim
import tskit

LENGTH = 10_000_000


def shift_one(ts):
    """Add one to every coordinate, matching the pipeline's 1-based outputs."""
    tables = ts.dump_tables()
    tables.sequence_length = ts.sequence_length + 1
    tables.edges.set_columns(
        left=tables.edges.left + 1, right=tables.edges.right + 1,
        parent=tables.edges.parent, child=tables.edges.child)
    tables.sites.clear()
    tables.mutations.clear()
    tables.migrations.clear()
    tables.sort()
    return tables.tree_sequence()


def biallelic_genotypes(ts):
    """Return positions (0-based), and haplotype genotypes for biallelic sites."""
    positions, rows, dropped = [], [], []
    for var in ts.variants():
        pos = int(var.site.position)
        if pos >= LENGTH - 1:  # SLiM's terminal sentinel base
            continue
        if var.num_alleles != 2 or var.has_missing_data:
            dropped.append(pos)
            continue
        g = var.genotypes
        if 0 < g.sum() < g.size:
            positions.append(pos)
            rows.append(g.astype(np.int8))
    return np.array(positions, dtype=np.int64), np.array(rows), dropped


def main():
    success, design, out, n_dip, seed = sys.argv[1:6]
    success, design, out = Path(success), Path(design), Path(out)
    n_dip, seed = int(n_dip), int(seed)
    (out / "input").mkdir(parents=True, exist_ok=True)
    (out / "truth").mkdir(parents=True, exist_ok=True)
    genes = np.loadtxt(design / "genes.bed", dtype=int, ndmin=2)
    segments = np.loadtxt(design / "recombination.bed", ndmin=2)
    recomb = msprime.RateMap(position=np.r_[segments[:, 0], LENGTH], rate=segments[:, 2])
    mu = 1e-6

    breaks = np.unique(np.r_[0, genes.ravel(), LENGTH])
    mids = (breaks[:-1] + breaks[1:]) / 2
    coding = np.zeros(mids.size, dtype=bool)
    for s, e in genes:
        coding |= (mids >= s) & (mids < e)
    neutral_rate = msprime.RateMap(position=breaks, rate=np.where(coding, 0.25 * mu, mu))

    for path in sorted(success.glob("replicate_*.trees")):
        rep = int(path.stem.split("_")[1])
        name = f"rep{rep:02d}"
        rseed = seed + rep * 100
        ts = tskit.load(path)
        alive = pyslim.individuals_alive_at(ts, 0)
        chosen = np.random.default_rng(rseed).choice(alive, n_dip, replace=False)
        nodes = np.concatenate([ts.individual(int(i)).nodes for i in chosen])
        ts = ts.simplify(nodes, keep_input_roots=True)
        tables = ts.dump_tables()
        tables.time_units = "generations"
        ts = pyslim.recapitate(tables.tree_sequence(), ancestral_Ne=5000,
                               recombination_rate=recomb, random_seed=rseed + 1)
        ts = ts.simplify()
        assert ts.num_samples == 2 * n_dip and max(t.num_roots for t in ts.trees()) == 1

        sel_pos, sel_g, sel_drop = biallelic_genotypes(ts)
        tables = ts.dump_tables()
        tables.sites.clear()
        tables.mutations.clear()
        neutral = msprime.sim_mutations(tables.tree_sequence(), rate=neutral_rate,
                                        model=msprime.BinaryMutationModel(),
                                        discrete_genome=True, random_seed=rseed + 2)
        neu_pos, neu_g, neu_drop = biallelic_genotypes(neutral)
        # A base hit by both a selected and a neutral mutation is multiallelic.
        clash = np.intersect1d(sel_pos, neu_pos)
        keep_s, keep_n = ~np.isin(sel_pos, clash), ~np.isin(neu_pos, clash)
        pos = np.r_[sel_pos[keep_s], neu_pos[keep_n]]
        geno = np.concatenate([sel_g[keep_s], neu_g[keep_n]])
        order = np.argsort(pos, kind="stable")
        pos, geno = pos[order], geno[order]
        filtered = np.unique(np.r_[sel_drop, neu_drop, clash]).astype(np.int64)

        with gzip.open(out / "input" / f"{name}.vcf.gz", "wt") as f:
            f.write("##fileformat=VCFv4.2\n")
            f.write(f"##contig=<ID={name},length={LENGTH}>\n")
            f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
            f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
                    + "\t".join(f"ind{i}" for i in range(n_dip)) + "\n")
            for p, g in zip(pos, geno):
                gt = "\t".join(f"{a}|{b}" for a, b in zip(g[0::2], g[1::2]))
                f.write(f"{name}\t{p + 1}\t.\tA\tT\t.\tPASS\t.\tGT\t{gt}\n")
        if filtered.size:
            np.savetxt(out / "input" / f"{name}.filter.txt", filtered + 1, fmt="%d")
        with open(out / "input" / f"{name}.hapmap", "w") as f:
            f.write("Chromosome\tPosition(bp)\tRate(cM/Mb)\tMap(cM)\n")
            cm = 0.0
            for s, e, r in segments:
                f.write(f"{name}\t{int(s) + 1}\t{r * 1e8:.10g}\t{cm:.10g}\n")
                cm += (e - s) * r * 100
            f.write(f"{name}\t{LENGTH + 1}\t0\t{cm:.10g}\n")
        shift_one(ts).dump(out / "truth" / f"{name}.trees")
        print(name, "samples", ts.num_samples, "sites", pos.size,
              "filtered", filtered.size, "trees", ts.num_trees, flush=True)


if __name__ == "__main__":
    main()
