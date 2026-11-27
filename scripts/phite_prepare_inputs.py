"""Build SINGER inputs, truth ARGs and per-SNP classes for the PhiTE analysis.

Like singer_prepare_inputs.py, for finished intergenic-1% SLiM replicates: sample
diploids, recapitate, add neutral mutations (0.25*mu in genes, mu outside genes)
and keep the SLiM selected mutations (0.75*mu in genes; mu at the selected
intergenic bases). Two differences:

  * every kept SNP is labelled syn, nonsyn, intergenic_neutral or
    intergenic_selected;
  * the truth ARG keeps one mutation per SNP (ancestral A, derived T, the true
    branch), so PhiTE can read true ages from it. Sites with more than one
    mutation, or hit by both a selected and a neutral mutation, are dropped
    everywhere and listed in the filter file.

Writes, per replicate (named repXX, coordinates 1-based):
  singer_input/repXX.vcf.gz      phased diploid VCF, REF = ancestral allele
  singer_input/repXX.hapmap      recombination map
  singer_input/repXX.filter.txt  dropped positions
  truth/repXX.trees              true ARG with the kept SNPs' mutations
  classes/repXX.classes.tsv      chrom, pos, class for every kept SNP

Usage: phite_prepare_inputs.py SUCCESS_DIR DESIGN_DIR OUT_DIR N_DIPLOIDS SEED
"""
import gzip
import sys
from pathlib import Path

import msprime
import numpy as np
import pyslim
import tskit

LENGTH = 10_000_000


def single_mutation_sites(ts):
    """Biallelic, segregating sites with exactly one mutation.

    Returns 0-based positions, mutation nodes, haplotype genotypes, and the
    positions of segregating sites dropped for recurrent/multiple mutations.
    """
    pos, node, rows, dropped = [], [], [], []
    for var in ts.variants():
        p = int(var.site.position)
        if p >= LENGTH - 1:  # SLiM's terminal sentinel base
            continue
        g = var.genotypes
        if var.has_missing_data:
            dropped.append(p)
            continue
        seg = 0 < np.count_nonzero(g) < g.size
        if len(var.site.mutations) != 1 or var.num_alleles != 2:
            if seg or var.num_alleles > 2:
                dropped.append(p)
            continue
        if seg:
            pos.append(p)
            node.append(var.site.mutations[0].node)
            rows.append((g > 0).astype(np.int8))
    return (np.array(pos, dtype=np.int64), np.array(node, dtype=np.int64),
            np.array(rows, dtype=np.int8).reshape(len(rows), ts.num_samples),
            np.array(dropped, dtype=np.int64))


def in_intervals(pos, bed):
    """True where 0-based pos lies in any half-open [start, end) row of bed."""
    starts, ends = bed[:, 0], bed[:, 1]
    i = np.searchsorted(starts, pos, side="right") - 1
    return (i >= 0) & (pos < ends[np.clip(i, 0, None)])


def truth_ts(ts, pos, node):
    """ts with one A>T mutation per kept SNP, every coordinate shifted by +1."""
    tables = ts.dump_tables()
    tables.sequence_length = ts.sequence_length + 1
    tables.edges.set_columns(
        left=tables.edges.left + 1, right=tables.edges.right + 1,
        parent=tables.edges.parent, child=tables.edges.child)
    tables.sites.clear()
    tables.mutations.clear()
    tables.migrations.clear()
    # SLiM's schemas require SLiM metadata; these are plain A>T mutations.
    tables.sites.metadata_schema = tskit.MetadataSchema(None)
    tables.mutations.metadata_schema = tskit.MetadataSchema(None)
    for p, n in zip(pos, node):
        site = tables.sites.add_row(position=float(p + 1), ancestral_state="A")
        tables.mutations.add_row(site=site, node=int(n), derived_state="T",
                                 time=tskit.UNKNOWN_TIME)
    tables.sort()
    return tables.tree_sequence()


def main():
    success, design, out, n_dip, seed = sys.argv[1:6]
    success, design, out = Path(success), Path(design), Path(out)
    n_dip, seed = int(n_dip), int(seed)
    for d in ("singer_input", "truth", "classes"):
        (out / d).mkdir(parents=True, exist_ok=False)
    genes = np.loadtxt(design / "genes.bed", dtype=np.int64, ndmin=2)[:, :2]
    genes = genes[np.argsort(genes[:, 0])]
    sel_ig = np.loadtxt(design / "selected_intergenic.bed", dtype=np.int64, ndmin=2)[:, :2]
    sel_ig = sel_ig[np.argsort(sel_ig[:, 0])]
    segments = np.loadtxt(design / "recombination.bed", ndmin=2)
    recomb = msprime.RateMap(position=np.r_[segments[:, 0], LENGTH], rate=segments[:, 2])
    mu = 1e-6

    breaks = np.unique(np.r_[0, genes.ravel(), LENGTH])
    mids = (breaks[:-1] + breaks[1:]) / 2
    coding = in_intervals(np.floor(mids).astype(np.int64), genes)
    neutral_rate = msprime.RateMap(position=breaks, rate=np.where(coding, 0.25 * mu, mu))

    paths = sorted(success.glob("replicate_*.trees"))
    assert len(paths) == 10, paths
    for path in paths:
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

        s_pos, s_node, s_g, s_drop = single_mutation_sites(ts)
        tables = ts.dump_tables()
        tables.sites.clear()
        tables.mutations.clear()
        neutral = msprime.sim_mutations(tables.tree_sequence(), rate=neutral_rate,
                                        model=msprime.BinaryMutationModel(),
                                        discrete_genome=True, random_seed=rseed + 2)
        n_pos, n_node, n_g, n_drop = single_mutation_sites(neutral)
        # Bases with any selected and any neutral mutation are multiallelic.
        s_all = np.array([int(s.position) for s in ts.sites()], dtype=np.int64)
        n_all = np.array([int(s.position) for s in neutral.sites()], dtype=np.int64)
        clash = np.intersect1d(s_all, n_all)
        ks, kn = ~np.isin(s_pos, clash), ~np.isin(n_pos, clash)
        s_cls = np.where(in_intervals(s_pos[ks], genes), "nonsyn", "intergenic_selected")
        bad = (s_cls == "intergenic_selected") & ~in_intervals(s_pos[ks], sel_ig)
        assert not bad.any(), f"{name}: selected mutation outside genes and selected bases"
        n_cls = np.where(in_intervals(n_pos[kn], genes), "syn", "intergenic_neutral")

        pos = np.r_[s_pos[ks], n_pos[kn]]
        node = np.r_[s_node[ks], n_node[kn]]
        geno = np.concatenate([s_g[ks], n_g[kn]])
        cls = np.r_[s_cls, n_cls]
        order = np.argsort(pos, kind="stable")
        pos, node, geno, cls = pos[order], node[order], geno[order], cls[order]
        assert np.all(np.diff(pos) > 0)
        # Neutral and selected mutations share one tree topology, so the
        # mutation nodes refer to the same node table.
        assert neutral.num_nodes == ts.num_nodes
        filtered = np.unique(np.r_[s_drop, n_drop, clash]).astype(np.int64)
        filtered = filtered[~np.isin(filtered, pos)]

        with gzip.open(out / "singer_input" / f"{name}.vcf.gz", "wt") as f:
            f.write("##fileformat=VCFv4.2\n")
            f.write(f"##contig=<ID={name},length={LENGTH}>\n")
            f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
            f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
                    + "\t".join(f"ind{i}" for i in range(n_dip)) + "\n")
            for p, g in zip(pos, geno):
                gt = "\t".join(f"{a}|{b}" for a, b in zip(g[0::2], g[1::2]))
                f.write(f"{name}\t{p + 1}\t.\tA\tT\t.\tPASS\t.\tGT\t{gt}\n")
        if filtered.size:
            np.savetxt(out / "singer_input" / f"{name}.filter.txt", filtered + 1, fmt="%d")
        with open(out / "singer_input" / f"{name}.hapmap", "w") as f:
            f.write("Chromosome\tPosition(bp)\tRate(cM/Mb)\tMap(cM)\n")
            cm = 0.0
            for s, e, r in segments:
                f.write(f"{name}\t{int(s) + 1}\t{r * 1e8:.10g}\t{cm:.10g}\n")
                cm += (e - s) * r * 100
            f.write(f"{name}\t{LENGTH + 1}\t0\t{cm:.10g}\n")
        truth = truth_ts(ts, pos, node)
        # The truth ARG must reproduce the VCF genotypes exactly.
        for v, g in zip(truth.variants(), geno):
            if not np.array_equal(v.genotypes, g):
                raise AssertionError(f"{name}: truth genotypes differ at {v.site.position}")
        truth.dump(out / "truth" / f"{name}.trees")
        with open(out / "classes" / f"{name}.classes.tsv", "w") as f:
            f.write("chrom\tpos\tclass\n")
            for p, c in zip(pos, cls):
                f.write(f"{name}\t{p + 1}\t{c}\n")
        counts = {c: int((cls == c).sum()) for c in
                  ("syn", "nonsyn", "intergenic_neutral", "intergenic_selected")}
        print(name, "samples", ts.num_samples, "sites", pos.size, "filtered", filtered.size,
              "trees", ts.num_trees, counts, flush=True)


if __name__ == "__main__":
    main()
