"""Concatenate per-replicate ARGs into one genome-wide tree sequence for PhiTE.

Replicate k (0-based, in argument order) is shifted by k * (LENGTH + 1), so its
1-based positions p map to global k * (LENGTH + 1) + p. This is the 1-bp-gap
layout of PhiTE's maize "combined" ARGs. Sample nodes are shared: sample i of
every replicate becomes sample i of the output, so the output has the same
sample count as each input. Individuals and populations are dropped. The
chromosome table is written as top-level `chrom_offsets` metadata and checked
against the offsets file
(written by phite_build_genome_inputs.py), which must agree.

Usage: phite_combine_args.py OUT.tsz OFFSETS.txt REP_NAME=PATH [REP_NAME=PATH ...]
       (PATH is .tsz or .trees, each with sequence_length LENGTH + 1)
"""
import os
import sys
from pathlib import Path

import numpy as np
import tskit
import tszip

LENGTH = 10_000_000
SPAN = LENGTH + 1


def load(path):
    return tszip.load(path) if str(path).endswith(".tsz") else tskit.load(path)


def main():
    out, offsets_path = Path(sys.argv[1]), Path(sys.argv[2])
    reps = [arg.split("=", 1) for arg in sys.argv[3:]]
    assert not out.exists(), f"{out} exists"
    tables = None
    chrom_offsets = []
    expected = [line.split() for line in offsets_path.read_text().splitlines() if line.strip()]
    if [row[0] for row in expected] != [name for name, _ in reps]:
        raise ValueError(f"{offsets_path} chromosomes differ from the replicate names")
    for k, (name, path) in enumerate(reps):
        ts = load(path)
        if ts.sequence_length != SPAN:
            raise ValueError(f"{path}: sequence_length {ts.sequence_length} != {SPAN}")
        shift = k * SPAN
        chrom_offsets.append({"chrom": name, "offset": shift, "length": LENGTH})
        if expected[k][1:] != [str(shift), str(LENGTH)]:
            raise ValueError(f"{offsets_path} row {k} differs from offset {shift}")
        t = ts.tables
        samples = ts.samples()
        if tables is None:
            tables = tskit.TableCollection(sequence_length=SPAN * len(reps))
            tables.time_units = ts.time_units
            n_samples = samples.size
            for u in samples:
                tables.nodes.add_row(flags=tskit.NODE_IS_SAMPLE, time=t.nodes.time[u])
        if samples.size != n_samples or not np.array_equal(samples, np.arange(n_samples)):
            raise ValueError(f"{path}: samples must be nodes 0..{n_samples - 1}")
        if np.any(t.nodes.time[samples] != 0):
            raise ValueError(f"{path}: samples must be at time 0")
        # Map nodes: samples to shared samples, all others appended.
        node_map = np.full(t.nodes.num_rows, tskit.NULL, dtype=np.int32)
        node_map[samples] = np.arange(n_samples, dtype=np.int32)
        others = np.setdiff1d(np.arange(t.nodes.num_rows), samples)
        base = tables.nodes.num_rows
        tables.nodes.append_columns(
            flags=np.zeros(others.size, dtype=np.uint32),
            time=t.nodes.time[others])
        node_map[others] = base + np.arange(others.size, dtype=np.int32)

        tables.edges.append_columns(
            left=t.edges.left + shift, right=t.edges.right + shift,
            parent=node_map[t.edges.parent], child=node_map[t.edges.child])
        site_base, mut_base = tables.sites.num_rows, tables.mutations.num_rows
        tables.sites.append_columns(
            position=t.sites.position + shift,
            ancestral_state=t.sites.ancestral_state,
            ancestral_state_offset=t.sites.ancestral_state_offset)
        parent = t.mutations.parent.copy()
        parent[parent != tskit.NULL] += mut_base
        tables.mutations.append_columns(
            site=t.mutations.site + site_base, node=node_map[t.mutations.node],
            time=np.full(t.mutations.num_rows, tskit.UNKNOWN_TIME),
            derived_state=t.mutations.derived_state,
            derived_state_offset=t.mutations.derived_state_offset,
            parent=parent)
        print(name, path, "nodes", t.nodes.num_rows, "edges", t.edges.num_rows,
              "sites", t.sites.num_rows, flush=True)

    tables.metadata_schema = tskit.MetadataSchema.permissive_json()
    tables.metadata = {"chrom_offsets": chrom_offsets}
    tables.sort()
    tables.build_index()
    tables.compute_mutation_parents()
    combined = tables.tree_sequence()
    assert combined.num_samples == n_samples
    tmp = out.with_name(f".{out.name}.partial")
    tszip.compress(combined, tmp)
    os.replace(tmp, out)

    print("wrote", out, "sites", combined.num_sites, "trees", combined.num_trees, flush=True)


if __name__ == "__main__":
    main()
