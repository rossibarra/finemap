#!/usr/bin/env python3
"""Mimulus recombination model on the density10 gene layout.

Crossover rate around every gene follows per-bp enrichment over background
estimated from Mimulus crossover positions (genome_feature_distance.tsv):
absolute-distance bins up to 3 kb upstream of the TSS and downstream of the
TES, and ten scaled deciles across the gene body (a meta-gene). Beyond 3 kb
the rate is background. Within each 1 Mb bin the background level is solved so
the bin's genetic length matches the density10 broad map; genes, DFEs and
per-Mb cM are identical to density10, so its *_broad runs are the controls.
Six conditions x 10 replicates: {weak,same,strong} x {diffuse,mimulus}. The
diffuse maps are the density10 broad maps (constant rate within each Mb, same
per-Mb cM), rerun here with fresh seeds and checkpointing.

Production uses the existing checkpoint runner, e.g.
  python scripts/slim_density10_checkpoint.py run --out ATTEMPT --task ID \
      --checkpoint-root checkpoints_mimulus_v1
"""
import argparse
import csv
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import numpy as np
from slim_analysis_common import write_rows

L = 10_000_000
MB = 1_000_000
STRENGTHS = ["weak", "same", "strong"]
SEED_BASE = 1_130_000
UP_EDGES = [-3000, -2000, -1000, -500, -200, 0]    # bp relative to TSS
DOWN_EDGES = [0, 200, 500, 1000, 2000, 3000]       # bp relative to TES
BODY_BINS = 10                                      # scaled gene-body deciles


def estimate_profile(table):
    """Per-bp crossover enrichment relative to the 2-3 kb flanks (=1).

    Body densities use the unbiased mean gene length: genes containing a
    crossover are length-biased, so the harmonic mean of their lengths
    estimates the mean length of all genes. Multipliers below 1 (sparse
    flank bins) are floored at background.
    """
    up, down, body = [], [], []
    with open(table) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row["type"] != "crossover" or not row["dist_tss"] or not row["dist_tes"]:
                continue
            tss, tes = int(row["dist_tss"]), int(row["dist_tes"])
            if tss < 0:
                up.append(tss)
            elif tes > 0:
                down.append(tes)
            else:
                body.append((tss, tss - tes))
    up_n = np.histogram(up, UP_EDGES)[0]
    down_n = np.histogram(down, DOWN_EDGES)[0]
    lengths = np.array([g for _, g in body], float)
    body_n = np.histogram([t / g for t, g in body], BODY_BINS, (0, 1))[0]
    mean_length = 1 / np.mean(1 / lengths)
    background = (up_n[0] + down_n[-1]) / ((UP_EDGES[1] - UP_EDGES[0]) + (DOWN_EDGES[-1] - DOWN_EDGES[-2]))
    up_m = np.maximum(1, up_n / np.diff(UP_EDGES) / background)
    up_m[0] = 1.0
    down_m = np.maximum(1, down_n / np.diff(DOWN_EDGES) / background)
    down_m[-1] = 1.0
    body_m = np.maximum(1, body_n / (mean_length / BODY_BINS) / background)
    summary = dict(crossovers=len(up) + len(down) + len(body), upstream=len(up),
                   downstream=len(down), gene_body=len(body),
                   unbiased_mean_gene_length=float(mean_length),
                   background_definition="pooled 2-3 kb upstream and downstream flanks",
                   upstream_counts=up_n.tolist(), body_counts=body_n.tolist(),
                   downstream_counts=down_n.tolist())
    return up_m, body_m, down_m, summary


def gene_segments(start, end, up_m, body_m, down_m):
    """(start, end, multiplier) segments for one + strand gene [start, end)."""
    segs = [(start + a, start + b, m) for a, b, m in zip(UP_EDGES[:-1], UP_EDGES[1:], up_m)]
    cuts = np.round(np.linspace(start, end, BODY_BINS + 1)).astype(int)
    segs += [(int(a), int(b), m) for a, b, m in zip(cuts[:-1], cuts[1:], body_m)]
    segs += [(end + a, end + b, m) for a, b, m in zip(DOWN_EDGES[:-1], DOWN_EDGES[1:], down_m)]
    return segs


def mass(segments, left, right):
    """Genetic length (Morgans) in [left, right); position 0 has no link."""
    return sum(max(0, min(e, right) - max(s, left, 1)) * r for s, e, r in segments)


def prepare(source, table, out):
    out.mkdir(parents=True, exist_ok=False)
    source = source.resolve()
    up_m, body_m, down_m, summary = estimate_profile(table)
    tasks, validation = [], []
    for i, strength in enumerate(STRENGTHS):
        src = source / f"{strength}_broad"
        genes = np.loadtxt(src / "genes.bed", dtype=int, ndmin=2)
        broad = [tuple(r) for r in np.loadtxt(src / "recombination.bed", ndmin=2)]
        assert len(genes) == 200
        segments = []
        for b in range(10):
            left, right = b * MB, (b + 1) * MB
            in_bin = [(s, e) for s, e in genes if left <= s < right]
            relative, cursor = [], left
            for s, e in in_bin:
                kernel = gene_segments(s, e, up_m, body_m, down_m)
                assert kernel[0][0] >= cursor and kernel[-1][1] <= right
                if kernel[0][0] > cursor:
                    relative.append((cursor, kernel[0][0], 1.0))
                relative += kernel
                cursor = kernel[-1][1]
            relative.append((cursor, right, 1.0))
            total = mass(broad, left, right)
            background = total / mass(relative, left, right)
            bin_segments = [(s, e, background * m) for s, e, m in relative]
            assert np.isclose(mass(bin_segments, left, right), total, rtol=1e-12)
            excess = mass([(s, e, background * (m - 1)) for s, e, m in relative], left, right)
            near = sum(mass(bin_segments, s + UP_EDGES[0], e + DOWN_EDGES[-1]) for s, e in in_bin)
            validation.append([f"{strength}_mimulus", b, len(in_bin), total * 100,
                               mass(bin_segments, left, right) * 100, excess / total, near / total])
            segments += bin_segments
        assert segments[0][0] == 0 and segments[-1][1] == L
        assert all(segments[k][1] == segments[k + 1][0] for k in range(len(segments) - 1))
        assert all(r > 0 for _, _, r in segments)

        condition = f"{strength}_mimulus"
        folder = out / condition
        folder.mkdir()
        for name in ["genes.bed", "genes.slim.tsv"]:
            shutil.copy2(src / name, folder / name)
        write_rows(folder / "recombination.bed", segments)
        write_rows(folder / "recombination.slim.tsv", ((e - 1, r) for s, e, r in segments))
        config = json.loads((src / "parameters.json").read_text())
        config.update(condition=condition, map="mimulus", hotspot_fraction=None,
                      hotspot_fraction_scope=None, hotspot_rates_by_Mb=None,
                      hotspot_length=None, checkpoints=True, checkpoint_interval=1000,
                      mimulus_upstream_edges_bp=UP_EDGES, mimulus_upstream_multipliers=up_m.tolist(),
                      mimulus_body_deciles_multipliers=body_m.tolist(),
                      mimulus_downstream_edges_bp=DOWN_EDGES, mimulus_downstream_multipliers=down_m.tolist(),
                      mimulus_profile_summary=summary,
                      mimulus_note=("per-bp crossover enrichment over background from Mimulus data; "
                                    "background solved per Mb to match density10 broad cM"),
                      control_condition=f"{strength}_broad", source_design=str(source))
        with (folder / "parameters.json").open("x") as f:
            json.dump(config, f, indent=2)
        diffuse = out / f"{strength}_diffuse"
        diffuse.mkdir()
        for name in ["genes.bed", "genes.slim.tsv", "recombination.bed", "recombination.slim.tsv"]:
            shutil.copy2(src / name, diffuse / name)
        config = json.loads((src / "parameters.json").read_text())
        config.update(condition=f"{strength}_diffuse", map="diffuse", checkpoints=True,
                      checkpoint_interval=1000, source_condition=f"{strength}_broad",
                      source_design=str(source))
        with (diffuse / "parameters.json").open("x") as f:
            json.dump(config, f, indent=2)
        for k, name in enumerate([f"{strength}_diffuse", condition]):
            block = 2 * i + k
            tasks += [dict(task_id=10 * block + j, condition=name, replicate=j + 1,
                           seed=SEED_BASE + 10 * block + j) for j in range(10)]
    shutil.copy2(table, out / "mimulus_crossover_distances.tsv")
    with (out / "tasks.json").open("x") as f:
        json.dump(tasks, f, indent=2)
    profile = ([("upstream", a, b, m) for a, b, m in zip(UP_EDGES[:-1], UP_EDGES[1:], up_m)]
               + [("body_decile", k, k + 1, m) for k, m in enumerate(body_m)]
               + [("downstream", a, b, m) for a, b, m in zip(DOWN_EDGES[:-1], DOWN_EDGES[1:], down_m)])
    write_rows(out / "mimulus_profile.tsv", profile, ["region", "from", "to", "multiplier"])
    write_rows(out / "map_validation.tsv", validation,
               ["condition", "Mb_bin_0based", "genes", "broad_cM", "mimulus_cM",
                "excess_fraction", "within_3kb_of_gene_fraction"])
    assert len(tasks) == 60 and len({t["seed"] for t in tasks}) == 60
    print("Prepared 6 conditions (diffuse/mimulus x weak/same/strong) x 10 replicates; "
          "per-Mb cM identical across maps.", flush=True)


def smoke(source, table):
    root = Path(tempfile.mkdtemp(prefix="finemap-mimulus-smoke-"))
    out = root / "inputs"
    prepare(source, table, out)
    for condition in [f"{s}_{m}" for s in STRENGTHS for m in ("diffuse", "mimulus")]:
        path = out / condition / "parameters.json"
        config = json.loads(path.read_text())
        config.update(N=10, generations=200, sample_diploids=10)
        path.write_text(json.dumps(config, indent=2))
    runner = Path(__file__).with_name("slim_density10_checkpoint.py")
    for task in range(0, 60, 10):
        subprocess.run([sys.executable, str(runner), "run", "--out", str(out), "--task", str(task),
                        "--checkpoint-root", str(root / "checkpoints"), "--interval", "100"],
                       check=True)
    print("Smoke checks passed (NOT production results):", root, flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("stage", choices=["prepare", "smoke"])
    p.add_argument("--source", type=Path,
                   default=Path("results/slim_factorial_density10_design_20261108"),
                   help="density10 design directory providing genes, broad maps and parameters")
    p.add_argument("--crossovers", type=Path, required=True,
                   help="Mimulus table: type, dist_tss, dist_tes, feature")
    p.add_argument("--out", type=Path, help="new directory (prepare only)")
    a = p.parse_args()
    if a.stage == "prepare":
        if a.out is None:
            p.error("prepare requires --out NEW_DIRECTORY")
        prepare(a.source, a.crossovers, a.out.resolve())
    else:
        smoke(a.source, a.crossovers)


if __name__ == "__main__":
    main()
