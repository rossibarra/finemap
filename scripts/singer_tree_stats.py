"""Observed vs expected (posterior predictive) diversity for merged SINGER draws.

Runs the pipeline's own tree_statistics.py (observed: the data's sites on the
inferred ARG; expected: mutations simulated on the inferred ARG at the adjusted
rate) for every replicate x draw, then writes OUT/tree_stats_diversity.tsv with
per-window diversity (stats-window-size windows) for each draw.

Usage: singer_tree_stats.py PIPELINE_DIR POSTERIOR_DIR OUT NPROC
"""
import os
import pickle
import runpy
import sys
import types
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import yaml

pipeline, posterior, out = (Path(x).resolve() for x in sys.argv[1:4])
nproc = int(sys.argv[4])
scripts = pipeline / "workflow" / "scripts"
results = pipeline / os.environ.get("SINGER_RESULTS", "results_paircoal_bp")
cfg = yaml.safe_load(open(pipeline / "config" / os.environ.get("SINGER_CONFIG", "singer_base.yaml")))


def run_stats(job):
    rep, draw, kind = job
    stats = posterior / "bp" / rep / "stats" / f"{rep}.{draw}.{kind}_stats.p"
    if stats.exists():
        return
    base = results / rep / rep
    sys.path.insert(0, str(scripts))
    params = dict(stratify=None, simulate_mutations=kind == "expected")
    if kind == "observed":
        params["polarised"] = True
    sm = types.SimpleNamespace(
        rule=f"{kind}_tree_statistics", config=cfg,
        input=types.SimpleNamespace(
            mut_rate=f"{base}.mut_rate.p", inaccessible=f"{base}.inaccessible.p",
            windows=f"{base}.windows.p", alleles=f"{base}.alleles.p",
            trees=str(posterior / "bp" / rep / "trees" / f"{rep}.{draw}.tsz")),
        output=types.SimpleNamespace(
            stats=str(stats), strata_stats=str(stats).replace("_stats.p", "_strata_stats.p")),
        params=types.SimpleNamespace(**params),
        wildcards=types.SimpleNamespace(chrom=rep, rep=str(draw)))
    runpy.run_path(str(scripts / "tree_statistics.py"), init_globals={"snakemake": sm},
                   run_name="__main__")


if __name__ == "__main__":
    reps = sorted(p.name for p in (posterior / "bp").glob("rep*"))
    draws = {rep: sorted(int(p.name.split(".")[1]) for p in
                         (posterior / "bp" / rep / "trees").glob(f"{rep}.*.tsz")) for rep in reps}
    jobs = [(rep, d, kind) for rep in reps for d in draws[rep] for kind in ("observed", "expected")]
    print(f"{len(jobs)} tree_statistics runs", flush=True)
    with Pool(nproc, maxtasksperchild=1) as pool:
        for i, _ in enumerate(pool.imap_unordered(run_stats, jobs), 1):
            if i % 100 == 0:
                print(f"  {i}/{len(jobs)}", flush=True)
    out.mkdir(parents=True, exist_ok=True)
    with open(out / "tree_stats_diversity.tsv", "w") as f:
        f.write("replicate\tmcmc_sample\twindow_start\twindow_end\tobserved\texpected\n")
        for rep in reps:
            win = pickle.load(open(results / rep / f"{rep}.windows.p", "rb"))
            for d in draws[rep]:
                st = posterior / "bp" / rep / "stats"
                obs = pickle.load(open(st / f"{rep}.{d}.observed_stats.p", "rb"))["diversity"]
                exp = pickle.load(open(st / f"{rep}.{d}.expected_stats.p", "rb"))["diversity"]
                for a, b, o, e in zip(win.position[:-1], win.position[1:], obs, exp):
                    f.write(f"{rep}\t{d}\t{a:.0f}\t{b:.0f}\t{o:.6g}\t{e:.6g}\n")
    print("done", flush=True)
