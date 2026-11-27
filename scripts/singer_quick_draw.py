"""Merge one SINGER posterior draw per replicate without snakemake's DAG.

Runs the pipeline's own run_polegon.py, merge_chunks.py and coalescence_rates.py
(with the parameters the Snakefile would pass) for a single MCMC draw, writing
everything under OUT so nothing collides with a concurrent snakemake run.
Output layout mirrors the pipeline (OUT/{bp,reweight}/repXX/{trees,stats}), so
singer_compare_truth.py can read it with SINGER_DRAWS=<draw>.

Usage: singer_quick_draw.py PIPELINE_DIR OUT DRAW NPROC rep02 rep03 ...

Environment: SINGER_RESULTS (pipeline output dir, default results_paircoal_bp),
SINGER_CONFIG (default singer_base.yaml), SINGER_REWEIGHT_RESULTS (output dir
whose {rep}.recomb_rate.p weights the reweighted rates; default SINGER_RESULTS).
"""
import os
import runpy
import sys
import types
from multiprocessing import Pool
from pathlib import Path

import yaml

pipeline, out = Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve()
draw, nproc, reps = sys.argv[3], int(sys.argv[4]), sys.argv[5:]
scripts = pipeline / "workflow" / "scripts"
results = pipeline / os.environ.get("SINGER_RESULTS", "results_paircoal_bp")
cfg = yaml.safe_load(open(pipeline / "config" / os.environ.get("SINGER_CONFIG", "singer_base.yaml")))
rw_results = pipeline / os.environ.get("SINGER_REWEIGHT_RESULTS", results.name)
polegon = pipeline / "resources" / "polegon-0.1.3-alpha-linux-x86_64" / "polegon"


def run(script, rule, **parts):
    """Execute a pipeline script with a stand-in `snakemake` object."""
    sys.path.insert(0, str(scripts))
    sm = types.SimpleNamespace(rule=rule, config=cfg, **{
        k: types.SimpleNamespace(**v) if isinstance(v, dict) else v for k, v in parts.items()})
    runpy.run_path(str(scripts / script), init_globals={"snakemake": sm}, run_name="__main__")


def link(dst, src):
    """Symlink that tolerates other array tasks creating it first."""
    try:
        dst.symlink_to(src)
    except FileExistsError:
        pass


def chunk_ids(rep):
    return sorted(p.stem for p in (results / rep / "chunks").glob("*.yaml"))


def date_chunk(job):
    rep, cid = job
    src, work = results / rep / "chunks", out / "work" / rep
    work.mkdir(parents=True, exist_ok=True)
    nodes = work / f"{cid}_polegon_{draw}.txt"
    if nodes.exists():
        return
    links = {}
    for kind in ("nodes", "branches", "muts"):
        links[kind] = work / f"{cid}_{kind}_{draw}.txt"
        link(links[kind], src / f"{cid}_{kind}_{draw}.txt")
    base = results / rep / rep
    run("run_polegon.py", "run_polegon",
        input=dict(singer_check=str(src / f"{cid}.singer.done"), params=str(src / f"{cid}.yaml"),
                   branches=str(links["branches"]), nodes=str(links["nodes"]), muts=str(links["muts"]),
                   omitted=f"{base}.omitted.p", node_masks=f"{base}.nodemask.p",
                   mut_rate=f"{base}.mut_rate.p"),
        output=dict(nodes=str(nodes)),
        params=dict(polegon_binary=str(polegon), use_polegon=True, use_mutational_span=True,
                    drop_omitted=True, skip_node_masks=False, remove_polegon_inputs=True),
        log=dict(log=str(work / f"{cid}.{draw}.log")),
        wildcards=dict(chrom=rep, id=cid, rep=draw))


def merge_and_rates(rep):
    src, work, base = results / rep / "chunks", out / "work" / rep, results / rep / rep
    ids = chunk_ids(rep)
    bp, rw = out / "bp" / rep, out / "reweight" / rep
    rw_base = rw_results / rep / rep
    for d, recomb_base in ((bp, base), (rw, rw_base)):
        (d / "trees").mkdir(parents=True, exist_ok=True)
        (d / "stats").mkdir(parents=True, exist_ok=True)
        link(d / f"{rep}.inaccessible.p", f"{base}.inaccessible.p")
        link(d / f"{rep}.recomb_rate.p", f"{recomb_base}.recomb_rate.p")
    trees = bp / "trees" / f"{rep}.{draw}.tsz"
    partial = bp / "trees" / f".{rep}.{draw}.partial.tsz"  # renamed when complete
    if not trees.exists():
        run("merge_chunks.py", "merge_chunks",
            input=dict(chunks=f"{base}.chunks.p", inaccessible=f"{base}.inaccessible.p",
                       omitted=f"{base}.omitted.p", metadata=f"{base}.vcf.samples.p",
                       alleles=f"{base}.alleles.p", node_masks=f"{base}.nodemask.p",
                       params=[str(src / f"{i}.yaml") for i in ids],
                       recombs=[str(src / f"{i}_recombs_{draw}.txt") for i in ids],
                       muts=[str(src / f"{i}_muts_{draw}.txt") for i in ids],
                       nodes=[str(work / f"{i}_polegon_{draw}.txt") for i in ids],
                       branches=[str(src / f"{i}_branches_{draw}.txt") for i in ids]),
            output=dict(trees=str(partial)),
            log=dict(log=str(bp / "trees" / f"{rep}.{draw}.log")),
            params=dict(min_branch_length=float(cfg["min-branch-length"]), stratify=None,
                        version={"pipeline": "1d6b370 (quick draw)"}, repolarise=True,
                        delete_genealogical_gaps=True, delete_masked_intervals=False,
                        delete_imputed_intervals=True, record_chunk_provenance=True),
            wildcards=dict(chrom=rep, rep=draw))
        os.replace(partial, trees)
    link(rw / "trees" / f"{rep}.{draw}.tsz", trees)
    for d, reweight in ((bp, False), (rw, True)):
        stats = d / "stats" / f"{rep}.{draw}"
        run("coalescence_rates.py", "coalescence_rates",
            input=dict(inaccessible=f"{base}.inaccessible.p",
                       recomb_rate=str(d / f"{rep}.recomb_rate.p"), trees=str(trees)),
            output=dict(coalrate=f"{stats}.coalrate.p", crossrate=f"{stats}.crossrate.p"),
            log=dict(log=f"{stats}.coalrate.log"),
            params=dict(time_grid=cfg["stats-time-grid"], stratify=None,
                        use_recombination_units=reweight, tail_cutoff=0.05),
            wildcards=dict(chrom=rep, rep=draw))
    print(rep, "merged and rates done", flush=True)


if __name__ == "__main__":
    jobs = [(rep, cid) for rep in reps for cid in chunk_ids(rep)]
    print(f"dating {len(jobs)} chunks with POLEGON", flush=True)
    with Pool(nproc, maxtasksperchild=1) as pool:
        for i, _ in enumerate(pool.imap_unordered(date_chunk, jobs), 1):
            if i % 50 == 0:
                print(f"  {i}/{len(jobs)} chunks dated", flush=True)
    with Pool(min(nproc, len(reps)), maxtasksperchild=1) as pool:
        pool.map(merge_and_rates, reps)
