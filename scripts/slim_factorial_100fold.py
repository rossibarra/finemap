#!/usr/bin/env python3
"""Nine treatments with a 100-fold U-shaped map and correlated gene density."""
import argparse
import json
from pathlib import Path
import subprocess
import tempfile
import time
import numpy as np
from run_slim_gene_recombination_200 import analyze, write_rows

L = 10_000_000
MB = 1_000_000
COUNTS = [40, 25, 15, 12, 8, 8, 12, 15, 25, 40]
STRENGTHS = [("weak", 1/3), ("same", 1.), ("strong", 3.)]
MAPS = [("broad", None), ("hotspot95", .95), ("hotspot50", .50)]
HEADER = ["scenario", "replicate", "start", "end", "recombination_rate",
          "synonymous_opportunities", "intergenic_opportunities", "nonsynonymous_opportunities",
          "pi_synonymous", "pi_intergenic", "pi_nonsynonymous"]


def prepare(out):
    out.mkdir(parents=True, exist_ok=False)
    weights = 10. ** np.array([2, 1.5, 1, .5, 0, 0, .5, 1, 1.5, 2])
    links = np.full(10, MB)
    links[0] -= 1
    mu = 1e-6
    rates = weights * (mu * (L-1)) / np.dot(weights, links)
    total = np.dot(rates, links)
    genes = []
    for b, count in enumerate(COUNTS):
        starts = (b*MB + (np.arange(count)+.5)*MB/max(count,1)-2500).astype(int)
        genes.extend((int(s), int(s+5000)) for s in starts)
    assert len(genes) == 200 and sum(e-s for s,e in genes) == 1_000_000
    assert all(genes[i][1] <= genes[i+1][0]-500 for i in range(199))
    conditions = []
    validation = []
    for strength, factor in STRENGTHS:
        for map_name, fraction in MAPS:
            condition = f"{strength}_{map_name}"
            folder = out / condition
            folder.mkdir()
            segments = []
            hotspot_rates = None if fraction is None else fraction*rates*links/(np.array(COUNTS)*500)
            for b, count in enumerate(COUNTS):
                left, right = b*MB, (b+1)*MB
                if fraction is None:
                    segments.append((left, right, rates[b]))
                else:
                    hotspot_rate = hotspot_rates[b]
                    background = (1-fraction)*rates[b]*links[b]/(links[b]-count*500)
                    assert np.isclose(count*500*hotspot_rate/(rates[b]*links[b]),fraction,rtol=1e-12)
                    assert background >= 0
                    cursor = left
                    for s,e in genes:
                        if left <= s < right:
                            segments.extend([(cursor,s-500,background),(s-500,s,hotspot_rate)])
                            cursor = s
                    segments.append((cursor,right,background))
            assert segments[0][0] == 0 and segments[-1][1] == L
            assert all(segments[i][1] == segments[i+1][0] for i in range(len(segments)-1))
            for b in range(10):
                mass = sum(max(0,min(e,(b+1)*MB)-max(s,b*MB,1))*r for s,e,r in segments)
                assert np.isclose(mass,rates[b]*links[b],rtol=1e-12)
                validation.append([condition,b,COUNTS[b],mass*100])
            if fraction is not None:
                assert np.isclose(np.dot(np.array(COUNTS)*500,hotspot_rates)/total,fraction,rtol=1e-12)
            write_rows(folder/"genes.bed",genes)
            write_rows(folder/"genes.slim.tsv",((s,e-1) for s,e in genes))
            write_rows(folder/"recombination.bed",segments)
            write_rows(folder/"recombination.slim.tsv",((e-1,r) for s,e,r in segments))
            config = dict(condition=condition, map=map_name, selection_multiplier=factor,
                          N=5000, mu=mu, theta=.02, generations=50000, replicates=10,
                          sample_diploids=100, gamma_mean_s=-.01*factor,
                          gamma_shape=.2, gamma_scale=.05*factor, dominance=.25,
                          gene_total=200, gene_length=5000, gene_counts=COUNTS,
                          hotspot_fraction=fraction, hotspot_fraction_scope="per_Mb",
                          hotspot_rates_by_Mb=None if hotspot_rates is None else hotspot_rates.tolist(),
                          broad_weights=weights.tolist(), broad_rate_ratio=100,
                          hotspot_length=500, total_cM=float(total*100),
                          coding_model="fractional synonymous:nonsynonymous opportunities 1:3",
                          checkpoints=False)
            with (folder/"parameters.json").open("x") as f:
                json.dump(config,f,indent=2)
            conditions.append(condition)
    contents = [(out/c/"genes.bed").read_bytes() for c in conditions]
    assert all(x == contents[0] for x in contents)
    tasks = [dict(task_id=10*i+j,condition=c,replicate=j+1,seed=830000+10*i+j)
             for i,c in enumerate(conditions) for j in range(10)]
    assert len({t["seed"] for t in tasks}) == 90
    with (out/"tasks.json").open("x") as f:
        json.dump(tasks,f,indent=2)
    write_rows(out/"map_validation.tsv",validation,["condition","Mb_bin_0based","genes","cM"])
    print("Validated 9 identical gene layouts, 90 matched per-Mb map totals, and 90 unique seeds.",flush=True)


def run(out, task_id, smoke=False):
    task = json.loads((out/"tasks.json").read_text())[task_id]
    folder = out/task["condition"]
    config = json.loads((folder/"parameters.json").read_text())
    if smoke:
        config.update(N=10,generations=200,sample_diploids=10)
    stem = folder/f"replicate_{task['replicate']:02d}"
    tree = stem.with_suffix(".trees")
    command = ["slim","-s",str(task["seed"])]
    definitions = dict(N=config["N"],MU=config["mu"],GENERATIONS=config["generations"],
                       H=config["dominance"],MEAN_S=config["gamma_mean_s"],SHAPE=config["gamma_shape"],
                       GENES=str(folder/"genes.slim.tsv"),MAP=str(folder/"recombination.slim.tsv"),OUT=str(tree))
    for k,v in definitions.items():
        command.extend(["-d",f"{k}={json.dumps(v)}"])
    command.append(str(Path(__file__).with_name("slim_factorial.slim")))
    start = time.monotonic()
    with stem.with_suffix(".log").open("x") as log:
        subprocess.run(command,stdout=log,stderr=subprocess.STDOUT,check=True)
    edges,rates,denoms,values,uncoalesced = analyze(tree,folder,config,task["seed"]+1_000_000)
    rows = [(task["condition"],task["replicate"],int(edges[i]),int(edges[i+1]),rates[i],
             denoms[0][i],denoms[1][i],denoms[2][i],values[0][i],values[1][i],values[2][i])
            for i in range(len(rates))]
    assert len(rows) == 1000
    assert np.isclose(sum(r[5]+r[7] for r in rows),1_000_000)
    write_rows(stem.with_suffix(".tsv"),rows,HEADER)
    with stem.with_suffix(".qc.json").open("x") as f:
        json.dump(dict(seconds=time.monotonic()-start,seed=task["seed"],
                       uncoalesced_fraction_before_recapitation=uncoalesced),f,indent=2)
    print(f"Completed {task['condition']} replicate {task['replicate']} in {time.monotonic()-start:.1f}s",flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage",choices=["prepare","smoke","run"])
    p.add_argument("--out",type=Path,default=Path("results"))
    p.add_argument("--task",type=int)
    a = p.parse_args()
    if a.stage == "prepare":
        prepare(a.out.resolve())
    elif a.stage == "smoke":
        out = Path(tempfile.mkdtemp(prefix="finemap-factorial-check-"))/"results"
        prepare(out)
        for t in range(0,90,10):
            run(out,t,smoke=True)
        print("All nine treatment smoke checks passed (not production results).",flush=True)
    else:
        if a.task is None or not 0 <= a.task < 90:
            p.error("run requires --task 0..89")
        run(a.out.resolve(),a.task)


if __name__ == "__main__":
    main()
