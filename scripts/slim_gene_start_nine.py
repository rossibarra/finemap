#!/usr/bin/env python3
"""Synonymous diversity in 100 bp gene-body bins; reproduce previous neutral overlay."""
import argparse, gzip, csv, json
from pathlib import Path
import numpy as np
import msprime, pyslim, tskit
p=argparse.ArgumentParser()
p.add_argument('--root',type=Path,required=True)
p.add_argument('--out',type=Path,required=True)
p.add_argument('--task',type=int,required=True)
a=p.parse_args()
with Path(__file__).with_name('gene_start_nine_six_manifest.tsv').open() as f:
    task=list(csv.DictReader(f,delimiter='\t'))[a.task]
condition=task['condition']
rep=int(task['replicate'])
conditions=[s+'_'+m for s in ['weak','same','strong'] for m in ['broad','hotspot95','hotspot50']]
original_task=10*conditions.index(condition)+rep-1
seed=930000+original_task+1_000_000
folder=a.root/'inputs'/condition
config=json.loads((folder/'parameters.json').read_text())
genes=np.loadtxt(folder/'genes.bed',dtype=int,ndmin=2)
segments=np.loadtxt(folder/'recombination.bed',ndmin=2)
L=10_000_000
path=a.root/'success/factorial'/condition/f'replicate_{rep:02d}.trees'
ts=tskit.load(path)
recombination=msprime.RateMap(position=np.r_[segments[:,0],L],rate=segments[:,2])
alive=pyslim.individuals_alive_at(ts,0)
chosen=np.random.default_rng(seed).choice(alive,min(config['sample_diploids'],len(alive)),replace=False)
nodes=np.concatenate([ts.individual(int(i)).nodes for i in chosen])
ts=ts.simplify(nodes,keep_input_roots=True)
tables=ts.dump_tables(); tables.time_units='generations'; ts=tables.tree_sequence()
ts=pyslim.recapitate(ts,ancestral_Ne=config['N'],recombination_rate=recombination,random_seed=seed+1).simplify()
tables=ts.dump_tables(); tables.sites.clear(); tables.mutations.clear(); ancestry=tables.tree_sequence()
positions=np.unique(np.r_[0,genes.ravel(),L])
midpoints=(positions[:-1]+positions[1:])/2
coding=np.zeros(len(midpoints),dtype=bool)
for s,e in genes: coding|=(midpoints>=s)&(midpoints<e)
neutral=msprime.sim_mutations(ancestry,rate=msprime.RateMap(position=positions,rate=np.where(coding,.25*config['mu'],0)),model=msprime.JC69(),random_seed=seed+2,discrete_genome=True)
edges=np.unique(np.r_[0,L,np.concatenate([np.arange(s,e+1,100) for s,e in genes])])
counts=neutral.diversity(windows=edges,span_normalise=False)
values=[]; raw=[]
for gene,(s,e) in enumerate(genes):
    idx=np.searchsorted(edges,np.arange(s,e,100))
    assert np.all(edges[idx+1]-edges[idx]==100)
    pi=counts[idx]/25.0
    values.append(pi)
    raw.extend((condition,rep,gene+1,int(s),int(j*100),int((j+1)*100),float(v)) for j,v in enumerate(pi))
values=np.array(values)
assert values.shape==(200,50)
out=a.out/condition; out.mkdir(parents=True,exist_ok=True)
with gzip.open(out/f'replicate_{rep:02d}_genes.tsv.gz','xt') as f:
    w=csv.writer(f,delimiter='\t'); w.writerow(['condition','replicate','gene','gene_start','distance_start','distance_end','pi_synonymous']); w.writerows(raw)
with (out/f'replicate_{rep:02d}_profile.tsv').open('x') as f:
    w=csv.writer(f,delimiter='\t'); w.writerow(['condition','replicate','distance_bp','pi_synonymous','genes','synonymous_opportunities'])
    w.writerows((condition,rep,int(100*j+50),float(v),200,5000) for j,v in enumerate(values.mean(axis=0)))
print(f'Completed {condition} replicate {rep}; mean pi={values.mean():.6f}',flush=True)
