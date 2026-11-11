#!/usr/bin/env python3
"""Create new inputs: exactly 1% of intergenic bases selected, shared across treatments."""
import argparse, json, shutil
from pathlib import Path
import numpy as np
from run_slim_gene_recombination_200 import write_rows
p=argparse.ArgumentParser(); p.add_argument('--source',type=Path,required=True); p.add_argument('--out',type=Path,required=True)
a=p.parse_args(); out=a.out.resolve(); out.mkdir(parents=True,exist_ok=False)
L=10_000_000
conditions=[s+'_'+m for s in ['weak','same','strong'] for m in ['broad','hotspot95','hotspot50']]
genes=np.loadtxt(a.source/conditions[0]/'genes.bed',dtype=int,ndmin=2)
coding=np.zeros(L,dtype=bool)
for s,e in genes: coding[s:e]=True
assert coding.sum()==1_000_000
eligible=np.flatnonzero(~coding); eligible=eligible[eligible<L-1]
positions=np.sort(np.random.default_rng(10311010).choice(eligible,90_000,replace=False))
assert len(positions)==90_000 and not np.any(coding[positions])
# Coalesce adjacent selected bases while keeping exactly 90,000 bp.
starts=positions[np.r_[True,np.diff(positions)>1]]
ends=positions[np.r_[np.diff(positions)>1,True]]+1
assert np.sum(ends-starts)==90_000
selected=list(zip(starts,ends))
elements=sorted([(int(s),int(e-1),1) for s,e in genes]+[(int(s),int(e-1),2) for s,e in selected]+[(L-1,L-1,1)])
assert all(elements[i][1]<elements[i+1][0] for i in range(len(elements)-1))
rate_edges=np.unique(np.r_[0,genes.ravel(),L-1,L])
validation=[]
for condition in conditions:
 src=a.source/condition; dst=out/condition; dst.mkdir()
 for name in ['genes.bed','genes.slim.tsv','recombination.bed','recombination.slim.tsv']:
  shutil.copy2(src/name,dst/name)
 assert (dst/'genes.bed').read_bytes()==(a.source/conditions[0]/'genes.bed').read_bytes()
 write_rows(dst/'selected_intergenic.bed',selected)
 for name,column in [('element_starts.txt',0),('element_ends.txt',1),('element_types.txt',2)]:
  write_rows(dst/name,((r[column],) for r in elements))
 write_rows(dst/'mutation.slim.tsv',((int(e-1),0. if s==L-1 else (.75 if coding[s] else 1.)) for s,e in zip(rate_edges[:-1],rate_edges[1:])))
 config=json.loads((src/'parameters.json').read_text())
 config.update(replicates=5,checkpoints=True,checkpoint_interval=1000,selected_intergenic_fraction=.01,
               selected_intergenic_bp=90_000,neutral_intergenic_bp=8_910_000,
               selected_intergenic_layout_seed=10311010,selected_intergenic_mutation_rate=config['mu'],
               selected_intergenic_DFE='same as nonsynonymous; mutation type m2',
               intergenic_diversity_definition='neutral intergenic bases only; selected intergenic pi reported separately')
 with (dst/'parameters.json').open('x') as f:json.dump(config,f,indent=2)
 rates=np.loadtxt(dst/'recombination.bed',ndmin=2)
 for b in range(10):
  links=np.maximum(0,np.minimum(rates[:,1],(b+1)*1_000_000)-np.maximum(rates[:,0],max(1,b*1_000_000)))
  validation.append((condition,b,int(((positions>=b*1_000_000)&(positions<(b+1)*1_000_000)).sum()),float(np.dot(links,rates[:,2])*100)))
tasks=[dict(task_id=5*i+j,condition=c,replicate=j+1,seed=1030000+5*i+j) for i,c in enumerate(conditions) for j in range(5)]
with (out/'tasks.json').open('x') as f:json.dump(tasks,f,indent=2)
write_rows(out/'validation.tsv',validation,['condition','Mb_bin_0based','selected_intergenic_bp','cM'])
print('Validated 45 tasks; shared 90,000 selected intergenic bases; original genes and recombination maps preserved.')
