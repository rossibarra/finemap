"""Diversity with selected intergenic bases kept separate from neutral intergenic bases."""
import numpy as np
from run_slim_gene_recombination_200 import write_rows

def analyze(tree_path,folder,config,seed):
 import msprime,pyslim,tskit
 L=10_000_000; W=10_000
 ts=tskit.load(tree_path)
 genes=np.loadtxt(folder/'genes.bed',dtype=int,ndmin=2)
 selected=np.loadtxt(folder/'selected_intergenic.bed',dtype=int,ndmin=2)
 segments=np.loadtxt(folder/'recombination.bed',ndmin=2)
 coding=np.zeros(L,dtype=bool); constrained=np.zeros(L,dtype=bool)
 for s,e in genes:coding[s:e]=True
 for s,e in selected:constrained[s:e]=True
 assert not np.any(coding&constrained) and constrained.sum()==90_000
 recombination=msprime.RateMap(position=np.r_[segments[:,0],L],rate=segments[:,2])
 alive=pyslim.individuals_alive_at(ts,0)
 chosen=np.random.default_rng(seed).choice(alive,min(config['sample_diploids'],len(alive)),replace=False)
 nodes=np.concatenate([ts.individual(int(i)).nodes for i in chosen])
 ts=ts.simplify(nodes,keep_input_roots=True)
 uncoalesced=sum(t.span for t in ts.trees() if t.num_roots>1)/L
 tables=ts.dump_tables();tables.time_units='generations';ts=tables.tree_sequence()
 ts=pyslim.recapitate(ts,ancestral_Ne=config['N'],recombination_rate=recombination,random_seed=seed+1).simplify()
 edges=np.arange(0,L+1,W)
 site_positions=ts.tables.sites.position.astype(int)
 assert np.all(coding[site_positions]|constrained[site_positions]), 'Selected mutation outside designated targets'
 nonsyn=ts.delete_sites(np.flatnonzero(~coding[site_positions])).diversity(windows=edges,span_normalise=False)
 intersel=ts.delete_sites(np.flatnonzero(~constrained[site_positions])).diversity(windows=edges,span_normalise=False)
 # Audit m1/m2 identities against their physical targets, including stacked mutations.
 for mutation in ts.mutations():
  pos=int(ts.site(mutation.site).position)
  for info in mutation.metadata['mutation_list']:
   assert info['mutation_type']==(1 if coding[pos] else 2)
 tables=ts.dump_tables();tables.sites.clear();tables.mutations.clear();ancestry=tables.tree_sequence()
 numerators=[]
 for offset,mask,factor in [(2,coding,.25),(3,~(coding|constrained),1.)]:
  cuts=np.r_[0,np.flatnonzero(mask[1:]!=mask[:-1])+1,L]
  rate=np.where(mask[cuts[:-1]],factor*config['mu'],0.)
  neutral=msprime.sim_mutations(ancestry,rate=msprime.RateMap(position=cuts,rate=rate),model=msprime.JC69(),random_seed=seed+offset,discrete_genome=True)
  assert np.all(mask[neutral.tables.sites.position.astype(int)])
  numerators.append(neutral.diversity(windows=edges,span_normalise=False))
 cb=coding.reshape(-1,W).sum(axis=1); sb=constrained.reshape(-1,W).sum(axis=1)
 denoms=[cb*.25,W-cb-sb,cb*.75,sb]
 assert sum(denoms[1])==8_910_000 and sum(sb)==90_000
 values=[np.divide(num,den,out=np.full_like(num,np.nan),where=den>0) for num,den in zip(numerators+[nonsyn,intersel],denoms)]
 rates=np.zeros(len(edges)-1)
 for s,e,r in segments:rates+=np.maximum(0,np.minimum(edges[1:],e)-np.maximum(edges[:-1],max(s,1)))*r
 links=np.diff(edges).astype(float);links[0]-=1;rates/=links
 return edges,rates,denoms,values,uncoalesced
