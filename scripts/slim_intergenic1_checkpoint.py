#!/usr/bin/env python3
"""Immutable per-replicate checkpoints for the existing density10 worker."""
import argparse
import fcntl
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import time
import numpy as np
import tskit
from analyze_slim_intergenic1 import analyze, write_rows

MODEL = Path(__file__).with_suffix('.slim')
HEADER = ['scenario','replicate','start','end','recombination_rate',
          'synonymous_opportunities','intergenic_opportunities','nonsynonymous_opportunities',
          'pi_synonymous','pi_intergenic','pi_nonsynonymous','selected_intergenic_opportunities','pi_selected_intergenic']
MAPFILES = ['genes.bed','genes.slim.tsv','recombination.bed','recombination.slim.tsv','selected_intergenic.bed','element_starts.txt','element_ends.txt','element_types.txt','mutation.slim.tsv']


def digest(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda: f.read(1024*1024), b''): h.update(block)
    return h.hexdigest()


def seed_for(seed, tick):
    # Stable independent segment streams; same tick never depends on restart count.
    if tick == 0: return seed
    h = hashlib.sha256(f'intergenic1-checkpoint-v1:{seed}:{tick}'.encode()).digest()
    return 1 + int.from_bytes(h[:8], 'big') % (2**62-2)


def command(folder, config, seed, saved, stop, resume, output, probe=False):
    definitions = dict(N=config['N'], MU=config['mu'], H=config['dominance'],
                       MEAN_S=config['gamma_mean_s'], SHAPE=config['gamma_shape'],
                       GENES=str(folder/'genes.slim.tsv'), MAP=str(folder/'recombination.slim.tsv'),
                       ELEMENT_STARTS=str(folder/'element_starts.txt'), ELEMENT_ENDS=str(folder/'element_ends.txt'),
                       ELEMENT_TYPES=str(folder/'element_types.txt'), MUTATION_MAP=str(folder/'mutation.slim.tsv'),
                       STOP=stop, SAVED=saved, SEGMENT_SEED=seed, RESUME=str(resume) if resume else '',
                       OUT=str(output), PROBE=probe)
    cmd = ['slim','-s',str(seed)]
    for k,v in definitions.items():
        literal = ('T' if v else 'F') if isinstance(v,bool) else json.dumps(v)
        cmd.extend(['-d',f'{k}={literal}'])
    return cmd + [str(MODEL)]


def validate_tree(path, tick, n):
    ts = tskit.load(path)
    info = ts.metadata['SLiM']
    assert info['tick'] == tick, (info['tick'],tick)
    assert info['stage'] == 'late', info['stage']
    assert ts.sequence_length == 10_000_000
    import pyslim
    assert len(pyslim.individuals_alive_at(ts,0)) == n
    return ts


def simulate(folder, config, task, checkpoint_root, interval, log):
    checkpoint_root.mkdir(parents=True,exist_ok=True)
    # No lock-file contents are written; the scheduler normally guarantees one writer.
    lockfd = os.open(checkpoint_root/'writer.lock', os.O_RDONLY|os.O_CREAT, 0o600)
    try:
        fcntl.flock(lockfd, fcntl.LOCK_EX|fcntl.LOCK_NB)
        version = subprocess.check_output(['slim','-v'],text=True).strip()
        identity = dict(config=config, task=task, interval=interval, version=version,
                        model=digest(MODEL), inputs={name:digest(folder/name) for name in MAPFILES},
                        rng='sha256-intergenic1-checkpoint-v1', stage='late')
        fingerprint = hashlib.sha256(json.dumps(identity,sort_keys=True).encode()).hexdigest()
        candidates = []
        for bundle in checkpoint_root.glob('tick_*'):
            try:
                meta = json.loads((bundle/'manifest.json').read_text())
            except (OSError,ValueError) as e:
                print(f'Ignoring invalid checkpoint manifest {bundle}: {e}',file=log,flush=True)
                continue
            if meta['fingerprint'] != fingerprint:
                raise RuntimeError(f'Incompatible checkpoint inputs: {bundle}')
            candidates.append((meta['tick'],bundle,meta))
        saved, resume = 0, None
        for tick,bundle,meta in sorted(candidates,reverse=True):
            try:
                tree = bundle/'state.trees'
                if digest(tree) != meta['tree_sha256']: raise ValueError('Tree checksum mismatch')
                validate_tree(tree,tick,config['N'])
                # Validate SLiM restoration too, before choosing a fallback candidate.
                subprocess.run(command(folder,config,seed_for(task['seed'],tick),tick,
                                       config['generations']+1,tree,'unused',probe=True),
                               stdout=log,stderr=subprocess.STDOUT,check=True)
                saved,resume = tick,tree
                break
            except (OSError,ValueError,AssertionError,subprocess.CalledProcessError,tskit.FileFormatError) as e:
                print(f'Rejecting checkpoint {bundle}: {e}',file=log,flush=True)
        if saved == 0 and list(checkpoint_root.glob('tick_*')):
            raise RuntimeError('No valid compatible checkpoint; refusing silent restart at generation one')
        print(f'Checkpoint start tick={saved}; target={config["generations"]}',file=log,flush=True)
        while saved < config['generations']:
            stop = min(saved+interval,config['generations'])
            partial = Path(tempfile.mkdtemp(prefix='.partial_',dir=checkpoint_root))
            tree = partial/'state.trees'
            started = time.monotonic()
            subprocess.run(command(folder,config,seed_for(task['seed'],saved),saved,stop,resume,tree),
                           stdout=log,stderr=subprocess.STDOUT,check=True)
            validate_tree(tree,stop,config['N'])
            meta = dict(tick=stop,fingerprint=fingerprint,identity=identity,
                        tree_sha256=digest(tree),segment_seconds=time.monotonic()-started)
            with (partial/'manifest.json').open('x') as f:
                json.dump(meta,f,indent=2); f.flush(); os.fsync(f.fileno())
            with tree.open('rb') as f: os.fsync(f.fileno())
            dest = checkpoint_root/f'tick_{stop:08d}_{partial.name[9:]}'
            os.rename(partial,dest)
            saved,resume = stop,dest/'state.trees'
            print(f'CHECKPOINT_COMMITTED tick={saved} path={dest}',file=log,flush=True)
        return resume
    finally:
        os.close(lockfd)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('stage',choices=['run'])
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--task',type=int,required=True)
    p.add_argument('--checkpoint-root',type=Path,default=Path.cwd()/'checkpoints_intergenic1_v1')
    p.add_argument('--interval',type=int,default=1000)
    p.add_argument('--simulate-only',action='store_true')
    a=p.parse_args()
    if a.interval < 1: p.error('interval must be positive')
    out=a.out.resolve()
    task=json.loads((out/'tasks.json').read_text())[a.task]
    folder=out/task['condition']
    config=json.loads((folder/'parameters.json').read_text())
    stem=folder/f'replicate_{task["replicate"]:02d}'
    started=time.monotonic()
    root=a.checkpoint_root.resolve()/task['condition']/stem.name
    with stem.with_suffix('.log').open('x') as log:
        tree=simulate(folder,config,task,root,a.interval,log)
    shutil.copy2(tree,stem.with_suffix('.trees'))
    if a.simulate_only: return
    edges,rates,denoms,values,uncoalesced=analyze(stem.with_suffix('.trees'),folder,config,task['seed']+1_000_000)
    rows=[(task['condition'],task['replicate'],int(edges[i]),int(edges[i+1]),rates[i],
           denoms[0][i],denoms[1][i],denoms[2][i],values[0][i],values[1][i],values[2][i],denoms[3][i],values[3][i]) for i in range(len(rates))]
    assert len(rows)==1000 and np.isclose(sum(r[5]+r[7] for r in rows),1_000_000)
    assert sum(r[11] for r in rows)==90_000 and sum(r[6] for r in rows)==8_910_000
    write_rows(stem.with_suffix('.tsv'),rows,HEADER)
    with stem.with_suffix('.qc.json').open('x') as f:
        json.dump(dict(seconds=time.monotonic()-started,seed=task['seed'],
                       uncoalesced_fraction_before_recapitation=uncoalesced,
                       checkpoints=True,interval=a.interval,checkpoint_root=str(root),
                       rng_policy='deterministic segment seeds; not original uninterrupted RNG trajectory'),f,indent=2)
    print(f'Completed {task["condition"]} replicate {task["replicate"]}',flush=True)

if __name__=='__main__': main()
