#!/usr/bin/env python3
"""Behavioral tests, exclusively in a fresh temporary directory."""
import json
import os
from pathlib import Path
import shutil
import signal
import subprocess
import sys
import tempfile
import time
import tskit

source=Path(sys.argv[1]).resolve()
driver=Path(__file__).with_name('slim_density10_checkpoint.py')
root=Path(tempfile.mkdtemp(prefix='finemap-checkpoint-validation-'))
print(root,flush=True)

def make_out(name,task_id=0):
    out=root/name
    task=json.loads((source/'tasks.json').read_text())[task_id]
    folder=out/task['condition']
    folder.mkdir(parents=True)
    shutil.copy2(source/'tasks.json',out/'tasks.json')
    for filename in ['genes.bed','genes.slim.tsv','recombination.bed','recombination.slim.tsv']:
        shutil.copy2(source/task['condition']/filename,folder/filename)
    config=json.loads((source/task['condition']/'parameters.json').read_text())
    config.update(N=30,generations=600,sample_diploids=20)
    (folder/'parameters.json').write_text(json.dumps(config))
    return out,folder/f'replicate_{task["replicate"]:02d}'

def cmd(out,cp,task=0):
    return [sys.executable,str(driver),'run','--out',str(out),'--task',str(task),
            '--checkpoint-root',str(cp),'--interval','100']

def run(out,cp,task=0,ok=True):
    result=subprocess.run(cmd(out,cp,task),capture_output=True,text=True)
    if (result.returncode==0)!=ok:
        print(result.stdout,result.stderr,flush=True)
        for p in out.rglob('*.log'): print(p.read_text(),flush=True)
        raise AssertionError(result.returncode)
    return result

def same(a,b):
    x=tskit.load(a.with_suffix('.trees')); y=tskit.load(b.with_suffix('.trees'))
    assert x.tables.equals(y.tables,ignore_provenance=True), 'Tree-state mismatch'
    assert a.with_suffix('.tsv').read_bytes()==b.with_suffix('.tsv').read_bytes(), 'Analysis mismatch'

reference,rs=make_out('reference')
run(reference,root/'reference_cp')
interrupted,ist=make_out('interrupted')
cp=root/'resume_cp'
with (root/'interrupt-driver.log').open('w') as log:
    process=subprocess.Popen(cmd(interrupted,cp),stdout=log,stderr=log,start_new_session=True)
    deadline=time.monotonic()+90
    while not list(cp.glob('**/tick_00000100_*')):
        if process.poll() is not None: raise RuntimeError('Exited before interrupt checkpoint')
        if time.monotonic()>deadline: raise RuntimeError('Checkpoint timeout')
        time.sleep(.01)
    os.killpg(process.pid,signal.SIGKILL)
    process.wait()
resumed,ss=make_out('resumed')
run(resumed,cp)
same(rs,ss)
assert 'Checkpoint start tick=0;' not in ss.with_suffix('.log').read_text()
print('PASS: real interruption, fresh-process resume, exact tree tables and diversity equality',flush=True)
replay,ps=make_out('replay')
run(replay,cp)
same(rs,ps)
assert 'CHECKPOINT_COMMITTED' not in ps.with_suffix('.log').read_text()
print('PASS: completed simulation reused; analysis alone regenerated in fresh attempt',flush=True)
badcp=root/'corrupt_cp'
shutil.copytree(cp,badcp)
latest=sorted(badcp.glob('**/tick_*'))[-1]
(latest/'state.trees').write_bytes(b'broken')
partial=latest.parent/'.partial_aborted'
partial.mkdir(); (partial/'state.trees').write_bytes(b'partial')
fallback,fs=make_out('fallback')
run(fallback,badcp)
same(rs,fs)
assert 'Rejecting checkpoint' in fs.with_suffix('.log').read_text()
assert 'Checkpoint start tick=500;' in fs.with_suffix('.log').read_text()
print('PASS: corrupt latest falls back to tick 500; unpublished partial ignored',flush=True)
mismatch,ms=make_out('mismatch')
mapfile=ms.parent/'recombination.slim.tsv'
mapfile.write_text(mapfile.read_text()+'\n')
result=run(mismatch,cp,ok=False)
assert 'Incompatible checkpoint inputs' in result.stderr
print('PASS: modified map rejected',flush=True)
for task in range(10,90,10):
    out,stem=make_out(f'treatment_{task}',task)
    run(out,root/f'cp_{task}',task)
    assert stem.with_suffix('.qc.json').is_file()
print('PASS: all nine treatments checkpoint, restore, finish, and analyze',flush=True)
print('ALL CHECKPOINT VALIDATION PASSED',flush=True)
