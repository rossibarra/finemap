#!/usr/bin/env python3
"""Build the requeue-worker task plan for the Mimulus experiment on Farm.

Run from the deployment root, which holds inputs/ (a slim_mimulus.py design) and scripts/.
"""
import json
from pathlib import Path

root = Path.cwd().resolve()
inputs = root / 'inputs'
tasks = json.loads((inputs / 'tasks.json').read_text())
assert len(tasks) == 60
plan = []
for task in tasks:
    folder = inputs / task['condition']
    (root / 'success' / 'factorial' / task['condition']).mkdir(parents=True, exist_ok=True)
    plan.append(dict(kind='factorial', condition=task['condition'], replicate=task['replicate'],
                     task=task['task_id'], source_folder=str(folder),
                     config=str(folder / 'parameters.json'), tasks_file=str(inputs / 'tasks.json'),
                     driver=str(root / 'scripts' / 'slim_density10_checkpoint.py')))
with (root / 'recovery_plan.json').open('x') as f:
    json.dump(plan, f, indent=2)
print('Prepared 60 restart-safe tasks with persistent checkpoints.')
