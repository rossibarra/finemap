#!/usr/bin/env python3
"""Build restart-safe task metadata for the density10 experiment on Farm."""
import json
from pathlib import Path

root = Path.cwd().resolve()
inputs = root / 'inputs'
tasks = json.loads((inputs / 'tasks.json').read_text())
plan = []
for task in tasks:
    condition = task['condition']
    folder = inputs / condition
    destination = root / 'success' / 'factorial' / condition
    destination.mkdir(parents=True, exist_ok=True)
    plan.append(dict(kind='factorial', condition=condition,
                     replicate=task['replicate'], task=task['task_id'],
                     source_folder=str(folder), config=str(folder / 'parameters.json'),
                     tasks_file=str(inputs / 'tasks.json'),
                     driver=str(root / 'scripts' / 'slim_density10_checkpoint.py')))
with (root / 'recovery_plan.json').open('x') as handle:
    json.dump(plan, handle, indent=2)
print('Prepared 90 restart-safe tasks; completed outputs go to success/factorial.')
