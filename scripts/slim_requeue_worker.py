#!/usr/bin/env python3
"""Restart from generation one in fresh attempt directories; preserve all attempts."""
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

root = Path.cwd()
plan = json.loads((root / "recovery_plan.json").read_text())
if len(sys.argv) > 1 and sys.argv[1] == "--check":
    for task in plan:
        for name in ["genes.bed", "genes.slim.tsv", "recombination.bed", "recombination.slim.tsv"]:
            assert (Path(task["source_folder"]) / name).is_file()
        assert Path(task["config"]).is_file()
        assert Path(task["driver"]).is_file()
        if task.get("tasks_file"):
            tasks = json.loads(Path(task["tasks_file"]).read_text())
            assert tasks[task["task"]]["condition"] == task["condition"]
            assert tasks[task["task"]]["replicate"] == task["replicate"]
    print(f"Validated {len(plan)} recovery tasks.", flush=True)
    sys.exit(0)

task = plan[int(os.environ["SLURM_ARRAY_TASK_ID"])]
stem = f"replicate_{task['replicate']:02d}"
destination = root / "success" / task["kind"] / task["condition"]
destination.mkdir(parents=True, exist_ok=True)
if all((destination / f"{stem}.{ext}").is_file() for ext in ["tsv", "qc.json"]):
    print("Already completed; no rerun needed.", flush=True)
    sys.exit(0)

attempts = root / "attempts"
attempts.mkdir(exist_ok=True)
label = f"{os.environ['SLURM_ARRAY_JOB_ID']}_{os.environ['SLURM_ARRAY_TASK_ID']}_restart{os.environ.get('SLURM_RESTART_COUNT','0')}_"
attempt = Path(tempfile.mkdtemp(prefix=label, dir=attempts))
folder = attempt / task["condition"]
folder.mkdir()
for name in ["genes.bed", "genes.slim.tsv", "recombination.bed", "recombination.slim.tsv"]:
    shutil.copy2(Path(task["source_folder"]) / name, folder / name)
if task["kind"] == "factorial":
    shutil.copy2(task["config"], folder / "parameters.json")
    shutil.copy2(task["tasks_file"], attempt / "tasks.json")
else:
    shutil.copy2(task["config"], attempt / "parameters.json")
print(f"Starting {task['kind']} {task['condition']} replicate {task['replicate']}; attempt={attempt}", flush=True)
subprocess.run([sys.executable, "-u", task["driver"], "run", "--out", str(attempt),
                "--task", str(task["task"])], check=True)
for ext in ["tsv", "qc.json", "trees", "log"]:
    source = folder / f"{stem}.{ext}"
    assert source.is_file(), source
    target = destination / source.name
    # Publishing is idempotent if requeued after the simulation already finished.
    if not target.exists() and not target.is_symlink():
        target.symlink_to(source)
print("Completed and published:", destination / f"{stem}.tsv", flush=True)
