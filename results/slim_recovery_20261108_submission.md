# Recovery submission, November 8, 2026

Host `farm`, user `jri`, account `jrigrp`, partition `low`.
Directory: `/quobyte/jrigrp/jri/finemap_recovery_20261108`.

- Recovery array: **40548797**, ten tasks, 32 GB and one CPU each, 48-hour limit.
- Automatic requeue explicitly enabled; verified `Requeue=1` from Slurm.
- No checkpoints. A requeued task starts from generation one in a fresh attempt
  directory with the original seed and parameters. Previous attempt files are preserved.
- Factorial source tasks: **40543166_0, 5, 6, 7, 8, 9, 10, 11, 12**,
  corresponding to recovery indices 0–8 in the listed order.
- Original source task: **40542495_10** (hotspot replicate 1), recovery index 9.
- Original final plot: **40548798**, waits for recovery task 9.
- Factorial final plot: **40548799**, waits for original factorial array to end
  and all recovery tasks to succeed. Missing results cause an error, not partial plots.
- Obsolete factorial plotting job 40543167 was cancelled and replaced.

Remote `recovery_plan.json` records exact source paths and task mappings.
Completed recovery files are published under `success/`; original and recovered
data are combined through new read-only input links under `assembled/`.
Final plots will appear under `approved_original/` and `approved_factorial/`.

Previously running factorial jobs retain their old submission settings; the new
restart-safe wrapper and requeue setting apply to the ten replacements.

Repository rule added to AGENTS.md, backed up to AGENTS.md.bak, and committed
as `ab7ae14`: never use `--no-requeue` unless explicitly requested; explain and
ask first if there is a reason to disable requeueing.
