# Checkpointing enabled for future density10 restarts

Farm array: 40554975. Remote root:
`/quobyte/jrigrp/jri/finemap_factorial_density10_20261108`.

The remote `scripts/slim_factorial_density10.py` entrypoint now invokes
`slim_density10_checkpoint.py`. Its previously uploaded source hash was checked
before replacement; its original code is preserved as
`scripts/slim_factorial_density10_precheckpoint.py`. Existing Python and SLiM
processes were not interrupted or changed. The existing Slurm worker and
recovery plan remain unchanged. Future starts of that worker use checkpointing.

The first restart still starts at generation one if it has no checkpoint.
Thereafter, the simulation runs in 1000-generation segments, saving the entire
population and tree sequence at late() boundaries, to the original absolute
endpoint of 50000 generations. All biological parameters and input maps are
unchanged. Persistent checkpoints are under
`checkpoints_density10_v1/<condition>/replicate_XX/tick_*`.
Each complete bundle contains state.trees and manifest.json with input/model
fingerprints, tick, software version, and tree checksum. Publication uses an
atomic directory rename. Unpublished partial directories are ignored, and a
corrupt latest checkpoint falls back to an older valid one. Incompatible
inputs or no remaining valid checkpoints cause a failure rather than silently
starting again. All checkpoint bundles are retained; no prior data are deleted.
A per-replicate file lock prevents concurrent checkpoint writers.

Randomness uses stable SHA256-derived segment seeds, independent of restart
count. Checkpoint-enabled interrupted/restarted and uninterrupted segmented
runs were exactly equal in tree tables excluding provenance and in the final
diversity table in the reduced-model test. This does not claim the original
non-checkpointed trajectory is reproduced. Production-scale I/O overhead has
not yet been measured. Initial parameters.json files retain the original
submission metadata; checkpoint manifests and per-run QC record the new
runtime behavior.

Validation on Farm SLiM 5.0:
- All nine reduced treatments completed checkpointed simulation and diversity analysis.
- A real SIGKILL after the first committed checkpoint followed by a new-process
  restart preserved exact tree-table and diversity output equality.
- A truncated latest checkpoint fell back to the previous valid checkpoint;
  an unpublished partial bundle was ignored.
- A changed map fingerprint was rejected.
- A final checkpoint was reused without rerunning simulation, allowing analysis
  to complete in a new attempt directory.

Test script: scripts/test_slim_density10_checkpoint.py.
Temporary validation artifacts: /tmp/finemap-checkpoint-validation-wud7z5t3 on Farm.
No production jobs were cancelled, manually restarted, or submitted.
