"""Draw a seeded random focal set of M SNPs from a PhiTE position file.

Usage: phite_sample_focal.py IN.pos OUT.pos M SEED
Output keeps the input's genomic order.
"""
import sys
from pathlib import Path

import numpy as np

src, dst, m, seed = Path(sys.argv[1]), Path(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
assert not dst.exists(), f"{dst} exists"
lines = [line for line in src.read_text().splitlines() if line.strip()]
if m > len(lines):
    raise SystemExit(f"{src} has {len(lines)} SNPs, fewer than M={m}")
pick = np.sort(np.random.default_rng(seed).choice(len(lines), m, replace=False))
dst.write_text("".join(lines[i] + "\n" for i in pick))
print(f"{dst}: {m} of {len(lines)} from {src} (seed {seed})")
