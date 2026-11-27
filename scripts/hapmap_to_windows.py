#!/usr/bin/env python3
"""Interpolate a HapMap-format genetic map onto uniform windows, FineMap-BED style.

Input columns (header line, whitespace separated): Chromosome, Position (bp),
Rate (cM/Mb, unused), Map (cM). Cumulative cM is linearly interpolated at each
window edge; a window's rate is its cM span per Mb. Windows not wholly inside
the span of a chromosome's markers get NA for cM and rate, rather than an
extrapolated value.

Chromosome names are reduced to the first integer they contain and written as
'<prefix><n>' (default 'chr'), so 'chr.1.combined.snp.te.sorted' becomes
'chr1'. Windows tile each chromosome from 0 using lengths from a FASTA index.

Output columns: chrom, start, end, cM_start, cM_end, cM_per_Mb (no header),
the format read by pi_vs_recombination.py and haploid_pi.py.

  python scripts/hapmap_to_windows.py --hapmap all.chr.hapmap \
      --fai Zm-B73-REFERENCE-NAM-5.0.fa.gz.fai --window 100000 --out nam_windows.bed
"""
import argparse
import re
import sys

import numpy as np


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--hapmap", required=True)
    ap.add_argument("--fai", required=True, help="FASTA index giving chromosome lengths")
    ap.add_argument("--window", type=int, default=100_000)
    ap.add_argument("--prefix", default="chr")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    markers = {}
    with open(a.hapmap) as fh:
        next(fh)
        for line in fh:
            f = line.split()
            if not f:
                continue
            m = re.search(r"\d+", f[0])
            if not m:
                sys.exit(f"no chromosome number in {f[0]!r}")
            markers.setdefault(f"{a.prefix}{int(m.group())}", []).append((int(f[1]), float(f[3])))
    lengths = {}
    with open(a.fai) as fh:
        for line in fh:
            f = line.split("\t")
            lengths[f[0]] = int(f[1])

    n_na = n_win = 0
    with open(a.out, "w") as out:
        for chrom in sorted(markers, key=lambda c: int(re.search(r"\d+", c).group())):
            if chrom not in lengths:
                sys.exit(f"{chrom} not in {a.fai}")
            pos, cm = np.array(markers[chrom]).T
            if np.any(np.diff(pos) <= 0) or np.any(np.diff(cm) < 0):
                sys.exit(f"{chrom}: positions must increase and cM must not decrease")
            edges = np.r_[np.arange(0, lengths[chrom], a.window), lengths[chrom]]
            cm_edge = np.interp(edges, pos, cm)
            inside = (edges[:-1] >= pos[0]) & (edges[1:] <= pos[-1])
            for s, e, c0, c1, ok in zip(edges[:-1], edges[1:], cm_edge[:-1], cm_edge[1:], inside):
                n_win += 1
                if ok:
                    rate = (c1 - c0) / (e - s) * 1e6
                    out.write(f"{chrom}\t{s}\t{e}\t{c0:.6f}\t{c1:.6f}\t{rate:.6f}\n")
                else:
                    n_na += 1
                    out.write(f"{chrom}\t{s}\t{e}\tNA\tNA\tNA\n")
            print(f"{chrom}: {len(pos)} markers, {cm[-1] - cm[0]:.1f} cM, "
                  f"{pos[0]:,}-{int(pos[-1]):,} bp", file=sys.stderr)
    print(f"wrote {a.out}: {n_win} windows, {n_na} outside the marker span (NA)", file=sys.stderr)


if __name__ == "__main__":
    main()
