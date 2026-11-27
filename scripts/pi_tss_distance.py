#!/usr/bin/env python3
"""Pairwise diversity at all callable sites by distance to the nearest TSS.

Streams one haploid all-sites VCF (see haploid_pi.py for the estimator) and
assigns every site with >= 2 calls to its nearest transcription start site, the
5' end of each protein-coding gene's one transcript (canonical, else longest
CDS, as in degenerate_sites.py). Distance is signed by that gene's strand
(negative = upstream) and measured three ways, each to the nearest TSS in that
metric:

  bp  physical distance
  cM  genetic distance under each --map (FineMap-style BED with cM at window
      edges, linearly interpolated); sites or TSSs in NA windows are skipped

Sums of pairwise differences and comparisons (and site counts) are written per
distance bin and per 10 Mb block of the chromosome, so the plotting step can
bootstrap blocks. Output: one .npz per chromosome.

  python scripts/pi_tss_distance.py --vcf combined.1.all_sites.vcf --vcf-chrom-prefix chr \
      --populations pops.txt --gff GFF3 --map nam=nam.bed --map finemap=fm.bed --out chr1.npz
"""
import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from degenerate_sites import pick_transcripts, read_gff  # noqa: E402
from haploid_pi import (load_deletion_correction, open_vcf, parse_header,  # noqa: E402
                        parse_records, read_populations)
from syn_tss_profile import mrna_spans  # noqa: E402

BLOCK = 10_000_000


def read_map(path, chrom):
    """Edges (bp) and cM at edges for one chromosome; NaN where undefined."""
    edges, cm = [], []
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[0].replace("Chr", "chr") != chrom:
                continue
            s, e = int(f[1]), int(f[2])
            c0 = np.nan if f[3] == "NA" else float(f[3])
            c1 = np.nan if f[4] == "NA" else float(f[4])
            edges += [s, e]
            cm += [c0, c1]
    edges, cm = np.array(edges, float), np.array(cm, float)
    order = np.argsort(edges, kind="stable")
    return edges[order], cm[order]


def to_cm(pos, edges, cm):
    """Interpolate cM at 1-based positions; NaN in windows with no defined cM."""
    x = pos - 1
    i = np.clip(np.searchsorted(edges, x, side="right") - 1, 0, len(edges) - 2)
    span = edges[i + 1] - edges[i]
    with np.errstate(invalid="ignore", divide="ignore"):
        out = cm[i] + (cm[i + 1] - cm[i]) * np.where(span > 0, (x - edges[i]) / span, 0)
    return out


def nearest(sorted_x, strand, x):
    """Signed distance from each x to the nearest value of sorted_x (by |d|)."""
    j = np.searchsorted(sorted_x, x)
    lo = np.clip(j - 1, 0, len(sorted_x) - 1)
    hi = np.clip(j, 0, len(sorted_x) - 1)
    pick = np.where(np.abs(x - sorted_x[lo]) <= np.abs(sorted_x[hi] - x), lo, hi)
    d = x - sorted_x[pick]
    return np.where(strand[pick] > 0, d, -d)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--vcf", required=True)
    ap.add_argument("--vcf-chrom-prefix", default="")
    ap.add_argument("--populations", required=True, help="all samples are pooled")
    ap.add_argument("--gff", required=True)
    ap.add_argument("--map", action="append", default=[], help="NAME=windows.bed, repeatable")
    ap.add_argument("--bp-bin", type=int, default=100)
    ap.add_argument("--bp-max", type=int, default=200_000)
    ap.add_argument("--cm-bin", type=float, default=1e-4)
    ap.add_argument("--cm-max", type=float, default=0.5)
    ap.add_argument("--deletion-correction",
                    help="TSV from deletion_pi_correction.py (see haploid_pi.py)")
    ap.add_argument("--chunk-bytes", type=int, default=1 << 24)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    samples_wanted = [s for v in read_populations(a.populations).values() for s in v]
    proc = open_vcf(a.vcf)
    stream = proc.stdout
    samples = parse_header(stream)
    idx = np.array([samples.index(s) for s in samples_wanted])
    maps = dict(m.split("=", 1) for m in a.map)
    correction = load_deletion_correction(a.deletion_correction, len(idx))

    nbp = 2 * (a.bp_max // a.bp_bin)
    ncm = 2 * int(round(a.cm_max / a.cm_bin))
    acc = None
    chrom_raw = chrom = None
    n_lines = 0
    while True:
        lines = stream.readlines(a.chunk_bytes)
        if not lines:
            break
        chrom_raw, pos, codes = parse_records(lines, len(samples), chrom_raw, a.vcf)
        if acc is None:
            chrom = a.vcf_chrom_prefix + chrom_raw
            tx_meta, tx_cds = read_gff(a.gff, {chrom})
            spans = mrna_spans(a.gff, {chrom})
            tss, strand = [], []
            for tx, _, st, _ in pick_transcripts(tx_meta, tx_cds):
                lo, hi = spans[tx]
                tss.append(lo if st == "+" else hi)
                strand.append(1 if st == "+" else -1)
            order = np.argsort(tss)
            tss = np.array(tss, float)[order]
            strand = np.array(strand)[order]
            print(f"{chrom}: {len(tss)} TSSs", file=sys.stderr)
            mapdata = {}
            for name, path in maps.items():
                edges, cm = read_map(path, chrom)
                tcm = to_cm(tss, edges, cm)
                ok = ~np.isnan(tcm)
                o = np.argsort(tcm[ok])
                mapdata[name] = (edges, cm, tcm[ok][o], strand[ok][o])
            nblock = 40
            acc = {"bp": np.zeros((3, nblock, nbp))}
            for name in maps:
                acc[name] = np.zeros((3, nblock, ncm))

        sub = codes[:, idx]
        n = (sub >= 0).sum(1)
        sumsq = np.zeros(len(pos), np.int64)
        for allele in range(int(sub.max()) + 1):
            c = (sub == allele).sum(1)
            sumsq += c * c
        keep = n >= 2
        pos, n, sumsq = pos[keep], n[keep], sumsq[keep]
        diffs = (n * n - sumsq) / 2
        if correction is not None:
            c = correction[len(idx) - n]
            if np.any(np.isnan(c)):
                sys.exit("no deletion correction for some missing counts")
            diffs = diffs / c
        vals = np.stack([diffs, n * (n - 1) / 2, np.ones(len(pos))])
        block = pos // BLOCK

        def add(key, d, width, nbin):
            b = np.floor(d / width).astype(np.int64) + nbin // 2
            ok = (b >= 0) & (b < nbin)
            flat = block[ok] * nbin + b[ok]
            for k in range(3):
                acc[key][k] += np.bincount(flat, weights=vals[k][ok],
                                           minlength=acc[key][k].size).reshape(acc[key][k].shape)

        add("bp", nearest(tss, strand, pos.astype(float)), a.bp_bin, nbp)
        for name, (edges, cm, tcm, tstrand) in mapdata.items():
            scm = to_cm(pos, edges, cm)
            ok = ~np.isnan(scm)
            d = np.full(len(pos), 1e12)  # off the map: lands outside every bin
            d[ok] = nearest(tcm, tstrand, scm[ok])
            add(name, d, a.cm_bin, ncm)
        n_lines += len(lines)
        print(f"  {chrom}: {n_lines:,} records", end="\r", file=sys.stderr)
    if proc.wait() != 0:
        sys.exit(f"gzip failed on {a.vcf}")
    out = {"chrom": np.array(chrom), "bp_bin": a.bp_bin, "cm_bin": a.cm_bin}
    for key, v in acc.items():
        out[key] = v
    np.savez_compressed(a.out, **out)
    print(f"\nwrote {a.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
