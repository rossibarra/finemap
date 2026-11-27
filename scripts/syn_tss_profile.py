#!/usr/bin/env python3
"""Empirical synonymous (4D) diversity by distance from the TSS, binned like the
SLiM profile in slim_syn_gene_profile.py.

Each protein-coding gene contributes its one transcript (canonical, else longest
CDS, exactly as degenerate_sites.py picks it). Per-site pairwise differences
and comparisons at 4D (or 0D) sites come from haploid_pi.py --sites-out. A site
is assigned to a gene when it lies inside that transcript's span and within
--max-distance bp downstream of the anchor, measured along the transcript's
strand in genomic bp (introns included, as in the simulations' genomic bins).

Anchors:
  tss  5' end of the mRNA (transcription start; includes the 5' UTR)
  cds  first coding base (start codon); comparable to the simulations, whose
       genes are coding from their first base

Strata, per gene: local recombination rate (window containing the anchor, from
a FineMap-style BED) and gene density (genes whose anchor falls in the same
1 Mb bin), each cut into tertiles over genes with a defined rate. pi in a bin is
sum(diffs) / sum(pairs) pooled over the genes in a stratum; 95% intervals come
from resampling genes with replacement.

  python scripts/syn_tss_profile.py --sites sites_4D_chr*.npz --gff GFF3 \
      --bed windows.bed --anchor tss --out-prefix results/nam_syn_tss
"""
import argparse
import gzip
import os
import sys

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from degenerate_sites import pick_transcripts, read_gff  # noqa: E402

REC_COLORS = ["#3A7CA5", "#8C8C8C", "#B44B40"]


def mrna_spans(path, chroms):
    """{transcript: (start, end)} for protein-coding mRNAs, 1-based inclusive."""
    spans = {}
    with gzip.open(path, "rt") if path.endswith(".gz") else open(path) as fh:
        for line in fh:
            f = line.split("\t")
            if len(f) < 9 or f[2] != "mRNA" or f[0] not in chroms:
                continue
            attrs = dict(kv.split("=", 1) for kv in f[8].strip().split(";") if "=" in kv)
            spans[attrs["ID"]] = (int(f[3]), int(f[4]))
    return spans


def load_sites(paths):
    sites = {}
    for p in paths:
        d = np.load(p)
        for name in d.files:
            if name.endswith("_pos"):
                c = name[:-4]
                order = np.argsort(d[name])
                sites[c] = tuple(np.asarray(d[f"{c}_{k}"])[order] for k in ("pos", "diffs", "pairs"))
    return sites


def window_rate(bed, chrom, pos):
    b = bed[bed.chrom == chrom]
    i = np.searchsorted(b.start.to_numpy(), pos - 1, side="right") - 1
    ok = (i >= 0) & (i < len(b))
    out = np.full(len(pos), np.nan)
    out[ok] = b.rate.to_numpy()[i[ok]]
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sites", nargs="+", required=True, help="haploid_pi.py --sites-out npz files")
    ap.add_argument("--gff", required=True, help="full GFF3 with mRNA and CDS features")
    ap.add_argument("--bed", required=True, help="chrom start end cM_start cM_end cM_per_Mb")
    ap.add_argument("--anchor", choices=["tss", "cds"], default="tss")
    ap.add_argument("--bin", type=int, default=100)
    ap.add_argument("--max-distance", type=int, default=5000)
    ap.add_argument("--n-boot", type=int, default=500)
    ap.add_argument("--seed", type=int, default=20261120)
    ap.add_argument("--label", default="4D (synonymous)")
    ap.add_argument("--out-prefix", required=True)
    a = ap.parse_args()

    sites = load_sites(a.sites)
    chroms = set(sites)
    bed = pd.read_csv(a.bed, sep="\t", header=None, na_values="NA",
                      names=["chrom", "start", "end", "cm0", "cm1", "rate"])
    tx_meta, tx_cds = read_gff(a.gff, chroms)
    spans = mrna_spans(a.gff, chroms)
    nbin = a.max_distance // a.bin

    genes = []
    for tx, chrom, strand, cds in pick_transcripts(tx_meta, tx_cds):
        lo, hi = spans[tx]
        cds_lo, cds_hi = min(s for s, _, _ in cds), max(e for _, e, _ in cds)
        if strand == "+":
            anchor = lo if a.anchor == "tss" else cds_lo
        else:
            anchor = hi if a.anchor == "tss" else cds_hi
        genes.append((tx_meta[tx][0], tx, chrom, strand, lo, hi, anchor))
    genes = pd.DataFrame(genes, columns=["gene", "transcript", "chrom", "strand", "tx_start",
                                         "tx_end", "anchor"]).sort_values(["chrom", "anchor"])

    D = np.zeros((len(genes), nbin))
    P = np.zeros((len(genes), nbin))
    S = np.zeros((len(genes), nbin), dtype=np.int64)
    genes["rate"] = np.nan
    for chrom, g in genes.groupby("chrom"):
        pos, diffs, pairs = sites[chrom]
        genes.loc[g.index, "rate"] = window_rate(bed, chrom, g.anchor.to_numpy())
        for row, r in zip(genes.index.get_indexer(g.index), g.itertuples()):
            if r.strand == "+":
                lo, hi = r.anchor, min(r.tx_end, r.anchor + a.max_distance - 1)
            else:
                lo, hi = max(r.tx_start, r.anchor - a.max_distance + 1), r.anchor
            i0, i1 = np.searchsorted(pos, [lo, hi + 1])
            if i0 == i1:
                continue
            dist = (pos[i0:i1] - r.anchor) if r.strand == "+" else (r.anchor - pos[i0:i1])
            b = dist // a.bin
            D[row] = np.bincount(b, weights=diffs[i0:i1], minlength=nbin)
            P[row] = np.bincount(b, weights=pairs[i0:i1], minlength=nbin)
            S[row] = np.bincount(b, minlength=nbin)

    mb = genes.chrom + ":" + (genes.anchor // 1_000_000).astype(str)
    genes["genes_in_Mb"] = mb.map(mb.value_counts()).to_numpy()
    keep = (genes.rate.notna() & (S.sum(axis=1) > 0)).to_numpy()
    genes, D, P, S = genes[keep].reset_index(drop=True), D[keep], P[keep], S[keep]
    genes["rec_tertile"] = pd.qcut(genes.rate.rank(method="first"), 3, labels=["low", "mid", "high"])
    genes["density_tertile"] = pd.qcut(genes.genes_in_Mb.rank(method="first"), 3,
                                       labels=["sparse", "mid", "dense"])
    print(f"{len(genes):,} genes with sites and a defined rate; "
          f"{int(S.sum()):,} site-gene assignments", file=sys.stderr)

    long = pd.DataFrame({
        "gene": np.repeat(genes.gene.to_numpy(), nbin),
        "distance_start": np.tile(np.arange(nbin) * a.bin, len(genes)),
        "sites": S.ravel(), "diffs": D.ravel(), "pairs": P.ravel()})
    long = long[long.sites > 0]
    genes.to_csv(f"{a.out_prefix}_genes.tsv.gz", sep="\t", index=False)
    long.to_csv(f"{a.out_prefix}_gene_bins.tsv.gz", sep="\t", index=False)

    rng = np.random.default_rng(a.seed)
    rows = []
    strata = [("all", "all", np.ones(len(genes), bool))]
    for dens in ["all", "sparse", "mid", "dense"]:
        for rec in ["low", "mid", "high"]:
            m = np.array(genes.rec_tertile == rec)
            if dens != "all":
                m = m & np.array(genes.density_tertile == dens)
            strata.append((dens, rec, m))
    for dens, rec, m in strata:
        d, p = D[m], P[m]
        n = int(m.sum())
        if n == 0:
            continue
        w = rng.multinomial(n, np.full(n, 1 / n), size=a.n_boot)
        with np.errstate(invalid="ignore", divide="ignore"):
            pi = d.sum(0) / p.sum(0)
            boot = (w @ d) / (w @ p)
        lo, hi = np.nanquantile(boot, [0.025, 0.975], axis=0)
        for j in range(nbin):
            rows.append((dens, rec, n, j * a.bin, (j + 1) * a.bin, int(S[m, j].sum()),
                         pi[j], lo[j], hi[j]))
    summ = pd.DataFrame(rows, columns=["density_tertile", "rec_tertile", "n_genes",
                                       "distance_start", "distance_end", "sites",
                                       "pi", "ci_low", "ci_high"])
    summ.to_csv(f"{a.out_prefix}_summary.tsv", sep="\t", index=False, float_format="%.6g")

    # rate ranges per tertile, for the legend
    rng_txt = genes.groupby("rec_tertile", observed=True).rate.agg(["min", "max"])
    dens_txt = genes.groupby("density_tertile", observed=True).genes_in_Mb.agg(["min", "max"])
    panels = ["all", "sparse", "mid", "dense"]
    titles = {"all": "All genes"} | {k: f"{k.capitalize()} ({dens_txt.loc[k, 'min']}-"
                                        f"{dens_txt.loc[k, 'max']} genes/Mb)"
                                     for k in ["sparse", "mid", "dense"]}
    fig, axes = plt.subplots(1, 4, figsize=(15, 3.8), sharey=True)
    for ax, dens in zip(axes, panels):
        for rec, col in zip(["low", "mid", "high"], REC_COLORS):
            s = summ[(summ.density_tertile == dens) & (summ.rec_tertile == rec)]
            x = (s.distance_start + s.distance_end) / 2000
            lab = (f"{rec} rec ({rng_txt.loc[rec, 'min']:.2f}-{rng_txt.loc[rec, 'max']:.2f} "
                   f"cM/Mb), n={s.n_genes.iloc[0]:,}")
            ax.fill_between(x, s.ci_low, s.ci_high, color=col, alpha=0.2, lw=0)
            ax.plot(x, s.pi, color=col, lw=1.4, label=lab)
        ax.set_title(titles[dens], fontsize=10)
        ax.set_xlabel(f"distance from {'TSS' if a.anchor == 'tss' else 'start codon'} (kb)")
        ax.spines[["top", "right"]].set_visible(False)
        ax.legend(frameon=False, fontsize=7, loc="lower right")
    axes[0].set_ylabel(rf"$\pi$ at {a.label} sites")
    fig.tight_layout()
    fig.savefig(f"{a.out_prefix}.png", dpi=200)
    fig.savefig(f"{a.out_prefix}.pdf")
    print(f"wrote {a.out_prefix}.png/.pdf, _summary.tsv, _genes.tsv.gz, _gene_bins.tsv.gz",
          file=sys.stderr)


if __name__ == "__main__":
    main()
