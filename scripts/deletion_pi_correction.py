#!/usr/bin/env python3
"""Expected pi inside a neutral derived deletion, relative to theta: c(m, n).

Ramos-Onsins, Ross-Ibarra, Caceres & Ferretti (2026, bioRxiv
10.64898/2026.02.26.708357, section 3.4) show that inside a neutral, single-origin
deletion carried by m of n sampled haplotypes, SNPs are seen only on the n - m
non-deleted haplotypes, and pi computed from those haplotypes is biased below
theta even though it already uses the reduced sample size.

Here c(m, n) = E[pi among the n - m non-deleted haplotypes | m] / theta is
obtained from standard-coalescent genealogies (complete linkage, constant size):
the deletion arises once, on a branch that subtends exactly m sampled leaves,
chosen with probability proportional to branch length; pi among the remaining
leaves is their mean pairwise branch length. Averaging over genealogies,

    c(m, n) = E[ sum_b L_b * Pi_b ] / ( E[ sum_b L_b ] * E[Pi_all] ),

where b runs over branches subtending m leaves, L_b is the branch length, Pi_b
is the mean pairwise distance among leaves not below b, and Pi_all is the mean
pairwise distance among all n leaves (expectation 2 in units of 2N gens... any
consistent unit cancels). c(0, n) = 1.

If every missing call is a derived deletion, dividing each site's pairwise
differences by c(m, n) gives an unbiased ratio-of-sums pi (haploid_pi.py
--deletion-correction).

  python scripts/deletion_pi_correction.py --n 26 --reps 100000 --out c_n26.tsv
"""
import argparse

import msprime
import numpy as np


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--n", type=int, required=True)
    ap.add_argument("--reps", type=int, default=100_000)
    ap.add_argument("--seed", type=int, default=20261120)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    n = a.n
    num = np.zeros(n)   # sum over trees of sum_b L_b * Pi_b, indexed by m
    den = np.zeros(n)   # sum over trees of sum_b L_b
    pi_all = 0.0
    for ts in msprime.sim_ancestry(samples=n, ploidy=1, population_size=1,
                                   num_replicates=a.reps, random_seed=a.seed):
        t = ts.first()
        nodes = np.array([u for u in t.nodes() if u != t.root])
        size = np.array([t.num_samples(u) for u in nodes])
        length = np.array([t.branch_length(u) for u in nodes])
        index = {u: k for k, u in enumerate(nodes)}
        # sum over branches of L_e * s_e * (N - s_e), N = n
        pairs_all = n * (n - 1) / 2
        total = np.sum(length * size * (n - size))
        pi_all += total / pairs_all
        for k, b in enumerate(nodes):
            m = size[k]
            if m >= n - 1:
                continue        # fewer than 2 non-deleted leaves
            keep = n - m
            s = size.copy()
            # leaves below b are removed: branches inside b's subtree get s = 0,
            # branches on the path from b to the root lose m leaves
            inside = np.array([t.is_descendant(u, b) for u in nodes])
            s[inside] = 0
            v = t.parent(b)
            while v != t.root:
                s[index[v]] -= m
                v = t.parent(v)
            pi_b = np.sum(length * s * (keep - s)) / (keep * (keep - 1) / 2)
            num[m] += length[k] * pi_b
            den[m] += length[k]
    pi_all /= a.reps
    with open(a.out, "w") as out:
        out.write("missing\tn\tc\n")
        out.write(f"0\t{n}\t1\n")
        for m in range(1, n - 1):
            c = num[m] / den[m] / pi_all if den[m] > 0 else float("nan")
            out.write(f"{m}\t{n}\t{c:.6f}\n")
    print(open(a.out).read())


if __name__ == "__main__":
    main()
