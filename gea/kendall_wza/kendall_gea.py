#!/usr/bin/env python3
"""
Vectorised Kendall tau-b between per-population allele frequency and
environmental covariates.

Inputs
  --geno        BayPass genotype file: one row per SNP, two allele-count
                columns per population (space separated), populations in
                pop_names_order
  --positions   CHROM<TAB>POS, row-aligned with the genotype file
  --pop_order   population names, one per line (genotype column order)
  --covariates  BayPass covariate file: one row per covariable, one column
                per population (same order as the genotype file)
  --vars        1-based row numbers of the covariables to test

Output, one TSV per variable: <outprefix>_bio<var>.tsv
  CHROM  POS  av.maf  kendall_tau  kendall_p

tau-b and its p-value follow the asymptotic (normal) test with the tie
correction for both variables, as in scipy.stats.kendalltau(method="asymptotic").
"""
import argparse
import sys
import numpy as np
import pandas as pd
from scipy.stats import norm


def tie_sums(M):
    """For each row of M (m x n), sums over tie groups of size u of
    u(u-1), u(u-1)(2u+5), u(u-1)(u-2).
    Uses per-element tie counts c: summing f(c)/... over elements of a group of
    size u gives u * (u-1) etc. directly, e.g. sum_elements (c-1) = sum_groups u(u-1)."""
    c = (M[:, :, None] == M[:, None, :]).sum(axis=2).astype(np.float64)
    s1 = (c - 1).sum(axis=1)
    s2 = ((c - 1) * (2 * c + 5)).sum(axis=1)
    s3 = ((c - 1) * (c - 2)).sum(axis=1)
    return s1, s2, s3


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--geno", required=True)
    ap.add_argument("--positions", required=True)
    ap.add_argument("--pop_order", required=True)
    ap.add_argument("--covariates", required=True)
    ap.add_argument("--vars", required=True, nargs="+", type=int)
    ap.add_argument("--outprefix", required=True)
    ap.add_argument("--chunk", type=int, default=50000)
    args = ap.parse_args()

    # ---- inputs and alignment checks ----
    pops = [l.strip() for l in open(args.pop_order) if l.strip()]
    npop = len(pops)

    geno = pd.read_csv(args.geno, sep=r"\s+", header=None, dtype=np.int32).to_numpy()
    if geno.shape[1] != 2 * npop:
        sys.exit(f"genotype file has {geno.shape[1]} columns, expected {2 * npop}")

    pos = pd.read_csv(args.positions, sep="\t", header=None, names=["CHROM", "POS"],
                      dtype={"CHROM": str, "POS": np.int64})
    if len(pos) != geno.shape[0]:
        sys.exit(f"positions ({len(pos)}) and genotype rows ({geno.shape[0]}) differ")

    cov = np.loadtxt(args.covariates, ndmin=2)
    if cov.shape[1] != npop:
        sys.exit(f"covariate file has {cov.shape[1]} columns, expected {npop}")
    for v in args.vars:
        if not 1 <= v <= cov.shape[0]:
            sys.exit(f"variable {v} out of range (covariate file has {cov.shape[0]} rows)")

    # ---- frequencies (same allele in every pop, not folded) and av.maf ----
    a1 = geno[:, 0::2].astype(np.float64)
    a2 = geno[:, 1::2].astype(np.float64)
    del geno
    n = a1 + a2
    with np.errstate(invalid="ignore", divide="ignore"):
        freq = a1 / n
        maf_pop = np.minimum(a1, a2) / n
    av_maf = np.minimum(a1.sum(axis=1), a2.sum(axis=1)) / n.sum(axis=1)   # global MAF from pooled counts
    del a1, a2, n, maf_pop

    keep = ~np.isnan(freq).any(axis=1)            # drop SNPs with a population lacking data
    print(f"{(~keep).sum()} of {len(keep)} SNPs dropped (population with no data)")
    freq, av_maf = freq[keep], av_maf[keep]
    pos = pos.loc[keep].reset_index(drop=True)
    m = freq.shape[0]

    # ---- pair indices and per-covariate quantities ----
    i_idx, j_idx = np.triu_indices(npop, 1)
    n0 = npop * (npop - 1) / 2.0
    v0 = npop * (npop - 1) * (2 * npop + 5)

    env = {}
    for v in args.vars:
        x = cov[v - 1]
        sx = np.sign(x[i_idx] - x[j_idx]).astype(np.float32)
        xs = [s[0] for s in tie_sums(x[None, :])]
        env[v] = (sx, xs)

    tau = {v: np.empty(m) for v in args.vars}
    pval = {v: np.empty(m) for v in args.vars}

    # ---- chunked computation; SNP-side quantities shared across variables ----
    for start in range(0, m, args.chunk):
        end = min(start + args.chunk, m)
        F = freq[start:end]
        SF = np.sign(F[:, i_idx] - F[:, j_idx]).astype(np.float32)   # SNPs x pairs
        ys = tie_sums(F)
        n2 = ys[0] / 2.0                                              # tied pairs in y

        for v in args.vars:
            sx, xs = env[v]
            n1 = xs[0] / 2.0                                          # tied pairs in x
            S = (SF @ sx).astype(np.float64)                          # concordant - discordant
            with np.errstate(invalid="ignore", divide="ignore"):
                t = S / np.sqrt((n0 - n1) * (n0 - n2))
                var = ((v0 - xs[1] - ys[1]) / 18.0
                       + xs[0] * ys[0] / (2.0 * npop * (npop - 1))
                       + xs[2] * ys[2] / (9.0 * npop * (npop - 1) * (npop - 2)))
                z = S / np.sqrt(var)
            tau[v][start:end] = t
            pval[v][start:end] = 2 * norm.sf(np.abs(z))

        print(f"processed SNPs {start + 1}-{end} of {m}", flush=True)

    # ---- write one file per variable ----
    for v in args.vars:
        out = pos.copy()
        out["av.maf"] = av_maf
        out["kendall_tau"] = tau[v]
        out["kendall_p"] = pval[v]
        ok = np.isfinite(out["kendall_tau"]) & np.isfinite(out["kendall_p"])
        out = out.loc[ok]
        fn = f"{args.outprefix}_bio{v}.tsv"
        out.to_csv(fn, sep="\t", index=False, float_format="%.6g")
        print(f"bio{v}: {len(out)} SNPs written ({(~ok).sum()} undefined tau dropped); "
              f"min p = {out['kendall_p'].min():.3g}; "
              f"fraction p < 0.05 = {(out['kendall_p'] < 0.05).mean():.3f} -> {fn}")


if __name__ == "__main__":
    main()
