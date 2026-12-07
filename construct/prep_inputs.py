"""
Assemble conStruct inputs from per-population frequency files produced by
compute_pop_freqs.sh, plus the sample metadata for coordinates.

Inputs:
    --freq-dir    directory with one TSV per population: CHROM POS AF AN
    --metadata    sample_metadata.csv (sample_name, population, lat, lon, ...)
    --outdir      where to write freqs.tsv, geoDist.tsv, coords.tsv, pop_order.txt

Missing allele frequencies (bcftools '.' or multiallelic-derived non-numeric
values) are coerced to NaN on read and written as the literal string 'NA'.

Usage:
    python assemble_construct_inputs.py \
        -f construct_inputs/pop_freqs \
        -m sample_metadata.csv \
        -o construct_inputs
"""
import argparse
import glob
import os
import numpy as np
import pandas as pd
from math import radians, sin, cos, asin, sqrt


def haversine_km(lon1, lat1, lon2, lat2):
    lon1, lat1, lon2, lat2 = map(radians, [lon1, lat1, lon2, lat2])
    dlon = lon2 - lon1
    dlat = lat2 - lat1
    a = sin(dlat / 2) ** 2 + cos(lat1) * cos(lat2) * sin(dlon / 2) ** 2
    return 2 * 6371.0088 * asin(sqrt(a))


def build_geo_dist_matrix(coords_df):
    pops = coords_df.index.tolist()
    n = len(pops)
    D = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            d = haversine_km(
                coords_df.iloc[i]['lon'], coords_df.iloc[i]['lat'],
                coords_df.iloc[j]['lon'], coords_df.iloc[j]['lat'],
            )
            D[i, j] = D[j, i] = d
    return pd.DataFrame(D, index=pops, columns=pops)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('-f', '--freq-dir', required=True,
                    help='dir of per-pop TSVs (CHROM POS AF AN), one per pop')
    ap.add_argument('-m', '--metadata', required=True)
    ap.add_argument('-o', '--outdir', required=True)
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)

    # ---- read per-pop freq files into a single DataFrame ----
    files = sorted(glob.glob(f"{args.freq_dir}/*.tsv"))
    if not files:
        raise SystemExit(f"no .tsv files in {args.freq_dir}")
    print(f"found {len(files)} population freq files")

    pop_series = {}
    for fp in files:
        pop = os.path.basename(fp).replace('.tsv', '')
        # read everything as string first, then coerce -- this guarantees that
        # bare '.', multiallelic '0.5,0.2', whitespace, etc. all become NaN
        # rather than silently surviving as objects.
        df = pd.read_csv(fp, sep='\t', header=None,
                         names=['chrom', 'pos', 'af', 'an'],
                         dtype=str, na_values=['.', 'NA', ''])
        # strip whitespace then coerce AF to numeric; anything non-parseable
        # (e.g. comma-separated multiallelic AF) becomes NaN
        df['af'] = pd.to_numeric(df['af'].str.strip(), errors='coerce')
        df['snp'] = df['chrom'].str.strip() + ':' + df['pos'].str.strip()
        pop_series[pop] = df.set_index('snp')['af']

    pops = sorted(pop_series.keys())
    freq_df = pd.DataFrame({p: pop_series[p] for p in pops}).T   # pops x SNPs

    n_missing = int(freq_df.isna().sum().sum())
    print(f"freq matrix: {freq_df.shape[0]} pops x {freq_df.shape[1]} SNPs")
    print(f"missing entries (NaN): {n_missing} "
          f"({100 * freq_df.isna().mean().mean():.3f}%)")

    # ---- coords + geographic distances ----
    meta = pd.read_csv(args.metadata)
    meta['population'] = meta['population'].astype(str).str.strip()
    coords_df = (meta.groupby('population')[['lon', 'lat']].mean().loc[pops])
    geo_dist = build_geo_dist_matrix(coords_df)

    # ---- write (NaN -> literal 'NA') ----
    freq_df.to_csv(f"{args.outdir}/freqs.tsv", sep='\t', na_rep='NA')
    geo_dist.to_csv(f"{args.outdir}/geoDist.tsv", sep='\t')
    coords_df.to_csv(f"{args.outdir}/coords.tsv", sep='\t')
    with open(f"{args.outdir}/pop_order.txt", 'w') as fh:
        fh.write('\n'.join(pops) + '\n')

    print(f"wrote outputs to {args.outdir}/")


if __name__ == '__main__':
    main()