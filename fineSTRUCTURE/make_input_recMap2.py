#!/usr/bin/env python3
"""
Convert a pyrho recombination map (pos1, pos2, per-bp rate r) into the
recombination input format expected by fineSTRUCTURE / ChromoPainter.

fineSTRUCTURE expects, per chromosome:
    start.pos recom.rate.perbp
one line per SNP, where recom.rate.perbp is the average per-base
recombination rate in the interval between this SNP and the NEXT SNP.
The last SNP of each chromosome gets -9 (chromosome-end signifier).

Algorithm (per chromosome):
  1. From the pyrho map, build a cumulative genetic-distance function
     Because pyrho gives a constant rate r_i over each interval 
     [a_i, b_i), G is piecewise linear and we can interpolate it 
     at arbitrary positions with np.interp.
  2. G(snp_{k+1}) - G(snp_k) is the total genetic distance between two
     consecutive SNPs. Dividing by their physical distance gives the
     average per-bp rate -- identical to the weighted average the original
     loop computed, but in O(N) vectorized instead of O(N*M).
"""

import argparse
import csv
import numpy as np

chromosomes = [
    'NC_065570.1',
    'NC_065571.1',
    'NC_065572.1',
    'NC_065573.1',
    'NC_065574.1',
    'NC_065575.1',
    'NC_065576.1',
    'NC_065577.1',
]


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument('-rml', '--recomb_maplist', metavar='', required=True,
                   help='file listing one pyrho map path per chromosome '
                        '(same order as the chromosome list)')
    p.add_argument('-p', '--positions', metavar='', required=True,
                   help='CSV of SNP positions: chr,pos (one per line)')
    p.add_argument('-o', '--output', metavar='', required=True,
                   help='output prefix; writes <prefix>_cp_rec_file.txt')
    return p.parse_args()


def build_cumulative_map(map_path):
    """Read a pyrho map (pos1<TAB>pos2<TAB>rate) and return arrays that
    interpolate cumulative genetic distance at any position.

    Returns:
        edges : 1D array of breakpoint positions (length n+1)
        cum   : 1D array of cumulative genetic distance at each breakpoint
    """
    starts, ends, rates = [], [], []
    with open(map_path) as f:
        for row in csv.reader(f, delimiter='\t'):
            if not row or len(row) < 3:
                continue
            starts.append(float(row[0]))
            ends.append(float(row[1]))
            rates.append(float(row[2]))

    starts = np.asarray(starts, dtype=np.float64)
    ends = np.asarray(ends, dtype=np.float64)
    rates = np.asarray(rates, dtype=np.float64)

    # genetic length contributed by each interval
    seg_len = (ends - starts) * rates
    # breakpoints: every interval start, plus the final end
    edges = np.concatenate([starts, ends[-1:]])
    # cumulative distance at each breakpoint (0 at the first start)
    cum = np.concatenate([[0.0], np.cumsum(seg_len)])
    return edges, cum


def cumulative_at(edges, cum, positions):
    """Genetic distance from the map start up to each position (vectorized).
    np.interp clamps outside the map range, which is the sensible behavior
    for SNPs sitting just outside the mapped span."""
    return np.interp(positions, edges, cum)


def main():
    args = parse_args()

    with open(args.recomb_maplist) as f:
        map_list = [line.rstrip('\n') for line in f if line.strip()]

    # group SNP positions by chromosome, preserving order
    snps_by_chr = {c: [] for c in chromosomes}
    with open(args.positions) as f:
        for row in csv.reader(f):
            chrom, bp = row[0], row[1]
            snps_by_chr[chrom].append(int(bp))

    out_path = args.output + '_cp_rec_file.txt'
    with open(out_path, 'w') as out:
        out.write('start.pos recom.rate.perbp\n')   # single header for the file

        for idx, chrom in enumerate(chromosomes):
            positions = np.asarray(snps_by_chr[chrom], dtype=np.float64)
            if positions.size == 0:
                continue

            edges, cum = build_cumulative_map(map_list[idx])

            # cumulative genetic distance at each SNP
            g = cumulative_at(edges, cum, positions)

            # distance to the NEXT snp
            phys = np.diff(positions)                 # bp between consecutive SNPs
            gen = np.diff(g)                          # genetic dist between them
            with np.errstate(divide='ignore', invalid='ignore'):
                rates = np.where(phys > 0, gen / phys, 0.0)

            # write: every SNP except the last gets its forward rate
            for pos, rate in zip(positions[:-1].astype(np.int64), rates):
                out.write(f'{pos} {rate:.10f}\n')
            # last SNP of the chromosome -> -9
            out.write(f'{int(positions[-1])} -9\n')

    print(f'wrote {out_path}')


if __name__ == '__main__':
    main()