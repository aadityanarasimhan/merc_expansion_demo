#!/usr/bin/env python3
"""
Prepare Kendall tau-b output for WZA: add CHR (linkage-group label),
window label (fixed bp windows within chromosome) and cumulative position.

Input  : CHROM POS av.maf kendall_tau kendall_p   (TSV from kendall_gea.py)
Output : same columns + CHR, window, POS.cum      (CSV)
"""
import argparse
import numpy as np
import pandas as pd

# RefSeq accession -> chromosome label (same mapping as the BayPass pipeline)
CHR_MAP = {
    "NC_065570.1": "X", "NC_065571.1": "2", "NC_065572.1": "3", "NC_065573.1": "4",
    "NC_065574.1": "5", "NC_065575.1": "6", "NC_065576.1": "7", "NC_065577.1": "8",
}
CHR_ORDER = ["X", "2", "3", "4", "5", "6", "7", "8"]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input", required=True)
    ap.add_argument("--window", type=int, required=True)
    ap.add_argument("--output", required=True)
    args = ap.parse_args()

    d = pd.read_csv(args.input, sep="\t", dtype={"CHROM": str})

    d["CHR"] = d["CHROM"].map(CHR_MAP)
    n_drop = d["CHR"].isna().sum()
    d = d.dropna(subset=["CHR"])
    print(f"{n_drop} SNPs on unmapped contigs dropped; {len(d)} retained")

    # order chromosomes X,2..8 and positions within them
    d["CHR"] = pd.Categorical(d["CHR"], categories=CHR_ORDER, ordered=True)
    d = d.sort_values(["CHR", "POS"])

    # cumulative position: offset each chromosome by the summed max POS of the previous ones
    max_pos = d.groupby("CHR", observed=True)["POS"].max()
    offset = max_pos.cumsum().shift(fill_value=0)
    d["CHR"] = d["CHR"].astype(str)
    offset.index = offset.index.astype(str)
    d["POS.cum"] = d["POS"] + d["CHR"].map(offset).astype(np.int64)

    # window label, e.g. "3_window_167"
    d["window"] = d["CHR"] + "_window_" + (d["POS"] // args.window).astype(str)

    d.to_csv(args.output, index=False)
    n_win = d["window"].nunique()
    print(f"{n_win} windows; median SNPs per window = "
          f"{d.groupby('window').size().median():.0f} -> {args.output}")


if __name__ == "__main__":
    main()