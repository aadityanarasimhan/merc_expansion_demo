# Steps to generate the recombination map

The provided [jupyter notebook](recombination_pyrho.html) contains the steps used to estimate recombination rates using pyrho. 

We used population size trajectories inferred in our main SMC++ run at [../SMC](../SMC/steps_smcpp.md). 

We used the recommended steps as detailed in the documentation here: [https://github.com/popgenmethods/pyrho]([url](https://github.com/popgenmethods/pyrho)). 

Overall, the NL (Wageningen) map was the one which was correlated strongest with all other populations, and we perform all further analysis using this map. A brief look at per-base recombination rate patterns is given below

```
import numpy as np
import matplotlib.pyplot as plt
import csv
from statsmodels.nonparametric.smoothers_lowess import lowess

WINDOW = 100_000
LOESS_FRAC = 0.3

chr_map = {
    "NC_065570.1": "chrX",
    "NC_065571.1": "chr2",
    "NC_065572.1": "chr3",
    "NC_065573.1": "chr4",
    "NC_065574.1": "chr5",
    "NC_065575.1": "chr6",
    "NC_065576.1": "chr7",
    "NC_065577.1": "chr8",
}

colors = {"odd": "#2c7fb8", "even": "#7fcdbb"}

with open("recombmaps") as f:
    rmaps = [line.strip() for line in f if line.strip()]

chroms = []
csv_rows = []
for path in rmaps:
    acc = path.split("/")[-1].replace("second_pyrho_", "").replace("_NL_100bp.rmap", "")
    name = chr_map.get(acc, acc)
    if name == "chrX":
        continue

    starts, ends, rates = [], [], []
    with open(path) as fh:
        for line in fh:
            s, e, r = line.split()
            starts.append(int(s)); ends.append(int(e)); rates.append(float(r))
    starts = np.array(starts); ends = np.array(ends); rates = np.array(rates)

    chrom_len = ends.max()
    n_win = int(np.ceil(chrom_len / WINDOW))
    win_rate = np.full(n_win, np.nan)

    for w in range(n_win):
        w0, w1 = w * WINDOW, (w + 1) * WINDOW
        ov = np.minimum(ends, w1) - np.maximum(starts, w0)
        mask = ov > 0
        if mask.any():
            win_rate[w] = np.sum(rates[mask] * ov[mask]) / np.sum(ov[mask])
        csv_rows.append([name, acc, w0, w1, win_rate[w]])

    chroms.append((name, win_rate))

# combined CSV
with open("recomb_rate_100kb.csv", "w", newline="") as out:
    writer = csv.writer(out)
    writer.writerow(["chrom", "accession", "win_start", "win_end", "rate"])
    writer.writerows(csv_rows)
print("Wrote recomb_rate_100kb.csv")

# combined genome-wide plot with alternating colours + LOESS per chromosome
fig, ax = plt.subplots(figsize=(16, 4))

offset = 0
xticks, xlabels = [], []
for i, (name, wr) in enumerate(chroms):
    xpos = offset + np.arange(len(wr)) * WINDOW / 1e6
    ax.plot(xpos, wr, lw=0.5, color=colors["even" if i % 2 else "odd"], alpha=0.5)

    ok = ~np.isnan(wr)
    if ok.sum() > 5:
        xf, yf = xpos[ok], wr[ok]
        sm = lowess(yf, xf, frac=LOESS_FRAC, return_sorted=True)
        ax.plot(sm[:, 0], sm[:, 1], color="black", lw=1.2)

    span = len(wr) * WINDOW / 1e6
    xticks.append(offset + span / 2)
    xlabels.append(name)
    offset += span

ax.set_xticks(xticks)
ax.set_xticklabels(xlabels)
ax.set_ylabel("Recombination rate (r/bp)")
ax.set_xlabel("Chromosome")
ax.set_title("Recombination rate in 100 kb windows (genome-wide, LOESS)")
ax.margins(x=0)
fig.tight_layout()
fig.savefig("recomb_rate_100kb.png", dpi=200, bbox_inches="tight")
print("Wrote recomb_rate_100kb.png")
```
The resulting plot looks like:
<img width="3179" height="781" alt="recomb_rate_100kb" src="https://github.com/user-attachments/assets/b310b4f3-8891-4d3f-9b92-af6e33bda503" />
Here, we plot the per base recombination rate (in units of 10^{-7}), with the solid black lines showing LOESS smoothed lines. 

