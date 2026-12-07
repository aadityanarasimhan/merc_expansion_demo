import argparse
import numpy as np

parser = argparse.ArgumentParser()
parser.add_argument('-vcf', '--vcf_file', metavar='', type=str, nargs=1)
parser.add_argument('-o', '--output', metavar='', type=str, nargs=1)
args = parser.parse_args()

vcf_path = args.vcf_file[0]
out_stem = args.output[0]

sample_names = None
hap1_cols = []   # list of np.uint8 arrays, one per SNP
hap2_cols = []
list_positions = []

with open(vcf_path, 'rt') as f:
    for line in f:
        if line.startswith("##"):
            continue
        cols = line.rstrip('\n').split('\t')
        if line.startswith("#CHROM"):
            sample_names = cols[9:]
            continue
        chrom, pos = cols[0], cols[1]
        list_positions.append(chrom + "," + pos)
        gts = cols[9:]
        # first and last char of each genotype field
        hap1_cols.append(np.frombuffer(
            "".join(g[0] for g in gts).encode('ascii'), dtype=np.uint8))
        hap2_cols.append(np.frombuffer(
            "".join(g[-1] for g in gts).encode('ascii'), dtype=np.uint8))
        
print("finished loop")

# shape: (n_SNPs, n_samples)
h1 = np.array(hap1_cols, dtype=np.uint8)
h2 = np.array(hap2_cols, dtype=np.uint8)

n_SNPs = h1.shape[0]
n_samples = h1.shape[1]

# interleave haplotypes per individual -> rows are haplotypes
# transpose to (n_samples, n_SNPs) then stack
h1_t = h1.T  # (n_samples, n_SNPs)
h2_t = h2.T

# sort by sample name
order = np.argsort(sample_names, kind='stable')
sample_names = np.array(sample_names)[order]
h1_t = h1_t[order]
h2_t = h2_t[order]

# interleave: ind0_hap1, ind0_hap2, ind1_hap1, ...
matrix_res = np.empty((n_samples * 2, n_SNPs), dtype=np.uint8)
matrix_res[0::2] = h1_t
matrix_res[1::2] = h2_t

n_hap = n_samples * 2

pos_line = "P " + " ".join(p.split(",")[1] for p in list_positions)

with open(out_stem + ".hap_file", 'w') as file:
    file.write(f"{n_hap}\n{n_SNPs}\n{pos_line}\n")
    # write each row as bytes -> chars; uint8 values are ASCII '0'/'1'
    for row in matrix_res:
        file.write(row.tobytes().decode('ascii') + '\n')

with open(out_stem + ".id_file", 'w') as file:
    file.write('\n'.join(map(str, sample_names)))

with open(out_stem + ".pos_file", 'w') as file:
    file.write('\n'.join(list_positions))