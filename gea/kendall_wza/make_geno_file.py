import argparse
import sys

parser = argparse.ArgumentParser()

#parser.add_argument('-i','--input_file', metavar='', help='input of txt files with AN AC per SNP, pop specific', type =str,nargs=1)
parser.add_argument('-o','--output', metavar='', help='output file for the genotype file req by baypass',type=str,nargs=1)
arguments = parser.parse_args()

data=sys.stdin.read()

geno = []
for line in data.split("\n")[:-1]:
    fields = line.split("\t")
    # fields: CHROM POS REF ALT AC AN  (from bcftools)
    AC = int(fields[4])
    AN = int(fields[5])
    geno.append([str(AN - AC), str(AC)])  # ref count, alt count

with open(arguments.output[0], 'w') as file:
	for i in geno:
		file.write(str(" ".join(i)) + "\n")