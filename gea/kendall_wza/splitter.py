import argparse 
import os
import sys

parser = argparse.ArgumentParser()

parser.add_argument('-sf','--sample_file', metavar='', help='sample file with 2 cols sample_id and pop_id to split samples by pop. no header', type =str,nargs=1)
parser.add_argument('-o','--output', metavar='', help='output stem',type=str,nargs=1)
arguments = parser.parse_args()

splitter = {}
with open(arguments.sample_file[0], "rt") as file:
    for line in file: 
        parts = line.split()
        if len(parts) < 2:
            continue
        sample, pop = parts[0], parts[1]
        splitter.setdefault(pop, []).append(sample)

for key in splitter.keys():
    with open("results/" + key + "." + arguments.output[0], "w") as file:
        for sample in splitter[key]:
            file.write(sample + "\n")
