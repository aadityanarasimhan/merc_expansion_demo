import os
import csv
import argparse

'''
This script will collapse recombination maps to longer intervals with 
the same recomb rate in the order of 1e-16, as the minimum dist in 
finestructure (in Morgans) is 1e-15
'''
parser = argparse.ArgumentParser()

parser.add_argument('-rml','--recomb_maplist', metavar='', help='paths to per chromosome recomb map', type =str,nargs=1)
arguments = parser.parse_args()

#paths to recombination maps
with open(arguments.recomb_maplist[0], 'r') as file:
    map_list = [line.rstrip('\n') for line in file]

for rm in map_list: 
    with open(rm, 'r') as csvfile:
        m = csv.reader(csvfile, delimiter="\t")
        m = list(m)
        m2 = []
        for i, row in enumerate(m):
            if i == 0:
                bp1 = row[0]
                bp2 = row[1]
                rec = row[2]
            if i == len(m)-1: #ensure the last segment is in there
                m2.append([bp1, row[1], row[2]])
            if "{:.16f}".format(float(row[2])) == "{:.16f}".format(float(rec)): #these tiny differences don't matter as chromopainter minimum is 1e-15
                continue
            else:
                m2.append([bp1, row[0], rec])
                bp1 = row[0]
                bp2 = row[1]
                rec = row[2]
    with open(rm+"_reduced", 'w') as file:
        for row in m2: 
            file.write('\t'.join(row) + '\n')
