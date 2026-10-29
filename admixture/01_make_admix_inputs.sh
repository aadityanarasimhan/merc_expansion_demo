#!/bin/bash

mkdir -p admix_inputs
cd admix_inputs

# build map and rewrite bim
cut -f1 ../../feems_stuff/ecorama360_filt_nosing_LDp.bim | sort -u | awk '{print $1"\t"NR}' > chrom_rename.txt
awk 'NR==FNR {map[$1]=$2; next} {$1=map[$1]; print}' OFS='\t' \
    chrom_rename.txt ../../feems_stuff/ecorama360_filt_nosing_LDp.bim > merc_admix.bim
cp ../../feems_stuff/ecorama360_filt_nosing_LDp.bed merc_admix.bed
cp ../../feems_stuff/ecorama360_filt_nosing_LDp.fam merc_admix.fam

cd ..
