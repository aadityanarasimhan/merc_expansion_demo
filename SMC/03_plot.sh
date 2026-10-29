#!/bin/bash 

singularity exec smcpp.sif smc++ plot -g 1 -c all_pops.pdf results/*/model.final.json

while read pop samples; do
    singularity exec ./smcpp.sif smc++ plot -g 1 -c \
        results/${pop}/${pop}_plot.pdf \
        results/${pop}/model.final.json
done < pop_lists_red.txt
