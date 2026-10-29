#!/bin/bash 

singularity exec smcpp.sif smc++ plot -g 1 -c all_pops.pdf results/*/model.final.json

while read pop samples; do
    singularity exec ./smcpp.sif smc++ plot -g 1 -c \
        results/${pop}/${pop}_plot.pdf \
        results/${pop}/model.final.json
done < pop_lists_red.txt

singularity exec smcpp.sif smc++ plot -g 1 -c some_pops.pdf \
    results/DE/model.final.json \
    results/CH/model.final.json \
    results/NL/model.final.json \
    results/UK/model.final.json \
    results/IL/model.final.json \
    results/FR/model.final.json \
    results/P9/model.final.json \
    results/P20/model.final.json \
    results/P21/model.final.json

singularity exec smcpp.sif smc++ plot -g 1 -c core_pops.pdf \
    results/CH/model.final.json \
    results/CZ/model.final.json \
    results/IL/model.final.json \
    results/FR/model.final.json \
    results/P6/model.final.json

singularity exec smcpp.sif smc++ plot -g 1 -c leading_edge.pdf \
    results/DE/model.final.json \
    results/NL/model.final.json \
    results/UK/model.final.json \
    results/IL/model.final.json \
    results/P3/model.final.json \
    results/P1/model.final.json \
    results/P12/model.final.json 

singularity exec smcpp.sif smc++ plot -g 1 -c rear_edge.pdf \
    results/P9/model.final.json \
    results/P20/model.final.json \
    results/P21/model.final.json \
    results/P22/model.final.json \
    results/P4/model.final.json \
    results/P19/model.final.json \
    results/P16/model.final.json \
    results/P15/model.final.json \
    results/P14/model.final.json \
    results/IL/model.final.json     

singularity exec smcpp.sif smc++ plot -g 1 -c italy.pdf \
    results/P4/model.final.json \
    results/P19/model.final.json \
    results/P15/model.final.json \
    results/P14/model.final.json \
    results/IL/model.final.json     

singularity exec smcpp.sif smc++ plot -g 1 -c rear_edge_some.pdf \
    results/P9/model.final.json \
    results/P20/model.final.json \
    results/P19/model.final.json \
    results/P16/model.final.json \
    results/P14/model.final.json \
    results/IL/model.final.json     