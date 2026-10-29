#!/bin/bash			
#SBATCH --job-name=smc_estim
#SBATCH --partition=cpu		
#SBATCH --time=5:00:00
#SBATCH --array=0-21
#SBATCH --mem=40G
#SBATCH --cpus-per-task=4
#SBATCH --output=/work/FAC/FBM/DEE/jpannell/mercphyl/aaditya/demog/smc_altParams/logs/estim_%a.out

cd /work/FAC/FBM/DEE/jpannell/mercphyl/aaditya/demog/smc_altParams

ml singularityce

MUTATION_RATE=7e-9 #A. thaliana rate

# Read population names into an array
mapfile -t POPS < <(cut -d' ' -f1 pop_lists_red.txt)
POP=${POPS[$SLURM_ARRAY_TASK_ID]}

singularity exec ./smcpp.sif smc++ estimate \
    --cores 4 \
    --timepoints 20 300000 \
    --thinning 500 \
    --em-iterations 30 \
    -o results/${POP}/ \
    "$MUTATION_RATE" \
    smc_input/${POP}.*.smc.gz
