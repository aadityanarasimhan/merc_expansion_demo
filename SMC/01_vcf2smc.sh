#!/bin/bash			
#SBATCH --job-name=vcf2smc
#SBATCH --partition=cpu		
#SBATCH --time=24:00:00
#SBATCH --array=2-8
#SBATCH --mem=8G			
#SBATCH --cpus-per-task=1	
#SBATCH --output=/work/FAC/FBM/DEE/jpannell/mercphyl/aaditya/demog/smc_altParams/logs/vcf2smc_%a.out

cd /work/FAC/FBM/DEE/jpannell/mercphyl/aaditya/demog/smc_altParams

ml singularityce

# no X chromosome, starting from 2

VCF=chrom_${SLURM_ARRAY_TASK_ID}.vcf.gz
CHROM=chrom${SLURM_ARRAY_TASK_ID}
CONTIG_NAME=$(sed -n "${SLURM_ARRAY_TASK_ID}p" chrnames_vcf)

# Extract population-to-sample mapping
# combining the CH/NL etc pops into one
#awk -F',' 'NR>1 {
#    pop = $3
#    gsub(/ /, "", pop)
#    if (pop ~ /^(CH|NL|IL|UK|FR|DE|CZ)[0-9]+$/) {
#        gsub(/[0-9]+$/, "", pop)
#    }
#    print pop"\t"$1
#}' metadata_360.csv > pop_sample_map_red.txt

#if i want all 36 pops
#awk -F',' 'NR>1 {print $3"\t"$1}' metadata_360.csv \
#   | sed 's/ //g' \
#   > pop_sample_map.txt

# For each population, build a comma-separated sample list
#for pop in $(cut -f1 pop_sample_map_red.txt | sort -u); do
#    samples=$(grep -w "^${pop}" pop_sample_map_red.txt | cut -f2 | tr '\n' ',' | sed 's/,$//')
#    echo "${pop} ${samples}"
#done > pop_lists_red.txt

while read pop samples; do
    # Convert comma-separated list to array for picking distinguished individuals
    IFS=',' read -ra SAMPS <<< "$samples"
    # shuffle this sample array so that its not always the
    # first 5 (which are females) chosen
    mapfile -t SHUFFLED < <(printf '%s\n' "${SAMPS[@]}" | shuf)

    # Use e.g. first 5 individuals as distinguished
    for dist in "${SAMPS[@]:0:5}"; do
        singularity exec ./smcpp.sif smc++ vcf2smc \
        	"$VCF" \
            smc_input/${pop}.${CHROM}.${dist}.smc.gz \
            --mask uncallable_mask_${CHROM}.bed.gz \
            -d "${dist}" "${dist}" \
            "$CONTIG_NAME" \
            "${pop}:${samples}"
    done
done < pop_lists_red.txt
