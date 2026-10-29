#!/bin/bash			
#SBATCH --job-name=genmask
#SBATCH --partition=cpu		
#SBATCH --time=3:00:00
#SBATCH --array=1-8
#SBATCH --mem=2G			
#SBATCH --cpus-per-task=1	
#SBATCH --output=/work/FAC/FBM/DEE/jpannell/mercphyl/aaditya/demog/smc_altParams/logs/genmask_%a.out

cd /work/FAC/FBM/DEE/jpannell/mercphyl/aaditya/demog/smc_altParams

ml bcftools
ml bedtools2
ml samtools
ml htslib

RAW_VCF=$(sed -n "${SLURM_ARRAY_TASK_ID}p" vcflist)
REPEATS="repeats.bed"

echo $RAW_VCF

# now generate the callability mask
bcftools view "$RAW_VCF" -s "^huetii_annua" -Ou \
| bcftools view --max-alleles 2 --exclude-types indels,mnps,other -e 'strlen(REF)>1 || INFO/INDEL=1' -Ou \
| bcftools view -T ^${REPEATS} -Ou \
| bcftools filter -e 'QUAL < 30' -Ou \
| bcftools filter -S . -e "FORMAT/GQ < 20" -Ou \
| bcftools filter -S . -e "FORMAT/DP < 5" -Ou \
| bcftools filter -S . -e "FORMAT/DP > 50" -Ou \
| bcftools filter -e "F_MISSING > 0.3" -Ou \
| bcftools query -f '%CHROM\t%POS\n' \
| awk '{print $1"\t"($2-1)"\t"$2}' \
| bedtools merge -i - \
| bgzip > callable_mask_chrom${SLURM_ARRAY_TASK_ID}.bed.gz
# these are the sites that are callable incl. ivariant

tabix callable_mask_chrom${SLURM_ARRAY_TASK_ID}.bed.gz

# chromosome lengths
#cut -f1,2 ../../general_things/GCF_937616625.2_ddMerAnnu1.2_genomic.fna.fai > genome.txt
# Subtract callable regions from the full genome to get uncallable regions
bedtools complement -i callable_mask_chrom${SLURM_ARRAY_TASK_ID}.bed.gz \
	-g genome.txt \
	| bgzip > uncallable_mask_chrom${SLURM_ARRAY_TASK_ID}.bed.gz
tabix uncallable_mask_chrom${SLURM_ARRAY_TASK_ID}.bed.gz
