# Steps to obtain popgenstats: pi, fst, dxy etc.

For these analyses we want invariant sites but also filter out low confidence and multiallelic sites, indels, high missing data etc

```
ml bcftools
#ml samtools
#ml htslib
#ml vcftools

file=$(sed -n "${SLURM_ARRAY_TASK_ID}p" vcflist)

#first mask low quality sites
echo "$file"

bcftools view --max-alleles 2 --exclude-types indels "$file" -Ou \
| bcftools view -T ^repeats.bed -Ou \
| bcftools filter -S . -e "FORMAT/DP < 5" -Ou \
| bcftools filter -S . -e "FORMAT/DP > 50" -Ou \
| bcftools filter -e "F_MISSING > 0.2" -Oz -o chrom_${SLURM_ARRAY_TASK_ID}.vcf.gz

bcftools index chrom_${SLURM_ARRAY_TASK_ID}.vcf.gz

#check 
# Count variant vs invariant sites in the final VCF
bcftools view -v snps chrom_${SLURM_ARRAY_TASK_ID}.vcf.gz | grep -v "^#" | wc -l
bcftools view chrom_${SLURM_ARRAY_TASK_ID}.vcf.gz | grep -v "^#" | wc -l
```

We then run pixy (2.2.3) using:

```
pixy --stats pi dxy fst watterson_theta tajima_d \
     --vcf chrom_${SLURM_ARRAY_TASK_ID}.vcf.gz \
     --populations samples_pops \
     --window_size 50000 \
     --tajima_components \
     --fst_components \
     --n_cores 4 \
     --output_folder pixy_output \
     --output_prefix merc_chrom_${SLURM_ARRAY_TASK_ID}
```

This generates several output files with fst, tajima's d, pi and dxy data.

All these jobs were run as SLURM array jobs per chromosome. All plotting was done in an [Rscript](ms_figs.R) and we provide the resulting pdfs that are in the paper. 
