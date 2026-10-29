# Steps to run ADMIXTURE

To run ADMIXTURE, we need a dataset with unlinked loci, which we obtained by linkage pruning the VCF generated [before](../variant_calling/README.md). 

## Filtering 

We restricted our dataset to low missingness (<= 5%) and removed singletons, after which we linkage pruned loci in 25kb windows with a pairwise r2 > 0.1 using plink2. 

```
ml samtools
ml bcftools
ml htslib

bcftools filter -e 'F_MISSING > 0.05' ../../variant_calling/ecorama_360ann.vcf.gz -Ou \
| bcftools filter -i 'AC>1 & AC<719' -Oz -o  ecorama360_filt_nosing.vcf.gz
# remove singletons and missing data
bcftools index ecorama360_filt_nosing.vcf.gz
bcftools query -f "%CHROM " ecorama360_filt_nosing.vcf.gz | wc -l

ml plink2

vcf=ecorama360_filt_nosing.vcf.gz
out=ecorama360_filt_nosing_LDp

# LD pruning 

# make bed file with variant id
plink2 --allow-extra-chr --vcf $vcf --set-missing-var-ids @:#\$1,\$2 --make-bed --double-id --out prefilter --threads 2
# identify variants within 25Kb and r2 > 0.1
plink2 --indep-pairwise 25kb 1 0.1 --bed prefilter.bed --bim prefilter.bim --fam prefilter.fam --double-id --allow-extra-chr --threads 2  --out $out
# select those variants from vcf
plink2 --bed prefilter.bed --bim prefilter.bim --fam prefilter.fam --extract "${out}.prune.in" --recode vcf-iid bgz --out $out --double-id --allow-extra-chr --threads 2
# make bed
plink2 --vcf "${out}.vcf.gz" --double-id --allow-extra-chr --max-alleles 2 --make-bed --out $out
```

## ADMIXTURE

We first made input files for admixture analysis using a [shell script](01_make_admix_inputs.sh), followed by running another [script](02_do_admix.sh) to run admixture for 15 replicates and K=1 through 8. For this, we ran each replicate per K separately in an array job. We used a metadata file containing information about populations along with their cluster assignments based on fineSTRUCTURE -- [metadata](metadata360_fs.csv).

We then used two R scripts for [cross-validation](03_cv_admix.R), see [here](cv_error_plot.pdf) and [plotting](04_viz_admix.R) a [barplot](K5_barplot.pdf) and [pie map](K5_map.pdf) for the best K=5. 




