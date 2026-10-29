# Code to perform PCA

## Step 1

We used a shell script to perform PCA on the entire dataset. We removed singletons and filtered out sites with more than 5% missing data. 

```
ml bcftools
ml htslib
ml samtools

#bcftools filter -e 'F_MISSING > 0.05' ../../variant_calling/ecorama_360ann.vcf.gz -Ou \
#| bcftools filter -i 'AC>1 & AC<719' -Oz -o ecorama360_nosing.vcf.gz
#bcftools index ecorama360_nosing.vcf.gz

ml plink2

plink2 --vcf ecorama360_nosing.vcf.gz --double-id --allow-extra-chr --set-missing-var-ids @:# \
--indep-pairwise 25kb 1 0.1 --out pruned 

plink2 --vcf ecorama360_nosing.vcf.gz --double-id --allow-extra-chr --set-missing-var-ids @:# \
--extract pruned.prune.in --make-bed --pca --out pca_results

#for chromosome 2
bcftools view -r NC_065571.1 ecorama360_nosing.vcf.gz -Oz -o ecorama360_nosing_chr2.vcf.gz

plink2 --vcf ecorama360_nosing_chr2.vcf.gz --double-id --allow-extra-chr --set-missing-var-ids @:# \
--pca --out pca_chr2

plink2 --vcf ecorama360_nosing_chr2.vcf.gz --double-id --allow-extra-chr --set-missing-var-ids @:# \
--indep-pairwise 25kb 1 0.1 --out pruned2 

plink2 --vcf ecorama360_nosing_chr2.vcf.gz  --double-id --allow-extra-chr --set-missing-var-ids @:# \
--extract pruned2.prune.in --make-bed --pca --out pca_chr2_pruned
```

