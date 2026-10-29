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
```

The pca produced two files: [eigenvalues](pca_results.eigenval) and [eigenvectors](pca_results.eigenvec)

## Step 2 

These were plotted with an R scrip. 

<img width="6000" height="4200" alt="pca res" src="https://github.com/user-attachments/assets/86417b68-e71e-4636-a9ae-92a7ca77b393" />

