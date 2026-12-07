# Calculating the directionality statistic

To run this analysis, we used the [polarised vcf which was recoded](../polar/polarise.md) such that 0 denotes the ancestral state. 

We first LD prune

```
ml bcftools

bcftools concat -a -f recoded_vcf_pol -Ou \
| bcftools view -s "^huetii_annua" -Ou \
| bcftools filter -e 'F_MISSING > 0.01' -Oz -o eco360_filt.vcf.gz

bcftools query -f "%CHROM " eco360_filt.vcf.gz | wc -l 

ml plink2

vcf=eco360_filt.vcf.gz
out=eco360_filt_LDp

# LD pruning 

# make bed file with variant id
plink2 --allow-extra-chr --vcf $vcf --set-missing-var-ids @:#\$1,\$2 --make-bed --double-id --out prefilter --threads 2
# identify variants within 25Kb and r2 > 0.1
plink2 --indep-pairwise 25kb 1 0.1 --bed prefilter.bed --bim prefilter.bim --fam prefilter.fam #--double-id --allow-extra-chr --threads 2  --out $out
# select those variants from vcf
plink2 --bed prefilter.bed --bim prefilter.bim --fam prefilter.fam --extract "${out}.prune.in" --recode vcf-iid bgz --out $out --double-id --allow-extra-chr --threads 2
# make bed
plink2 --vcf "${out}.vcf.gz" --double-id --allow-extra-chr --max-alleles 2 --make-bed --out $out
```

Next, we run the directionality analysis, using fixes from [Kemppainen et al. 2024, MBE](https://doi.org/10.1093/molbev/msae091). 

```
ml python
ml r-light

Rscript calc_dir.R --bed $out --coords metadata2
```

We provide some intermediate `.rds` files to speed up analysis.
1. `pop_object.rds`: result of the rangeExpansion::make.pop() function, this usually takes some time to rerun
2. `psi.rds` and `psi_org.rds`: the psi matrix, the `_org` suffix is the [original rangeExpansion implementation]([url](https://github.com/BenjaminPeter/rangeexpansion/tree/master)).
3. `stampp_fst_results.rds`: fst matrix
4. `fst_df.csv`: fst values from pixy, see [../popgenstats](../popgenstats) for details

Some figures:
1. `diagnostics.pdf`: the correlation between psi and delta_pi
2. `origin_surface.pdf`: map of origin, and the psi gradient
3. `psi_plot_lat.pdf`: final figure used in the main paper
