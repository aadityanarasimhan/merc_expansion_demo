# Steps to run SMC++ to infer population size trajectories 

Our reference genome was called `GCF_937616625.2_ddMerAnnu1.2_genomic.fna.fai`. SMC++ was run using `singularity`, based on the recommendations by the authors [here](https://github.com/popgenmethods/smcpp).

1. First, we generated a mask to identify uncallable regions in our data, using the raw vcfs in the `vcflist` plaintext file below. These were the raw VCFs generated after the [genotyping step](../variant_calling/joint_geno_workflow.py). 

```
../../../ecorama_variant_calling/bamfiles/NC_065570.1_bcftools_April2026.vcf.gz
../../../ecorama_variant_calling/bamfiles/NC_065571.1_bcftools_April2026.vcf.gz
../../../ecorama_variant_calling/bamfiles/NC_065572.1_bcftools_April2026.vcf.gz
../../../ecorama_variant_calling/bamfiles/NC_065573.1_bcftools_April2026.vcf.gz
../../../ecorama_variant_calling/bamfiles/NC_065574.1_bcftools_April2026.vcf.gz
../../../ecorama_variant_calling/bamfiles/NC_065575.1_bcftools_April2026.vcf.gz
../../../ecorama_variant_calling/bamfiles/NC_065576.1_bcftools_April2026.vcf.gz
../../../ecorama_variant_calling/bamfiles/NC_065577.1_bcftools_April2026.vcf.gz
```

2. We then generated datasets using `vcf2smc` using five distinguished individuals per population, submitting each chromosome separately (no X chromosome) as an [array job](01_vcf2smc.sh).

3. Then, we [ran](02_smcEstimate.sh), and generated CSVs with population size trajectories using a [simple bash command](03_plot.sh).

4. Finally, we plotted the results, using our [common metadata file](../admixture/metadata360_fs.csv) using R, see [here](04_final_plot.R). In this script, we also correlated long term Ne estimates with nucleotide diversity ([estimated here](../popgenstats)), inbreeding coefficients ([see here](../inbreeding)) and genomic proxies of genetic load ([here](../load)). This graph is [stats_vs_ne.pdf](stats_vs_ne.pdf).

5. SMC population size trajectories were later used to estimate the [genetic map](../recomb)

