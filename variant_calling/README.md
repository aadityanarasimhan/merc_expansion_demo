# Variant Calling Pipeline 

## Read mapping 

This is written as a workflow pipeline in Python, where we first:
1. Trimmed adapters and low quality reads using `fastp`
2. Indexed the reference genome [GCA_937616625.2.fasta](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_937616625.2/) and aligned reads using `bwa mem`
3. Filtered BAM files with `picard` and `samtools`

We did this for all 360 individuals of _Mercurialis annua_ and one outgroup individual _M. huetti_. Though the workflow [script](read_mapping_workflow.py) only lists 210 sample names, the workflow was same for all samples.

## Joint genotyping 

Using the results of the read mapping step, we used another [workflow pipeline in python](joint_geno_workflow.py) to clean BAM files and use `bcftools mpileup` and `bcftools call` to perform joint genotyping. 

## Some diagnostics

First, we looked at some diagnostic plots such as depth distributions and heterozygosity across the genome, but before that, we use the annotated reference genome ([RefSeq version](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_937616625.2/)) which has soft masked low complexity regions. This was identical to the genome used in the read mapping step except for the soft masking (lowercase letters). 

### BED file for soft masked repeats/low-complexity regions

```
ml bedtools2

# Convert soft-masked fasta to BED of masked regions
awk '
/^>/ {chrom = substr($1, 2); pos = 0; in_rep = 0; start = 0; next}
{
    for (i = 1; i <= length($0); i++) {
        c = substr($0, i, 1)
        if (c ~ /[a-z]/ && !in_rep) {
            start = pos
            in_rep = 1
        } else if (c !~ /[a-z]/ && in_rep) {
            print chrom"\t"start"\t"pos
            in_rep = 0
        }
        pos++
    }
}
END {
    if (in_rep) print chrom"\t"start"\t"pos
}' ../general_things/GCF_937616625.2_ddMerAnnu1.2_genomic.fna | bedtools sort > repeats.bed

less repeats.bed | wc -l

#what fraction is repeat (should be ~49.2%)
awk '!/^>/ {
    for (i=1; i<=length($0); i++) {
        c = substr($0, i, 1)
        if (c ~ /[a-z]/) lower++
        else if (c ~ /[A-Z]/) upper++
    }
} END {
    total = lower + upper
    printf "Lowercase: %d (%.1f%%)\nUppercase: %d (%.1f%%)\n",
           lower, 100*lower/total, upper, 100*upper/total
}' ../general_things/GCF_937616625.2_ddMerAnnu1.2_genomic.fna
```

### Diagnostics 

We mainly did this as a visual tool to look at whether our filtering criteria and data showed any obvious anomalies. 

#### Depth distribution 

We used [a bash script](dp_dist.sh) to estimate the depth distribution after some filtering criteria. An example plot (using R) is shown below: 

<img width="1200" height="600" alt="NC_065571 1_dp_distribution_filt" src="https://github.com/user-attachments/assets/38d1e8d9-59e2-4449-9bea-d59b7edda88d" />

#### Heterozygosity 

Like above, we plotted (using R) raw heterozygosity using [a bash script](het_plot.sh) in 100kb windows to look for any outlier regions. Apart from the sex determining region on the Y chromosome (the sex chromosomes in _M. annua_ are young and nearly homomorphic), there were no consistent outliers (heterozygosity beyond 3 standard deviations). An example plot is shown below: 

<img width="1500" height="600" alt="NC_065571 1_heterozygosity" src="https://github.com/user-attachments/assets/970329a9-c16d-473f-8c42-0b17e16711d6" />



## Variant calling

Finally, using BCFtools, we filtered raw VCFs to obtain our SNP-only VCF using the following steps: 

### Step 1

Submitted as an array job to a SLURM based HPC cluster.

```
ml bcftools

file=$(sed -n "${SLURM_ARRAY_TASK_ID}p" vcflist)

# first mask low quality sites
bcftools view "$file" -s "^huetii_annua" -Ou \
| bcftools view -m2 -M2 -v snps -Ou \
| bcftools view -T ^repeats.bed -Ou \
| bcftools filter -e 'QUAL < 30' -Ou \
| bcftools filter -S . -e "FORMAT/GQ < 20" -Oz -o prelim_${SLURM_ARRAY_TASK_ID}.vcf.gz

bcftools index prelim_${SLURM_ARRAY_TASK_ID}.vcf.gz

bcftools filter -S . -e "FORMAT/DP < 5" prelim_${SLURM_ARRAY_TASK_ID}.vcf.gz -Ou \
| bcftools filter -S . -e "FORMAT/DP > 50" -Ou \
| bcftools filter -e "F_MISSING > 0.3" -Oz -o chrom_${SLURM_ARRAY_TASK_ID}.vcf.gz

echo "end"
#rm prelim_${SLURM_ARRAY_TASK_ID}.vcf.gz
#rm prelim_${SLURM_ARRAY_TASK_ID}.vcf.gz.csi
```

### Step 2

We then concatenated the per chromosome VCF files and plotted missingness on a site and sample level. VCF files were indexed with `BCFtools index`

```
ml bcftools

files=$(ls chrom*.vcf.gz)

#bcftools concat -a  $files -Oz -o ecorama360.vcf.gz

#bcftools +fill-tags ecorama360.vcf.gz -Oz -o ecorama_360ann.vcf.gz -- -t AN,AC

#for file in chrom*.csi; do
#  rm "$file"
#done

#bcftools index ecorama_360ann.vcf.gz

#rm ecorama360.vcf.gz
#rm $files

#some statistics
ml vcftools

#vcftools --gzvcf ecorama_360ann.vcf.gz --missing-indv --out ecorama_360_miss

#vcftools --gzvcf ecorama_360ann.vcf.gz --missing-site --out ecorama_360_site

ml r-light

Rscript - <<EOF
d1 <- read.table("ecorama_360_miss.imiss",header=T)
d2 <- read.table("ecorama_360_site.lmiss",header=T)

png("missingness.png",height=6,width=10,units="in",res=300,type="cairo")
par(mfrow=c(1,2))
hist(d1\$F_MISS,main="Sample level"); hist(d2\$F_MISS,main="Site level")
dev.off()
EOF
```

The missingness plot: 

<img width="3000" height="1800" alt="missingness" src="https://github.com/user-attachments/assets/ceebcfd0-a3dc-41f8-b9b4-26c1ba63a043" />

For most future analyses, we will be applying strict 5% missingness filters.
