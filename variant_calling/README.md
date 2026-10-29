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

#### Depth distribution 

We used [an bash script](dp_dist.sh) to estimate the depth distribution after some filtering criteria. An example plot is shown below: 

<img width="1200" height="600" alt="NC_065571 1_dp_distribution_filt" src="https://github.com/user-attachments/assets/38d1e8d9-59e2-4449-9bea-d59b7edda88d" />



