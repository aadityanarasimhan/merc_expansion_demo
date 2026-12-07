# Estimating inbreeding coefficients

We remove the X chromosome and filter the VCF produced in [../variant_calling](../variant_calling). We then convert it to the "dosage" format

```
IN=../../variant_calling/ecorama_360ann.vcf.gz
OUT=eco360_noX_filtered_dosage.tsv

ml bcftools/1.21

bcftools view -t ^NC_065570.1 $IN \
| bcftools filter -e 'F_MISSING > 0.05' \
| bcftools filter -e 'MAF < 0.05' -Oz -o filtered.vcf.gz
bcftools index -f filtered.vcf.gz
bcftools index -s filtered.vcf.gz.csi

bcftools +dosage filtered.vcf.gz -- -t GT > dosage_raw.tsv

awk '
  BEGIN { FS=OFS="\t" }
  {
    printf "%s", $1
    for (i=2; i<=NF; i++) {
      v=$i
      if (i>4) {                      # genotypes start at col 5
        if (v=="-1.0" || v=="-1") v="NA"
        else sub(/\.0+$/, "", v)      
      }
      printf "\t%s", v
    }
    printf "\n"
  }
' dosage_raw.tsv > $OUT

sed -i '1 s/\[[0-9]\+\]//g' $OUT
```

We then estimate F_{AS} using an [Rscript](estim_inbreeding.R)

```
ml r-light/4.5.2

Rscript estim_inbreeding.R
```
