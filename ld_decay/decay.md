# LD decay

We estimated LD using plink2, using the following script on the final SNP VCF generated in ../variant_calling/README.md

```
ml plink2

VCF=../../variant_calling/ecorama_360ann.vcf.gz

# calc ld with plink

# fs1 - IT_adriatic
plink2 --vcf $VCF --double-id --allow-extra-chr \
--set-missing-var-ids @:# \
--keep fs1_samples --geno 0.1 --maf 0.01 \
--r2-unphased zs --ld-window-kb 50 --ld-window-r2 0 \
--out output/fs1_decay

# fs2 - cz_at
plink2 --vcf $VCF --double-id --allow-extra-chr \
--set-missing-var-ids @:# \
--keep fs2_samples --geno 0.1 --maf 0.01 \
--r2-unphased zs --ld-window-kb 50 --ld-window-r2 0 \
--out output/fs2_decay

# fs3 - leading_edge
plink2 --vcf $VCF --double-id --allow-extra-chr \
--set-missing-var-ids @:# \
--keep fs3_samples --geno 0.1 --maf 0.01 \
--r2-unphased zs --ld-window-kb 50 --ld-window-r2 0 \
--out output/fs3_decay

# fs4 - central
plink2 --vcf $VCF --double-id --allow-extra-chr \
--set-missing-var-ids @:# \
--keep fs4_samples --geno 0.1 --maf 0.01 \
--r2-unphased zs --ld-window-kb 50 --ld-window-r2 0 \
--out output/fs4_decay

# fs5 - rear_edge
plink2 --vcf $VCF --double-id --allow-extra-chr \
--set-missing-var-ids @:# \
--keep fs5_samples --geno 0.1 --maf 0.01 \
--r2-unphased zs --ld-window-kb 50 --ld-window-r2 0 \
--out output/fs5_decay

# whole dataset
plink2 --vcf $VCF --double-id --allow-extra-chr \
--set-missing-var-ids @:# \
--geno 0.1 --maf 0.01 \
--r2-unphased zs --ld-window-kb 50 --ld-window-r2 0 \
--out output/whole

# going with awk as these files have way too many lines
for f in output/*.vcor.zst; do
  zstdcat $f | awk 'NR>1 {
        d = $5 - $2
        if (d < 0) d = -d
        b = int(d/100)*100
        sum[b] += $7
        n[b]++
     }
       END {for (b in sum) print b, sum[b]/n[b], n[b]}' \
    | sort -n > "${f%.vcor.zst}.binned"
done

ml r-light

Rscript plot_ld.R
```

To visualise patterns of LD decay, we used an [R script](plot_ld.R), and the resulting plot can be found [here](ecorama360_decay.pdf)
