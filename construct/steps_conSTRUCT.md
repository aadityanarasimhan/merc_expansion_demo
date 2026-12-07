# Steps to run conSTRUCT 

We first prepared input files using a [python script](prep_inputs.py), using the same LD pruned VCF as for [ADMIXTURE](../admixture/ADMIX.md):

```
# Compute per-population allele frequencies using bcftools, one pop at a time.
# Outputs one freq file per population, to be assembled by the python script.

META=metadata_360.csv
VCF=../feems_stuff/ecorama360_filt_nosing_LDp.vcf.gz
OUTDIR=construct_inputs

ml bcftools 

# get list of populations from metadata (column 3 = population)
POPS=$(awk -F',' 'NR>1 {gsub(/ /,"",$3); print $3}' "$META" | sort -u)

for POP in $POPS; do
    # write sample list for this population (column 1 = sample_name, column 3 = population)
    SAMPLES=$(awk -F',' -v p="$POP" 'NR>1 {gsub(/ /,"",$3)} $3==p {print $1}' "$META" \
              | paste -sd,)

    echo "computing frequencies for $POP"

    # compute alt allele frequency per site for this population subset
    # AF = AC/AN after fill-tags; output as CHROM POS AF AN
    bcftools view -s "$SAMPLES" "$VCF" -Ou \
        | bcftools +fill-tags -Ou -- -t AF,AN \
        | bcftools query -f '%CHROM\t%POS\t%INFO/AF\t%INFO/AN\n' \
        > "$OUTDIR/pop_freqs/${POP}.tsv"
done

echo "done. per-population freq files in $OUTDIR/pop_freqs/"

echo "preparing inputs now"

conda activate feems_env

python prep_inputs.py \
    -f construct_inputs/pop_freqs \
    -m metadata_360.csv \
    -o construct_inputs
```

Then, we ran cross-validation to test the best model (spatial vs non-spatial) and the best K using an [R script](xval_const.R), which we ran using `Rscript xval_const.R 6 8`. For the best K (2) and model (spatial), we ran `Rscript run_construct.R 2`, using another [script](run_construct.R). 

The cross-validation script produces two figures, one for [the log-likelihood](merc_xval_loglik_vs_K.pdf) and one for the [layer contributions](merc_xval_layer_contributions.pdf), using which we had selected the best model for the main construct run. The final figure for K = 2 is [here](merc_K2_spatial_map.pdf). Note that although the best "K" might seem to be higher, the gains in log-likelihood beyond 2 are very small, and layers beyond the first barely contribute to additional variance explained in allele-frequency covariance.
