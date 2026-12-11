# Estimating genomic proxies of genetic load

## snpeff

We created a custom database in snpeff using our reference genome and relevant annotations for M. annua

## Filtering to CDS 

We then take only the CDS regions, using the polarised vcfs in [../polar](../polar). These VCFs had the ancestral state annotation in the INFO section of the VCF. 

```
ml bcftools 
ml bedtools2
ml htslib
ml samtools

bcftools concat -a -f pol_vcfs -Oz -o tmp.vcf.gz
bcftools index tmp.vcf.gz 

bcftools view -R cds.bed tmp.vcf.gz -Oz -o ecorama_cds_pol.vcf.gz 
rm tmp.vcf.gz

conda activate env_snpeff

java -Xmx8g -jar ../../other_software/snpEff/snpEff.jar annua ecorama_cds_pol.vcf.gz \
| bgzip >  ecorama_cds_pol_ann.vcf.gz

rm ecorama_cds_pol.vcf.gz

ml vcftools

vcftools --gzvcf  ecorama_cds_pol_ann.vcf.gz --het --out ecorama_cds_pol_ann

```
where `pol_vcfs` was a text file with the names of the polarised vcfs
and resulting heterozygosities are [ecorama_cds_pol_ann.het](ecorama_cds_pol_ann.het)

```
../polarise/out_est/chrom_1_polarised.vcf.gz
../polarise/out_est/chrom_2_polarised.vcf.gz
../polarise/out_est/chrom_3_polarised.vcf.gz
../polarise/out_est/chrom_4_polarised.vcf.gz
../polarise/out_est/chrom_5_polarised.vcf.gz
../polarise/out_est/chrom_6_polarised.vcf.gz
../polarise/out_est/chrom_7_polarised.vcf.gz
../polarise/out_est/chrom_8_polarised.vcf.gz

```

## Counting mutations 

We then counted mutations using a bash script

```
ml bcftools

VCF=ecorama_cds_pol_ann.vcf.gz
OUT=genload_counts.txt

# ---------------------------------------------------------------------------
# DERIVED genetic-load counts per individual x impact class (LOW/MODERATE/HIGH).
#
# POLARISATION: only AA=REF sites are used (derived allele = ALT = GT code 1).
# AA=ALT sites are DISCARDED: they are <1% of sites in every class here, and
# dropping them avoids the direction-of-effect ambiguity at LOF sites entirely
# So "derived" == ALT throughout, and counting is thus the simple ALT count.
#
# Per individual x class :
#   der      : derived (ALT) allele count
#   anc      : ancestral (REF) allele count
#   tot      : total called alleles (= der + anc)
#   hom_der  : # homozygous-derived (1/1) genotypes
#   hom_anc  : # homozygous-ancestral (0/0) genotypes
#   het      : # heterozygous (0/1) genotypes
#   callable : # non-missing genotypes
#
# Site is kept only if:
#   - INFO/AA present and AA == REF  (else skipped)
#   - strongest snpEff IMPACT in {LOW,MODERATE,HIGH}
# Impact is read from the ANN IMPACT subfield (3rd |-field), and each site is
# assigned its single STRONGEST impact (HIGH>MODERATE>LOW) so it counts once.
# ---------------------------------------------------------------------------

bcftools query -f '%REF\t%ALT\t%INFO/AA\t%INFO/ANN[\t%GT]\n' "$VCF" \
| awk -F'\t' '
  BEGIN{ rank["HIGH"]=4; rank["MODERATE"]=3; rank["LOW"]=2; rank["MODIFIER"]=1 }
  {
    ref=toupper($1); alt=toupper($2); aa=toupper($3); ann=$4

    # --- polarisation: keep ONLY AA=REF (derived = ALT = code 1) ---
    if(aa=="" || aa!=ref) next

    # --- impact: strongest IMPACT across ANN entries ---
    best=0; impact=""
    na=split(ann, anns, ",")
    for(a=1;a<=na;a++){
      np=split(anns[a], parts, "|")
      if(np>=3){
        im=parts[3]
        if(im in rank && rank[im]>best){ best=rank[im]; impact=im }
      }
    }
    if(impact!="LOW" && impact!="MODERATE" && impact!="HIGH") next

    # --- per-individual genotype tally (derived = allele code 1) ---
    for(c=5;c<=NF;c++){
      k=c-4
      gt=$c
      n=split(gt, g, /[\/|]/)
      miss=0
      for(i=1;i<=n;i++) if(g[i]==".") miss=1
      if(miss || n<2) continue
      callable[impact,k]++

      dd=0; aall=0
      for(i=1;i<=n;i++){
        if(g[i]=="1") dd++; else if(g[i]=="0") aall++
      }
      der[impact,k]+=dd
      anc[impact,k]+=aall
      tot[impact,k]+=(dd+aall)

      if(dd==2)        hom_der[impact,k]++
      else if(aall==2) hom_anc[impact,k]++
      else             het[impact,k]++
    }
    if(NF-4>maxk) maxk=NF-4
  }
  END{
    printf "Syn_der Syn_anc Syn_tot Syn_homDer Syn_homAnc Syn_het Syn_callable"
    printf " mod_der mod_anc mod_tot mod_homDer mod_homAnc mod_het mod_callable"
    printf " hi_der hi_anc hi_tot hi_homDer hi_homAnc hi_het hi_callable\n"
    for(k=1;k<=maxk;k++){
      printf "%d %d %d %d %d %d %d",  der["LOW",k]+0, anc["LOW",k]+0, tot["LOW",k]+0, hom_der["LOW",k]+0, hom_anc["LOW",k]+0, het["LOW",k]+0, callable["LOW",k]+0
      printf " %d %d %d %d %d %d %d", der["MODERATE",k]+0, anc["MODERATE",k]+0, tot["MODERATE",k]+0, hom_der["MODERATE",k]+0, hom_anc["MODERATE",k]+0, het["MODERATE",k]+0, callable["MODERATE",k]+0
      printf " %d %d %d %d %d %d %d\n", der["HIGH",k]+0, anc["HIGH",k]+0, tot["HIGH",k]+0, hom_der["HIGH",k]+0, hom_anc["HIGH",k]+0, het["HIGH",k]+0, callable["HIGH",k]+0
    }
  }' > counts_body.txt

bcftools query -l "$VCF" > samples.txt
head -1 counts_body.txt | sed 's/$/ sample_name/' > "$OUT"
paste -d ' ' <(tail -n +2 counts_body.txt) samples.txt >> "$OUT"

rm counts_body.txt samples.txt
echo "wrote $OUT"
```

and we provide the final output, [genload_counts.txt](genload_counts.txt). 

## Plotting

Using [ms_plot.R](ms_plot.R), we plot:

1. estimates of load vs latitude: [ms_fig3_loadplots.pdf](ms_fig3_loadplots.pdf)
2. inbreeding coefficients (see [../inbreeding/fas.md](../inbreeding/fas.md)) vs load and latitude: [ms_fig3_fas.pdf](ms_fig3_fas.pdf)
3. piN/piS (see [../piNpiS/piNpiS.md](../piNpiS/piNpiS.md)) vs load and latitude (note that none of these are significant): [ms_fig3_pinpis.pdf](ms_fig3_pinpis.pdf) 
