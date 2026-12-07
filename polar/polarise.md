# Polarising the VCF

## Prepare input files

To polarise our data, we used est-sfs v2.04 on chromosome specific unfiltered VCFs produced after the read mapping step (see [../variant_calling/README.md](../variant_calling/README.md)). We did this as an array job per chromosome.

```
VCF=$(sed -n "${SLURM_ARRAY_TASK_ID}p" vcflist)   # 360 annua + huetii (huetii LAST)

OUTDIR="out_est"

mkdir -p "$OUTDIR"
input="${OUTDIR}/input_${SLURM_ARRAY_TASK_ID}.txt"
track="${OUTDIR}/track_${SLURM_ARRAY_TASK_ID}.tsv"
: > "$input"; : > "$track"
 
echo " CHR=$SLURM_ARRAY_TASK_ID : querying genotypes and building est-sfs input"
bcftools view -m2 -M2 -v snps "$VCF" -Ou \
| bcftools view -T ^repeats.bed -Ou \
| bcftools filter -e 'QUAL < 30' -Ou \
| bcftools filter -S . -e "FORMAT/GQ < 20" -Ou \
| bcftools filter -S . -e "FORMAT/DP < 5"  -Ou \
| bcftools filter -S . -e "FORMAT/DP > 50" -Ou \
| bcftools filter -e "F_MISSING > 0.05" -Oz -o ${OUTDIR}/chrom_${SLURM_ARRAY_TASK_ID}.vcf.gz

bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n' ${OUTDIR}/chrom_${SLURM_ARRAY_TASK_ID}.vcf.gz \
| awk -F'\t' -v INPUT="$input" -v TRACK="$track" '
    function baseidx(b){ if(b=="A")return 1; if(b=="C")return 2;
                         if(b=="G")return 3; if(b=="T")return 4; return 0; }
    {
      ref=$3; alt=$4
      ri=baseidx(ref); ai=baseidx(alt); if(ri==0||ai==0) next
 
      f[1]=f[2]=f[3]=f[4]=0
      o[1]=o[2]=o[3]=o[4]=0
 
      # focal annua = GT columns 5..NF-1 ; outgroup huetii = NF
      for(k=5; k<NF; k++){
        n=split($k, a, /[\/|]/)
        for(i=1;i<=n;i++){ if(a[i]=="0") f[ri]++; else if(a[i]=="1") f[ai]++ }
      }
      n=split($NF, a, /[\/|]/)
      for(i=1;i<=n;i++){ if(a[i]=="0") o[ri]=1; else if(a[i]=="1") o[ai]=1 }
 
      if(f[1]+f[2]+f[3]+f[4]==0) next                 # no called annua genotypes
      printf "%d,%d,%d,%d\t%d,%d,%d,%d\n", f[1],f[2],f[3],f[4], o[1],o[2],o[3],o[4] >> INPUT
      printf "%s\t%s\t%s\t%s\n", $1,$2,ref,alt                  >> TRACK
    }'
 
nrows=$(wc -l < "$input")
echo "CHR=$SLURM_ARRAY_TASK_ID : wrote $nrows est-sfs rows -> $input"
echo "                                 tracking -> $track"
```

Note that with a single outgroup, est-sfs wants the outgroup expressed as which allelic state is present — presence/absence per base — not as a diploid allele count. Thus, we set o[ri]=1 explicitly for homozygous outgroup cases.

An example file looks like: 
```
[xx@yy polarise]$ head out_est/input_1.txt 
691,0,3,0	1,0,0,0
0,0,0,700	0,1,0,1
1,0,0,687	0,0,0,1
701,0,1,0	1,0,0,0
698,0,0,0	1,0,0,1
701,0,1,0	1,0,1,0
0,702,0,0	1,1,0,0
0,704,0,0	1,1,0,0
699,0,0,3	1,0,0,0
0,707,0,1	0,1,0,0
```
where each row is a site, the first set of comma separated values are the counts of A, T, C, G in the dataset of M. annua, and the second set of values are the counts for M. huetti. 

We used a kimura 2 parameter model `config_kimura.txt`:
```
n_outgroup 1
model 1
nrandom 10
```

The tracking file retains the chromosome name, position, REF and ALT alleles.

## Annotate VCF with ancestral state

Run as an array job per chromosome, using the seed `27693605`

```
CONFIG="config_kimura.txt"
OUTDIR="out_est"
FOCAL_VCF=${OUTDIR}/chrom_${SLURM_ARRAY_TASK_ID}.vcf.gz  # VCF to annotate
PROB_THRESH=0.90                           # min P(ancestral) to keep a site polarised
# Chromosome order — MUST match the order of concatenation
CHROMS=(1 2 3 4 5 6 7 8)

# sanity check : rows must line up 1:1
ni=$(wc -l < ${OUTDIR}/input_${SLURM_ARRAY_TASK_ID}.txt); nt=$(wc -l < ${OUTDIR}/track_${SLURM_ARRAY_TASK_ID}.tsv)
echo "        input rows=$ni  track rows=$nt"
[ "$ni" -eq "$nt" ] || { echo "ERROR: input/track row count mismatch" >&2; exit 1; }

echo " running est-sfs ($ni sites)"
#echo "1234567" > ${OUTDIR}/seed.txt        # any integer seed

./est-sfs-release-2.04/est-sfs \
$CONFIG \
${OUTDIR}/input_${SLURM_ARRAY_TASK_ID}.txt \
${OUTDIR}/seed.txt \
${OUTDIR}/output_sfs_${SLURM_ARRAY_TASK_ID}.txt \
${OUTDIR}/output_pvalues_${SLURM_ARRAY_TASK_ID}.txt

# --- Parse output_pvalues.txt --------------------------------------------
# est-sfs writes a few header/comment lines (starting with 0 or text), then
# one DATA line per input site IN ORDER. The per-site line contains, after
# some leading fields, the probability that the MAJOR (first/most-common)
# allele is ANCESTRAL. the third column is this p-value

echo " building AA table"
# Pull only data lines
# pair positions with track_all.tsv.
# "Major allele" = the focal allele with the higher count. recover focal
# counts from input_all.txt (same order) to know which base is major, then
# map P(major ancestral) onto REF/ALT.

paste -d'\t' ${OUTDIR}/input_${SLURM_ARRAY_TASK_ID}.txt ${OUTDIR}/track_${SLURM_ARRAY_TASK_ID}.tsv \
> ${OUTDIR}/joined_${SLURM_ARRAY_TASK_ID}.tsv
#   cols: 1=focalCounts(csv) 2=ogCounts(csv) 3=CHROM 4=POS 5=REF 6=ALT

# extract P(major ancestral) per site, in order
grep -E '^[1-9][0-9]*[[:space:]]' ${OUTDIR}/output_pvalues_${SLURM_ARRAY_TASK_ID}.txt \
  | awk '{print $3}' > ${OUTDIR}/pmaj_${SLURM_ARRAY_TASK_ID}.txt

# sanity check
np=$(wc -l < ${OUTDIR}/pmaj_${SLURM_ARRAY_TASK_ID}.txt)
echo "        probabilities parsed: $np (expected $ni)"
[ "$np" -eq "$ni" ] || { echo "ERROR: pvalue row count != input rows; check column/detection" >&2; exit 1; }

paste -d'\t' ${OUTDIR}/joined_${SLURM_ARRAY_TASK_ID}.tsv ${OUTDIR}/pmaj_${SLURM_ARRAY_TASK_ID}.txt \
| awk -F'\t' -v T="$PROB_THRESH" '
  function baseidx(b){ if(b=="A")return 1; if(b=="C")return 2; if(b=="G")return 3; if(b=="T")return 4; return 0; }
  {
    split($1, fc, ",")          # focal A,C,G,T
    chrom=$3; pos=$4; ref=$5; alt=$6; pmaj=$7+0
    ri=baseidx(ref); ai=baseidx(alt)
    refc=fc[ri]+0; altc=fc[ai]+0
    # identify major base among REF/ALT
    if(refc>=altc){ majbase=ref; minbase=alt } else { majbase=alt; minbase=ref }
    # P(ancestral) for each: pmaj is P(major ancestral)
    p_major=pmaj; p_minor=1-pmaj
    # choose ancestral = whichever of REF/ALT has higher P(ancestral)
    if(majbase==ref){ p_ref=p_major; p_alt=p_minor } else { p_ref=p_minor; p_alt=p_major }
    if(p_ref>=p_alt){ aa=ref; conf=p_ref } else { aa=alt; conf=p_alt }
    if(conf>=T){ print chrom"\t"pos"\t"ref"\t"alt"\t"aa"\t"conf }
  }' > ${OUTDIR}/aa_calls_${SLURM_ARRAY_TASK_ID}.tsv

# check 
nkeep=$(wc -l < ${OUTDIR}/aa_calls_${SLURM_ARRAY_TASK_ID}.tsv)
echo "        confidently polarised sites (P>=$PROB_THRESH): $nkeep / $ni"

# --- Build annotated file ----------------------------------
# bcftools annotate wants: CHROM POS REF ALT  <AA value>, bgzipped + tabixed.
ml bcftools
ml samtools
ml htslib

awk -F'\t' 'BEGIN{OFS="\t"} {print $1,$2,$3,$4,$5}' ${OUTDIR}/aa_calls_${SLURM_ARRAY_TASK_ID}.tsv \
  | sort -k1,1 -k2,2n | bgzip > ${OUTDIR}/aa_annotation_${SLURM_ARRAY_TASK_ID}.tab.gz
tabix -s1 -b2 -e2 ${OUTDIR}/aa_annotation_${SLURM_ARRAY_TASK_ID}.tab.gz

echo "annotating VCF -> $FOCAL_VCF"
bcftools annotate \
  -a ${OUTDIR}/aa_annotation_${SLURM_ARRAY_TASK_ID}.tab.gz \
  -c CHROM,POS,REF,ALT,INFO/AA \
  -h aa_header.txt \
  "$FOCAL_VCF" -Oz -o $OUTDIR/chrom_${SLURM_ARRAY_TASK_ID}_polarised.vcf.gz
bcftools index $OUTDIR/chrom_${SLURM_ARRAY_TASK_ID}_polarised.vcf.gz

echo " DONE."
echo "  Polarised VCF : chrom_${SLURM_ARRAY_TASK_ID}_polarised.vcf.gz  (INFO/AA set on $nkeep sites)"
echo "  est-sfs SFS   : $OUTDIR/output_sfs_${SLURM_ARRAY_TASK_ID}.txt"
echo "  AA calls      : $OUTDIR/aa_calls_${SLURM_ARRAY_TASK_ID}.tsv  (CHROM POS REF ALT AA P_ancestral)"
```

## Rewriting the VCF such that ancestral allele is 0

```
ml bcftools 

# THIS SCRIPT REWRITES AND RECODES REF AND ALT ALLELES
# BASED ON ITS ANCESTRAL/DERIVED STATUS 
# Basically, if the ancestral and ref are same, nothing
# If they are different, the genotypes are recoded such 
# that the derived allele is always "1"

OUTDIR="out_est"
VCF=$OUTDIR/chrom_${SLURM_ARRAY_TASK_ID}_polarised.vcf.gz
OUT=$OUTDIR/chrom_${SLURM_ARRAY_TASK_ID}_recoded_derAlt.vcf.gz
TMP="tmpdir"

echo " stripping FORMAT to GT only"
bcftools annotate $VCF \
  -x 'FORMAT/AD,FORMAT/GP,FORMAT/PL,FORMAT/GQ,FORMAT/DP,INFO/AC,INFO/AF,INFO/AN' \
  -Ov -o "$TMP/stripped_${SLURM_ARRAY_TASK_ID}.vcf"
 
echo "filtering on AA and swapping REF/ALT + GT at AA==ALT sites"
# header passes through; data lines:
#   - drop if AA missing / absent / not in {REF,ALT}
#   - swap REF<->ALT and recode GT 0<->1 if AA==ALT
#   - pass through unchanged if AA==REF
awk 'BEGIN{FS=OFS="\t"}
  /^#/ { print; next }
  {
    ref=$4; alt=$5; info=$8
    aa=""; have=0; n=split(info, kv, ";")
    for(i=1;i<=n;i++){ if(kv[i] ~ /^AA=/){ aa=substr(kv[i],4); have=1; break } }
    R=toupper(ref); A=toupper(alt); aa=toupper(aa)
    if(!have || aa=="" || aa==".") next        # unpolarised -> drop
    if(aa!=R && aa!=A) next                      # AA not REF or ALT -> drop
    if(aa==A){
      $4=alt; $5=ref
      for(c=10;c<=NF;c++){
        gt=$c; out=""; m=length(gt)
        for(j=1;j<=m;j++){
          ch=substr(gt,j,1)
          if(ch=="0") out=out "1"
          else if(ch=="1") out=out "0"
          else out=out ch                        # separators / | and missing .
        }
        $c=out
      }
    }
    print
  }' "$TMP/stripped_${SLURM_ARRAY_TASK_ID}.vcf" > "$TMP/swapped_${SLURM_ARRAY_TASK_ID}.vcf"
 
echo " recomputing AC/AN/AF and compressing"
bcftools +fill-tags "$TMP/swapped_${SLURM_ARRAY_TASK_ID}.vcf" -Oz -o "$OUT" -- -t AC,AN,AF 
bcftools index "$OUT"
 
n_in=$(bcftools view -H "$VCF" | wc -l)
n_out=$(bcftools view -H "$OUT" | wc -l)
echo " done"
echo "  input sites           : $n_in"
echo "  kept & re-polarised   : $n_out   (ALT = derived everywhere)"
echo "  NOTE: REF no longer matches the reference genome at swapped sites."
echo "wrote: $OUT"
```

Again, this was run per chromosome. 
