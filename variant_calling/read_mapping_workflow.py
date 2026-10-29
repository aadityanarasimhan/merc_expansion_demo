import os
import pandas as pd
import sys
from gwf import Workflow

gwf = Workflow()

### This workflow performs the mapping and genotyping of 210 individual of natural populations of Mercurialis annua
### THIS RUNS IN THE ENV. mapping

lst=[
"P12_F1","P12_F2","P12_F3","P12_F4","P12_F5","P12_M1","P12_M2","P12_M3","P12_M4","P12_M5",
"P14_F1","P14_F2","P14_F3","P14_F4","P14_F5","P14_M1","P14_M2","P14_M3","P14_M4","P14_M5",
"P15_F1","P15_F2","P15_F3","P15_F4","P15_F5","P15_M1","P15_M2","P15_M3","P15_M4","P15_M5",
"P16_F1","P16_F2","P16_F3","P16_F4","P16_F5","P16_M1","P16_M2","P16_M3","P16_M4","P16_M5",
"P17_F1","P17_F2","P17_F3","P17_F4","P17_F5","P17_M1","P17_M2","P17_M3","P17_M4","P17_M5","P19_F1","P19_F2","P19_F3","P19_F4","P19_F5","P19_M1","P19_M2","P19_M3",
"P19_M4","P19_M5","P1_F1","P1_F2","P1_F3","P1_F4","P1_F5","P1_M1","P1_M2","P1_M3","P1_M4","P1_M5","P20_F1","P20_F2","P20_F3","P20_F4","P20_F5","P20_M1","P20_M2","P20_M3","P20_M4","P20_M5",
"P21_F1","P21_F2","P21_F3","P21_F4","P21_F5","P21_M1","P21_M2","P21_M3","P21_M4","P21_M5",
"P22_F1","P22_F2","P22_F3","P22_F4","P22_F5","P22_M1","P22_M2","P22_M3","P22_M4","P22_M5",
"P3_F1","P3_F2","P3_F3","P3_F4","P3_F5","P3_M1","P3_M2","P3_M3","P3_M4","P3_M5",
"P4_F1","P4_F2","P4_F3","P4_F4","P4_F5","P4_M1","P4_M2","P4_M3","P4_M4","P4_M5",
"P5_F1","P5_F2","P5_F3","P5_F4","P5_F5","P5_M1","P5_M2","P5_M3","P5_M4","P5_M5","P6_F1","P6_F3","P6_F4","P6_F5","P6_M1","P6_M2",
"P6_F2","P6_M3","P6_M4","P6_M5",
"P9_F1","P9_F2","P9_F3","P9_F4","P9_F5","P9_M1","P9_M2","P9_M3","P9_M4","P9_M5"]

df=pd.read_csv('metadata2.csv', header=0, sep='\t')

####### trimming sequencing adapters and low quality reads

#for indiv in lst:
#    ddf=df[df['sample_name']==indiv]
#    if len(ddf)==1:
#        readfile1=ddf['forward_read'].iloc[0]
#        readfile2=ddf['reverse_read'].iloc[0]
#        gwf.target('trimming_{}'.format(indiv), 
#            inputs=['F24A430002504_MERusfyR/{}/{}'.format(indiv, readfile1), 'F24A430002504_MERusfyR/{}/{}'.format(indiv, readfile2)], 
#            outputs=['{}_trimmed.txt'.format(indiv), '{}_forward_paired.fq.gz'.format(indiv), '{}_reverse_paired.fq.gz'.format(indiv)],
#            cores=1,
#            memory='20g',
#            walltime= '03:00:00',
#            account='jpannell_merc_omics_dlj') << """
#        fastp -i F24A430002504_MERusfyR/{}/{} -I F24A430002504_MERusfyR/{}/{} -o {}_forward_paired.fq.gz -O {}_reverse_paired.fq.gz
#        echo 'ok' > {}_trimmed.txt
#        """.format(indiv, readfile1, indiv, readfile2, indiv, indiv, indiv)
        
#    if len(ddf)==2:
#        readfile1_l1=ddf['forward_read'].iloc[0]
#        readfile2_l1=ddf['reverse_read'].iloc[0]
#        readfile1_l2=ddf['forward_read'].iloc[1]
#        readfile2_l2=ddf['reverse_read'].iloc[1]
#        gwf.target('trimming_{}'.format(indiv), 
 #           inputs=['F24A430002504_MERusfyR/{}/{}'.format(indiv, readfile1_l1), 'F24A430002504_MERusfyR/{}/{}'.format(indiv, readfile2_l1), 'F24A430002504_MERusfyR/{}/{}'.format(indiv, readfile1_l2), 'F24A430002504_MERusfyR/{}/{}'.format(indiv, readfile2_l2)], 
#            outputs=['{}_trimmed.txt'.format(indiv), '{}_forward_paired.fq.gz'.format(indiv), '{}_reverse_paired.fq.gz'.format(indiv)],
#            cores=1,
#            memory='20g',
#            walltime= '03:00:00',
#            account='jpannell_merc_omics_dlj') << """
#        zcat F24A430002504_MERusfyR/{}/{} F24A430002504_MERusfyR/{}/{} | gzip > {}_1.fq.gz
#        zcat F24A430002504_MERusfyR/{}/{} F24A430002504_MERusfyR/{}/{} | gzip > {}_2.fq.gz
#        fastp -i {}_1.fq.gz -I {}_2.fq.gz -o {}_forward_paired.fq.gz -O {}_reverse_paired.fq.gz
#        echo 'ok' > {}_trimmed.txt
#       """.format(indiv, readfile1_l1, indiv, readfile1_l2, indiv, indiv, readfile2_l1, indiv, readfile2_l2, indiv, indiv, indiv, indiv, indiv, indiv)
        
####### Mapping on Mercurialis reference genome:

# indexing genomes
#gwf.target('indexing_genome',
#	inputs=['GCA_937616625.2.fasta'], 
#	outputs=['GCA_937616625.2.index.amb'],
#	cores=1,
#	memory='10g',
#	walltime= '1:00:00') << """
#bwa index -p GCA_937616625.2.index GCA_937616625.2.fasta
#samtools faidx GCA_937616625.2.fasta
#picard CreateSequenceDictionary R=GCA_937616625.2.fasta O=GCA_937616625.2.dict
#""".format()

# Mapping bwa
#for indiv in lst:
#	gwf.target('mapping_BWA_{}'.format(indiv),
#		inputs=['GCA_937616625.2.fasta', '{}_forward_paired.fq.gz'.format(indiv), '{}_reverse_paired.fq.gz'.format(indiv)], 
#		outputs=['{}.bam'.format(indiv)],
#		cores=12,
#		memory='30g',
#		walltime= '12:10:00',
#		account='jpannell_merc_omics_dlj') << """
#	bwa mem -M -t 12 GCA_937616625.2.index {}_forward_paired.fq.gz {}_reverse_paired.fq.gz | samtools sort -@ 12 -O bam -o {}.bam
#			""".format(indiv, indiv, indiv, indiv)

# Filtering bam:

for indiv in lst:
 	gwf.target('sort_and_MarkDuplicates_{}'.format(indiv), 
		inputs=['{}.bam'.format(indiv)], 
		outputs=['{}_MarkDup.bam'.format(indiv)],
		cores=2,
		memory='30g',
		walltime= '04:00:00',
		account='jpannell_merc_omics_dlj') << """
	samtools sort -O bam -o {}_sorted.bam {}.bam
	samtools index {}_sorted.bam
	picard AddOrReplaceReadGroups I={}_sorted.bam O={}_corr_header.bam RGID=intial RGLB=lib1 RGPL=illumina RGPU=unit1 RGSM={}
	picard MarkDuplicates -I {}_corr_header.bam -M {}_metrics.txt -O {}_MarkDup.bam
	samtools index {}_MarkDup.bam
	rm {}_corr_header.bam
	rm {}_sorted.bam
		""".format(indiv, indiv, indiv, indiv, indiv, indiv, indiv, indiv, indiv, indiv, indiv, indiv)

### Evaluation of the success of the mapping: 
#for indiv in lst:
# 	gwf.target('mapping_evaluation_{}'.format(indiv), 
#		inputs=['{}_MarkDup.bam'.format(indiv)], 
#		outputs=['{}_stats.csv'.format(indiv)],
#		cores=1,
#		memory='30g',
#		walltime= '04:00:00',
#		account='jpannell_merc_omics_dlj') << """
#    module load samtools/1.19.2
#    samtools depth {}_MarkDup.bam | cut -f 3 > {}_stats.csv
#		""".format(indiv, indiv, indiv, indiv)
