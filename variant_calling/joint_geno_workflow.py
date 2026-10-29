import os
import pandas as pd
import sys
from gwf import Workflow

gwf = Workflow()

### This workflow performs the mapping and genotyping of 360 individual of natural populations of Mercurialis annua
### THIS RUNS IN THE conda environment mapping

lst=['CH1_F1','CH1_M5','CH2_M4','CH3_M3','CZ1_M2','CZ2_M1','CZ3_F5','DE1_F4','DE2_F3','DE3_F2','FR1_F1','FR1_M5','FR2_M4','FR3_M3','IL1_M2','IL2_M1','IL3_F5','NL1_F4','NL2_F3','NL3_F2','UK1_F1','UK1_M5','UK2_M4','UK3_M3',
'CH1_F2','CH2_F1','CH2_M5','CH3_M4','CZ1_M3','CZ2_M2','CZ3_M1','DE1_F5','DE2_F4','DE3_F3','FR1_F2','FR2_F1','FR2_M5','FR3_M4','IL1_M3','IL2_M2','IL3_M1','NL1_F5','NL2_F4','NL3_F3','UK1_F2','UK2_F1','UK2_M5','UK3_M4',
'CH1_F3','CH2_F2','CH3_F1','CH3_M5','CZ1_M4','CZ2_M3','CZ3_M2','DE1_M1','DE2_F5','DE3_F4','FR1_F3','FR2_F2','FR3_F1','FR3_M5','IL1_M4','IL2_M3','IL3_M2','NL1_M1','NL2_F5','NL3_F4','UK1_F3','UK2_F2','UK3_F1', 'UK3_M5','CH1_F4','CH2_F3','CH3_F2','CZ1_F1','CZ1_M5','CZ2_M4','CZ3_M3','DE1_M2','DE2_M1','DE3_F5','FR1_F4','FR2_F3','FR3_F2','IL1_F1','IL1_M5','IL2_M4','IL3_M3','NL1_M2','NL2_M1','NL3_F5','UK1_F4','UK2_F3','UK3_F2',
'CH1_F5','CH2_F4','CH3_F3','CZ1_F2','CZ2_F1','CZ2_M5','CZ3_M4','DE1_M3','DE2_M2','DE3_M1','FR1_F6','FR2_F4','FR3_F3','IL1_F2','IL2_F1','IL2_M5','IL3_M4','NL1_M3','NL2_M2','NL3_M1','UK1_F5','UK2_F4','UK3_F3',
'CH1_M1','CH2_F5','CH3_F4','CZ1_F3','CZ2_F2','CZ3_F1','CZ3_M5','DE1_M4','DE2_M3','DE3_M2','FR1_M1','FR2_F5','FR3_F4','IL1_F3','IL2_F2','IL3_F1','IL3_M5','NL1_M4','NL2_M3','NL3_M2','UK1_M1','UK2_F5','UK3_F4',
'CH1_M2','CH2_M1','CH3_F5','CZ1_F4','CZ2_F3','CZ3_F2','DE1_F1','DE1_M5','DE2_M4','DE3_M3','FR1_M2','FR2_M1','FR3_F5','IL1_F4','IL2_F3','IL3_F2','NL1_F1','NL1_M5','NL2_M4','NL3_M3','UK1_M2','UK2_M1','UK3_F5',
'CH1_M3','CH2_M2','CH3_M1','CZ1_F5','CZ2_F4','CZ3_F3','DE1_F2','DE2_F1','DE2_M5','DE3_M4','FR1_M3','FR2_M2','FR3_M1','IL1_F5','IL2_F4','IL3_F3','NL1_F2','NL2_F1','NL2_M5','NL3_M4','UK1_M3','UK2_M2','UK3_M1',
'CH1_M4','CH2_M3','CH3_M2','CZ1_M1','CZ2_F5','CZ3_F4','DE1_F3','DE2_F2','DE3_F1','DE3_M5','FR1_M4','FR2_M3','FR3_M2','IL1_M1','IL2_F5','IL3_F4','NL1_F3','NL2_F2','NL3_F1','NL3_M5','UK1_M4','UK2_M3','UK3_M2', 
"P12_F1", "P12_F2", "P12_F3", "P12_F4", "P12_F5","P12_M1","P12_M2","P12_M3","P12_M4","P12_M5","P14_F1","P14_F2",
"P14_F3","P14_F4","P14_F5","P14_M1","P14_M2","P14_M3","P14_M4","P14_M5","P15_F1","P15_F2","P15_F3","P15_F4","P15_F5","P15_M1",
"P15_M2","P15_M3","P15_M4","P15_M5","P16_F1","P16_F2","P16_F3","P16_F4","P16_F5","P16_M1","P16_M2","P16_M3","P16_M4","P16_M5","P17_F1","P17_F2",
"P17_F3","P17_F4","P17_F5","P17_M1","P17_M2","P17_M3","P17_M4","P17_M5","P19_F1","P19_F2","P19_F3","P19_F4","P19_F5","P19_M1","P19_M2","P19_M3",
"P19_M4","P19_M5","P1_F1","P1_F2","P1_F3","P1_F4","P1_F5","P1_M1","P1_M2","P1_M3","P1_M4","P1_M5","P20_F1","P20_F2","P20_F3","P20_F4","P20_F5","P20_M1",
"P20_M2","P20_M3","P20_M4","P20_M5","P21_F1","P21_F2","P21_F3","P21_F4","P21_F5","P21_M1","P21_M2","P21_M3","P21_M4","P21_M5","P22_F1","P22_F2",
"P22_F3","P22_F4","P22_F5","P22_M1","P22_M2","P22_M3","P22_M4","P22_M5","P3_F1","P3_F2","P3_F3","P3_F4","P3_F5","P3_M1","P3_M2","P3_M3",
"P3_M4","P3_M5","P4_F1","P4_F2","P4_F3","P4_F4","P4_F5","P4_M1","P4_M2","P4_M3","P4_M4","P4_M5","P5_F1","P5_F2","P5_F3","P5_F4",
"P5_F5","P5_M1","P5_M2","P5_M3","P5_M4","P5_M5","P6_F1","P6_F2","P6_F3","P6_F4","P6_F5","P6_M1","P6_M2","P6_M3","P6_M4","P6_M5",
"P9_F1","P9_F2","P9_F3","P9_F4","P9_F5","P9_M1","P9_M2","P9_M3","P9_M4","P9_M5", 'huetii_annua']

lst_chrom_nucl=[
"ENA|OW569319|OW569319.1",
"ENA|OW569313|OW569313.1",
"ENA|OW569312|OW569312.1",
"ENA|OW569317|OW569317.1",
"ENA|OW569314|OW569314.1",
"ENA|OW569316|OW569316.1",
"ENA|OW569315|OW569315.1",
"ENA|OW569318|OW569318.1"
]

chrom_names=pd.read_csv('chromosomes_names.csv', header=None, sep=' ')

mhuetti=['huetii_annua']

#df=pd.read_csv('metadata.csv', header=0, sep='\t')

# markduplicates in M. huetti
#for indiv in mhuetti:
# 	gwf.target('MarkDuplicates_{}'.format(indiv), 
#		inputs=['{}_sorted.bam'.format(indiv)], 
#		outputs=['{}_MarkDup.bam'.format(indiv)],
#		cores=2,
#		memory='30g',
#		walltime= '04:00:00') << """
#	samtools index {}_sorted.bam
#	picard AddOrReplaceReadGroups I={}_sorted.bam O={}_corr_header.bam RGID=intial RGLB=lib1 RGPL=illumina RGPU=unit1 RGSM={}
#	picard MarkDuplicates -I {}_corr_header.bam -M {}_metrics.txt -O {}_MarkDup.bam
#	samtools index {}_MarkDup.bam
#	rm {}_corr_header.bam
#		""".format(indiv, indiv, indiv, indiv, indiv, indiv, indiv, indiv, indiv)


### Evaluation of the success of the mapping: 
#for indiv in lst:
#    for chrom in lst_chrom_nucl:
#        chrr = chrom.replace('|', '_')
#        gwf.target('mapping_evaluation_{}_{}'.format(indiv, chrr), 
#		    inputs=['{}_MarkDup.bam'.format(indiv)], 
#		    outputs=['{}_stats_{}.csv'.format(indiv, chrr)],
#		    cores=1,
#		    memory='30g',
#		    walltime= '04:00:00') << """
#        module load samtools/1.19.2
#        samtools index {}_MarkDup.bam
#        samtools depth {}_MarkDup.bam -r "{}" | cut -f 3 > {}_stats_{}.csv
#		    """.format(indiv, indiv, chrom,  indiv, chrr)


### Genotyping:

for chrom in lst_chrom_nucl:
    chrr = chrom.replace('|', '_')
    new_chrom_name=chrom_names[chrom_names[0]==chrom].iloc[0][1]
    gwf.target('bcftools_{}'.format(chrr),
        inputs=['list_bam.txt', 'GCA_937616625.2.fasta'],
        outputs=['{}_bcftools_April2026.vcf.gz'.format(new_chrom_name)],
        cores=1,
        memory='50g',
        walltime= '70:00:00') << """
    module load bcftools/1.16
    module load vcftools/0.1.16
    bcftools mpileup -Ou --max-depth 50 -q 30 -Q 30 -a DP,AD -r "{}" -f GCA_937616625.2.fasta -b list_bam.txt | bcftools call -m --format-fields GQ,GP -Ou | bcftools view -M2 -Ou | bcftools filter -g 4 -Ou | bcftools annotate --rename-chrs chromosomes_names.csv -Oz -o {}_bcftools_April2026.vcf.gz
    bcftools index -t {}_bcftools_April2026.vcf.gz
        """.format(chrom, new_chrom_name, new_chrom_name)
