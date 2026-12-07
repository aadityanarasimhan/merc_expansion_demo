# Steps to run fineSTRUCTURE

Note that fineSTRUCTURE (we use v4.1.1) is installed and in your path... here it assumes that it is in your path and can be called using `fs`

## Making input files 

To run fineSTRUCTURE, we first needed to get all the input files in the correct format. For this, we used a [python script](). The inputs required phased VCFs generated in [this directory](../phasing), recombination maps generated [here](../recomb), and sample IDs from the [general metadata file](../admixture/metadata360_fs.csv).

We produced the required input files using two Python scripts, one to process the [VCF and ID files](make_input_files2.py) and one for the [recombination map](make_input_recMap2.py). 

```
python make_input_files2.py -vcf ecorama360_nosing_filt_phased_WAG.vcf -o ecorama360_fs_WAG
python make_input_recMap2.py -rml recomb.maps.txt -p ecorama360_fs_WAG.pos_file -o ecorama360_fs_WAG
```

where the `recomb.maps.txt` file was, and `ecorama360_fs_WAG.pos_file` from the first `make_input_files2.py` script.

```
recombMaps/second_pyrho_NC_065570.1_NL_100bp.rmap_reduced
recombMaps/second_pyrho_NC_065571.1_NL_100bp.rmap_reduced
recombMaps/second_pyrho_NC_065572.1_NL_100bp.rmap_reduced
recombMaps/second_pyrho_NC_065573.1_NL_100bp.rmap_reduced
recombMaps/second_pyrho_NC_065574.1_NL_100bp.rmap_reduced
recombMaps/second_pyrho_NC_065575.1_NL_100bp.rmap_reduced
recombMaps/second_pyrho_NC_065576.1_NL_100bp.rmap_reduced
recombMaps/second_pyrho_NC_065577.1_NL_100bp.rmap_reduced
```

Recombination maps produced [earlier](../recomb) were reduced using `python collapse_recombMaps.py -rml recomb.maps.txt`, the script for which is found [here](collapse_recombMaps.py), and the recomb maps input used for this was 
```
second_pyrho_NC_065570.1_NL_100bp.rmap
second_pyrho_NC_065571.1_NL_100bp.rmap
second_pyrho_NC_065572.1_NL_100bp.rmap
second_pyrho_NC_065573.1_NL_100bp.rmap
second_pyrho_NC_065574.1_NL_100bp.rmap
second_pyrho_NC_065575.1_NL_100bp.rmap
second_pyrho_NC_065576.1_NL_100bp.rmap
second_pyrho_NC_065577.1_NL_100bp.rmap
```
these were produced in the recombination mapping [directory](../recomb)

## Running fineSTRUCTURE

Finally, with the input files we are ready to run fineSTRUCTURE, which is done over 4 stages. 

First, we run the general command 
```
fs ecorama360_fs_WAG -idfile ecorama360_fs_WAG.id_file -phasefiles ecorama360_fs_WAG.hap_file -recombfiles ecorama360_fs_WAG_cp_rec_file.txt -v -n -hpc 1 -go
```
This produces a set of commands for the first step. Commands for subsequent steps are obtained by running `fs ecorama360_fs_WAG.cp -go` in the working directory. 

### Step 1

Run as an array job, you should have as many jobs as samples

```
SEEDFILE=ecorama360_fs_WAG/commandfiles/commandfile1.txt

SEED=$(sed -n ${SLURM_ARRAY_TASK_ID}p $SEEDFILE)

eval $SEED
```

### Step 2

Again, run as an array job, with as many jobs as samples

```
SEEDFILE=ecorama360_fs_WAG/commandfiles/commandfile2.txt

SEED=$(sed -n ${SLURM_ARRAY_TASK_ID}p $SEEDFILE)

eval $SEED
```

### Step 3

```
SEEDFILE=ecorama360_fs_WAG/commandfiles/commandfile3.txt

SEED=$(sed -n ${SLURM_ARRAY_TASK_ID}p $SEEDFILE)

eval $SEED
```

This is just one job

### Step 4

```
SEEDFILE=ecorama360_fs_WAG/commandfiles/commandfile4.txt

SEED=$(sed -n ${SLURM_ARRAY_TASK_ID}p $SEEDFILE)

eval $SEED
```

this is two jobs.

To reiterate: the various `/commandfiles/` are produced by running the `fs ecorama360_fs_WAG.cp` commands. 

## Plotting 

Using [FinestructureDendrogram.R](FinestructureDendrogram.R) and [FinestructureLibrary.R](FinestructureLibrary.R), provided by the authors of the software, we plotted dendrograms and a PCA of the fineSTRUCTURE coancestry matrix. The relevant outputs of the analyses which we use are:

1. `ecorama360_fs_WAG_linked.chunkcounts.out`
2. `ecorama360_fs_WAG_linked_mcmc.xml`
3. `ecorama360_fs_WAG_linked_tree.xml`

We used [this R script](ms_fig_plot.R) for visualisations. 

Here's part of where we generate some columns for the [metadata file](../admixture/metadata360_fs.csv). These are the fineSTRUCTURE cluster assignments based on where we slice the dendrogram. After L73 in the plotting script, we ran the following lines

```
samples <- read.csv("metadata360.csv")
samples$fs_lv5 <- cutree(dendro,k=5)[samples$sample_name]
samples[samples$sample_name=="IL2_F3", "fs_lv5"] <- 
  samples[samples$sample_name=="IL2_F2", "fs_lv5"]
samples[samples$sample_name=="FR2_F2", "fs_lv5"] <- 
  samples[samples$sample_name=="FR2_F3", "fs_lv5"]

samples$fs_lv6 <- cutree(dendro,k=6)[samples$sample_name]
samples[samples$sample_name=="IL2_F3", "fs_lv6"] <- 
  samples[samples$sample_name=="IL2_F2", "fs_lv6"]
samples[samples$sample_name=="FR2_F2", "fs_lv6"] <- 
  samples[samples$sample_name=="FR2_F3", "fs_lv6"]

samples$fs_lv7 <- cutree(dendro,k=7)[samples$sample_name]
samples[samples$sample_name=="IL2_F3", "fs_lv7"] <- 
  samples[samples$sample_name=="IL2_F2", "fs_lv7"]
samples[samples$sample_name=="FR2_F2", "fs_lv7"] <- 
  samples[samples$sample_name=="FR2_F3", "fs_lv7"]
write.csv(samples, file="metadata360_fs.csv")
```
These specify the cluster assignment at dendrogram level k=5 (5 groups) and so on. Two samples, IL2_F3 and FR2_F2 were wrongly assigned to another cluster, so we corrected their cluster assignments here, which are in the final [metadata file](../admixture/metadata360_fs.csv).

The colours and cluster names we use in the manuscript are 
```
values = c('IT_adriatic'='#D05F77', 'cz_at'='#C8743D', 'leading_edge'='#2F8C6B',
                                'central'='#3D6BB1', 'rear_edge'='#7C3DB1', "between" = "grey80")
```
Where, 
```
name            fs_lv5      final name in MS
IT_adriatic      1          adriatic
cz_at            2          central E
leading_edge     3          leading edge
central          4          central
rear_edge        5          rear edge
rear_edge        5
```

The final figures are:
1. full PCA [fig1_fs5_pca_all.pdf](fig1_fs5_pca_all.pdf)
2. PCA 1 and 2 [fig1_fs5_pca12.pdf](fig1_fs5_pca12.pdf)
3. dendrogram for Fig 1 main text [fig1_fs5_tree.pdf](fig1_fs5_tree.pdf)
4. also a heatmap of the coancestry matrix [ecorama360_fs_WAG_Coancestry_norm.pdf](ecorama360_fs_WAG_Coancestry_norm.pdf)
