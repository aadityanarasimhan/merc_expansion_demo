# Steps to run fineSTRUCTURE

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
