# GEA using BayPass

The entire GEA pipeline was run in Snakemake, using [this Snakefile](Snakefile). 

The Snakefile uses the following scripts:
1. `splitter.py` to split samples based on populations
2. `config.yaml` and `wza.yaml` containing info about datasets and the conda environment used
3. `general_WZA_script.py` to run WZA on BayPass files
4. `baypass_utils.R` utility functions provided by BayPass authors
5. `make_csv.R`, `plot_gea_manh.R` -- used in the pipeline to make plots and datasets for all used variables
6. `make_geno_file.py` convert to the format baypass needs (allele counts)
7. `36pops_covariates+PCs+leaky`: rows 1-19 are bioclim 1-19, row 20-22 are PCs 1-3, row 24 is whether mediterranean (1) or not (0) in 23, then 24-27 are Leakiness incidence in females, Leakiness incidence in males, degree of leakiness in females, degree of leakiness in males from [Nguyen and Pannell 2026](https://academic.oup.com/jeb/article/39/11/1326/8707704). These last four variables are not analysed in the present paper, so **ignore**. Populations are in the same order as in [pop_names_order](pop_names_order)


Part of Figure 4 in the main paper is made using `ms_plot_b.R`. 
