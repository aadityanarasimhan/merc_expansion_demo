# Steps to phase data using SHAPEIT5

To phase the VCF ([produced here](../variant_calling)), we used a Snakemake pipeline. 

The conda YAML file:

```
name: phasing
channels:
  - conda-forge
  - bioconda 
dependencies:
  - htslib=1.21
  - boost=1.85
  - shapeit5=5.1.1
```

Uses recombination maps (in the genetic map format, with cM) produced in [../recomb](../recomb) and a [config file](config.yaml) with some variable names (of recombination maps and contig names).
