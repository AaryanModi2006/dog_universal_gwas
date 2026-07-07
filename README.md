# Dog Universal GWAS Runner

A reusable pipeline that runs a GEMMA GWAS for ANY trait, reusing the genotypes and
kinship matrix built in dog_mitf_gwas_project. No trait-specific code — just drop in
a lookup and run.

## Shared inputs (built by dog_mitf_gwas_project — reused, do NOT regenerate)
- Genotypes:  /media/caronelab/6TB_drive/Dog_Genome_Project/processed_data/gemma/dogs_numchr.{bed,bim,fam}
- Kinship:    /media/caronelab/6TB_drive/Dog_Genome_Project/processed_data/gemma/dogs_kinship.cXX.txt

## Outputs
- /media/caronelab/6TB_drive/Dog_Genome_Project/processed_data/universal_gwas/<trait>/

## How to run a new trait
1. Put a lookup file in metadata/ with columns:  VCF_ID  Breed  Sex  phenotype
   (phenotype coded 2=case, 1=control, NA=unused)
2. Run:
       conda activate dog_gwas
       bash scripts/run_gwas.sh <lookup_file> <trait_name>
   Example:
       bash scripts/run_gwas.sh phenotype_lookup_earlength.tsv ear_length

## Files
- scripts/run_gwas.sh          one-shot runner (phenotype -> GEMMA -> plot -> report)
- scripts/build_phenotype.R    universal phenotype builder (any standard lookup)
- scripts/08_plot_results.R    Manhattan plotter (copied from MITF project)
