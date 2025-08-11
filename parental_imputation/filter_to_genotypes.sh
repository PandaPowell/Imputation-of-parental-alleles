#!/bin/bash
#SBATCH --mem-per-cpu=8G
#SBATCH -c1
#SBATCH -n1
#SBATCH --array=1-22

i=${SLURM_ARRAY_TASK_ID}

~/bin/qctool_v2.2.0 -g EU_phased_bgen/EU_GENR_parent_kids_Chr${i}_Phased.bgen -incl-snpids 500k_genotypes.txt -og EU_phased_bgen_geno/EU_GENR_parent_kids_Chr${i}_Phased_genos.bgen