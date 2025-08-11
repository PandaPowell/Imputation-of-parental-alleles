#!/bin/bash
#SBATCH --mem=10G
#SBATCH -c20
#SBATCH -n1

plink19 --bfile Unphased_plink/EU_trio_duos_qc --indep-pairwise 50 10 0.1 --nonfounders --pca --out trios_duos_PCAs