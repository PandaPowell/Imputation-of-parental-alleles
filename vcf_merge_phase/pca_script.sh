#!/bin/bash
#SBATCH --mem=10G
#SBATCH -N1
#SBATCH -n1

plink --bfile GenR_kids_w_par_newID --indep-pairwise 50 10 0.1 --nonfounders --pca --out GenR_kids_w_parents_PCAs