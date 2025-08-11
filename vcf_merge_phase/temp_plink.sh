#!/bin/bash
#SBATCH --mem=50G
#SBATCH -c10
#SBATCH -n1

plink19 --bfile ./parents/GENR_p_w_off_newID2 --exclude ./merged/parents_kids_combined-merge.missnp --bmerge ./kids/GenR3_4_combined.bed ./kids/GenR3_4_combined.bim ./kids/GenR3_4_combined.fam --geno 0.01 --keep-allele-order --make-bed --out ./merged/parents_kids_combined
