#!/bin/bash
#SBATCH --mem=50G
#SBATCH -c10
#SBATCH -n1

plink19 --bfile ./kids/GENR3_kids_Chr1 --merge-list genr3_files.txt --alleleACGT --make-bed --keep-allele-order --out ./kids/GenR3_kids
plink19 --bfile ./kids/GENR4_kids_Chr1 --merge-list genr4_files.txt --alleleACGT --make-bed --keep-allele-order --out ./kids/GenR4_kids
plink19 --bfile ./parents/GENR_parents_Chr1 --merge-list genrp_files.txt --alleleACGT --make-bed --keep-allele-order --out ./parents/GENR_parents