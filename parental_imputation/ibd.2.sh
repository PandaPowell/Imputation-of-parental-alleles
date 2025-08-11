#!/bin/bash
#SBATCH --mem=50G
#SBATCH -c10
#SBATCH -n1
#SBATCH --array=1-22

# Files needed
#1 phased genotypes in bgen format
#2 KING kinship file
#3 age & sex file

i=${SLURM_ARRAY_TASK_ID}

# The first step is to infer the identity-by-descent (IBD) segments shared between siblings

/opt/software/versions/Python-3.8.3/bin/python3.8 ~/bin/ibd.py \
                                                  --bgen /home/r055442/GenR_trio_duos/European/EU_phased_bgen_geno/EU_GENR_parent_kids_Chr${i}_Phased_genos \
                                                  --king king.kin0 \
                                                  --agesex agesex.txt \
                                                  --out ./snipar/GENR_ \
                                                  --threads 10 \
                                                  --ld_out \
                                                  --chrom ${i}