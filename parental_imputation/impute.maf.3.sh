#!/bin/bash
#SBATCH --mem=250G
#SBATCH -c20
#SBATCH -n1
#SBATCH --array=1-22

## Files needed
#1 phased genotypes in bgen format
#2 KING kinship file
#3 age & sex file

i=${SLURM_ARRAY_TASK_ID}

# Next we impute missing parental genotypes
# Optional --
                                                  
/opt/software/versions/Python-3.8.3/bin/python3.8 ~/bin/impute.py \
                                                  --bgen /home/r055442/GenR_trio_duos/European/EU_phased_bgen/EU_GENR_parent_kids_Chr@_Phased \
                                                  --ibd /home/r055442/GenR_trio_duos/European/snipar/GENR_chr_${i}.ibd \
                                                  --king king.kin0 \
                                                  --agesex agesex.txt \
                                                  --out ./snipar/maf/GENRchr_${i} \
                                                  --chr_range ${i} \
                                                  --pcs PCs.txt \
                                                  -find_optimal_pc \
                                                  --threads 10