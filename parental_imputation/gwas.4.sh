#!/bin/bash
#SBATCH --mem=50G
#SBATCH -c10
#SBATCH -n1
#SBATCH --array=1-22

## Files needed
#1 phased genotypes in bgen format
#2 KING kinship file
#3 age & sex file

i=${SLURM_ARRAY_TASK_ID}

# Next we impute missing parental genotypes
# Optional 
                                                  
/opt/software/versions/Python-3.8.3/bin/python3.8 ~/bin/gwas.py ../tb_sk_snipar_pheno.txt \
                                                  --bgen /home/r055442/GenR_trio_duos/European/EU_phased_bgen/EU_GENR_parent_kids_Chr@_Phased \
                                                  --imp /home/r055442/GenR_trio_duos/European/snipar/GENRchr_@ \
                                                  --phen_index 1 \
                                                  --covar ../cov_file_focus_13.txt \
                                                  --out ./snipar/GENR_ \
                                                  --chr_range ${i} \
                                                  --threads 10