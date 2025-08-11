#!/bin/bash
#SBATCH --mem=10G
#SBATCH -c10
#SBATCH -n1

# Files needed
#1 phased genotypes in bgen format
#2 KING kinship file
#3 age & sex file

# Lastly we calculate the scores

cohort=( NA focus_13 NA focus_9 NA focus_5 )
covariate=( NA focus_13 NA focus_9 NA focus_5 )

for j in {1..5..2}
do

mkdir -p ./PGS/${cohort[$j]}

echo "Regression to ${cohort[$j]} phenotypes"

/opt/software/versions/Python-3.8.3/bin/python3.8 ~/bin/pgs.py ./PGS/${cohort[$j]}/74_SNPs_nonIMP_${cohort[$j]} \
                                                  --pgs ./PGS/combined.pgs.txt \
                                                  --phenofile ../tb_sk_snipar_pheno.txt \
                                                  --phen_index $j \
                                                  --covar ../cov_file_${cohort[$j]}.txt \
                                                  --scale_phen \
                                                  --no_am_adj \
                                                  --scale_pgs
done
echo "Done!"