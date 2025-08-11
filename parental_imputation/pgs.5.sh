#!/bin/bash
#SBATCH --mem=10G
#SBATCH -c10
#SBATCH -n1

# Files needed
#1 phased genotypes in bgen format
#2 KING kinship file
#3 age & sex file

# Merge scores seperated by chromosome
Rscript ./combine_PGS.R

# Lastly we calculate the scores

cohort=( NA focus_13 NA focus_9 NA focus_5 )
covariate=( NA focus13 NA focus9 NA focus5 )

for j in {1..5..2}
do

mkdir -p ./PGS/${cohort[$j]}

echo "Regression to ${cohort[$j]} phenotypes"

#--covar ../cov_file_${cohort[$j]}.txt \

/opt/software/versions/Python-3.8.3/bin/python3.8 ~/bin/pgs.py ./PGS/${cohort[$j]}/BMI_${cohort[$j]} \
                                                  --pgs ./PGS/combined.pgs.txt \
                                                  --phenofile ./BMI_Height_pheno_snipar.txt \
                                                  --covar ./BMI_cov_${cohort[$j]}.txt \
                                                  --phen_index $j \
                                                  --scale_phen \
                                                  --scale_pgs
done
echo "Done!"



tail "PGS/focus_13/BMI_focus_13.2.effects.txt"
tail "PGS/focus_9/BMI_focus_9.2.effects.txt"
tail "PGS/focus_5/BMI_focus_5.2.effects.txt"