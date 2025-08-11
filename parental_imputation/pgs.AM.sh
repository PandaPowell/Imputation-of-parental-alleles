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
cohort2=( NA NA focus_13 NA focus_9 NA focus_5 )

for j in {2..6..2}
do

mkdir -p "./PGS/${cohort[$j]}"

echo "Regression to ${cohort[$j]} phenotypes"

/opt/software/versions/Python-3.8.3/bin/python3.8 ~/bin/pgs.py ./PGS/${cohort2[$j]}/AM_Height_${cohort2[$j]} \
                                                  --pgs ./PGS/combined.pgs.txt \
                                                  --phenofile ./BMI_Height_pheno_snipar.txt \
                                                  --covar ./BMI_cov_${cohort2[$j]}.txt \
                                                  --phen_index $j \
                                                  --scale_phen \
                                                  --scale_pgs \
                                                  --h2f 0.554,0.044
done
echo "Done!"