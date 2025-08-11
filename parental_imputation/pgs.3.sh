#!/bin/bash
#SBATCH --mem=10G
#SBATCH -c10
#SBATCH -n1
#SBATCH --array=1-22

i=${SLURM_ARRAY_TASK_ID}

# First we construct the polygenic risk scores based on the observed/imputed genotypes created previously

# Files needed:
# weights file - text file containing SNP-id, beta, effect and alternative alleles. The column names can be specified using SNP, beta_col, A1, A2 arguments

mkdir -p ./PGS

echo "Calculating scores"

/opt/software/versions/Python-3.8.3/bin/python3.8 ~/bin/pgs.py ./PGS/chr${i}_direct \
--bgen /home/r055442/GenR_trio_duos/European/EU_phased_bgen/EU_GENR_parent_kids_Chr${i}_Phased \
--imp /home/r055442/GenR_trio_duos/European/snipar/GENRchr_${i} \
--weights ../snipar_weights.txt \
--SNP SNP \
--beta_col BETA \
--A1 A1 \
--A2 A2

echo "Done!"

# Merge scores seperated by chromosome
Rscript ./PGS/combine_PGS.R

# Lastly we calculate the scores for each of the focus cohorts
# Here you will need a phenotype file, the code below loops through the column names of the phenotype file which represent different focus cohorts
# You will also need a covariate file for each focus cohort

cohort=( NA focus_13 NA focus_9 NA focus_5 )
covariate=( NA focus_13 NA focus_9 NA focus_5 )

for j in {1..5..2}
do

mkdir -p ./PGS/${cohort[$j]}

echo "Regression to ${cohort[$j]} phenotypes"

/opt/software/versions/Python-3.8.3/bin/python3.8 ~/bin/pgs.py ./PGS/${cohort[$j]}/74_SNPs_${cohort[$j]} \
                                                  --pgs ./PGS/combined.pgs.txt \
                                                  --phenofile ../tb_sk_snipar_pheno.txt \
                                                  --phen_index $j \
                                                  --covar ../cov_file_${cohort[$j]}.txt \
                                                  --scale_phen \
                                                  --scale_pgs
done
echo "Done!"