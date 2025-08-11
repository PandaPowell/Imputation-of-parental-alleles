#!/bin/bash
#SBATCH --mem=250G
#SBATCH -c10
#SBATCH -n1
#SBATCH --array=1-21

# Files needed
#1 phased genotypes in bgen format
#2 KING kinship file
#3 age & sex file

i=${SLURM_ARRAY_TASK_ID}

# Step 1, filter out all non_eu IDs and perform king ship analysis
# Make sure no pedigree info is present in fam file
plink2 -bfile /home/r055442/GenR_trio_duos/combined_genotypes/parents_kids_combined --keep EU_families.1.txt --make-bed --out EU_parents_kids_combined
king -b /home/r055442/GenR_trio_duos/European/EU_parents_kids_combined.bed --related 1

mkdir EU_phased_bgen
# Step 2, filter out non-eu IDs from bgen files
sbatch filter_bgen.0.sh

mkdir snipar
# The first step is to infer the identity-by-descent (IBD) segments shared between siblings
sbatch ibd.1.sh
                                                  
# Next we impute missing parental genotypes
sbatch impute.2.sh
                                                  
# Lastly we calculate the scores

echo "Calculating scores"

/opt/software/versions/Python-3.8.3/bin/python3.8 ~/bin/pgs.py ./PGS/chr${i}_direct \
                                                  --bgen /home/r055442/GenR_trio_duos/Phased_bgen/Ody3_GENR_parent_kids_Chr${i}_Phased \
                                                  --imp ./snipar/GENRchr_${i} \
                                                  --weights snipar_weights.txt \
                                                  --SNP SNP \
                                                  --beta_col BETA \
                                                  --A1 A1 \
                                                  --A2 A2
echo "Done!"

cohort=( NA focus_13 NA focus_9 NA focus_5 )
covariate=( NA focus_13 NA focus_9 NA focus_5 )

for j in {1..5..2}
do

mkdir ./PGS/${cohort[$j]}

echo "Regression to ${cohort[$j]} phenotypes"

/opt/software/versions/Python-3.8.3/bin/python3.8 ~/bin/pgs.py ./PGS/${cohort[$j]}/chr${i}_direct_${cohort[$j]} \
                                                  --pgs chr${i}_direct.pgs.txt \
                                                  --phenofile tb_sk_snipar_pheno.txt \
                                                  --phen_index $j
done
echo "Done!"