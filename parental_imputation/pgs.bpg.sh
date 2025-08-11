#!/bin/bash
#SBATCH --mem=10G
#SBATCH -c2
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
--weights /home/r055442/GenR_trio_duos/European/TB_snps_GWS.txt \
--SNP SNP \
--beta_col b \
--A1 A1 \
--A2 A2 \
--bpg

echo "Done!"
