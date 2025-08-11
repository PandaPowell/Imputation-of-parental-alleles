#!/bin/bash
#SBATCH --mem=50G
#SBATCH -c10
#SBATCH -n1
#SBATCH --array=1-22

i=${SLURM_ARRAY_TASK_ID}

plink2 --vcf kids/GENR3_kids_Chr${i}.dose.2.vcf.gz --snps-only --maf 0.01 --make-bed --max-alleles 2 --set-all-var-ids @:#:\$1:\$2 --new-id-max-allele-len 32 missing --out kids/GENR3_kids_Chr${i}
plink2 --vcf kids/GENR4_kids_Chr${i}.dose.2.vcf.gz --snps-only --maf 0.01 --make-bed --max-alleles 2 --set-all-var-ids @:#:\$1:\$2 --new-id-max-allele-len 32 missing --out kids/GENR4_kids_Chr${i}
plink2 --vcf parents/GENR_parents_Chr${i}.dose.vcf.2.gz --snps-only --maf 0.01 --make-bed --max-alleles 2 --set-all-var-ids @:#:\$1:\$2 --new-id-max-allele-len 32 missing --out parents/GENR_parents_Chr${i}