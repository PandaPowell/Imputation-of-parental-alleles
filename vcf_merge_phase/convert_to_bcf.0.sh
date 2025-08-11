#!/bin/bash
#SBATCH --mem=10G
#SBATCH -c10
#SBATCH -n1
#SBATCH --array=21-22

# Create bcf scripts per chromosome

i=${SLURM_ARRAY_TASK_ID}

# convert vcf file to bcf and index

mkdir -p bcf_files

bcftools view /data/GENR3/Imputed/1000G_PhaseIIIv5/chr${i}.dose.vcf.gz --threads 10 -O b -o ./bcf_files/GENR3_kids_Chr${i}.dose.bcf

bcftools index ./bcf_files/GENR3_kids_Chr${i}.dose.bcf
  
#bcftools filter -e 'R2<=0.95' /data/GENR3/Imputed/1000G_PhaseIIIv5/chr${i}.dose.vcf.gz --threads 10 |
# bcftools filter -e 'MAF<0.01' | bcftools norm -m + | bcftools filter -e 'AC==0 || AC==AN' | bcftools view --types snps | 
# bcftools view -O z -o ./kids/GENR3_kids_Chr${i}.dose.2.vcf.gz

#bcftools filter -e 'R2<=0.95' /home/r055442/GENR4/Imputed/1000G_PhaseIIIv5/GenR_Kids/GenRKids_IDC_Chr${i}.dose.vcf.gz --threads 10 |
# bcftools filter -e 'MAF<0.01' | bcftools filter -e 'AC==0 || AC==AN' |
# bcftools view --types snps | bcftools view -O z -o ./kids/GENR4_kids_Chr${i}.dose.2.vcf.gz

#bcftools filter -e 'R2<=0.95' /home/r055442/GENR-Parents/Imputed/1000G_PhaseIIIv5/GENR_parents_Chr${i}.dose.vcf.gz --threads 10 | bcftools filter -e 'MAF<0.01' | bcftools filter -e 'AC==0 || AC==AN' | bcftools view --types snps | bcftools view -O z -o ./parents/GENR_parents_Chr${i}.dose.vcf.2.gz