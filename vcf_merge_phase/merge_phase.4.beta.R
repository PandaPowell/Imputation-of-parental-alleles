library(data.table)
library(readxl)
library(haven)
library(tidyverse)

# Before this script is run:
# STEP1: VCF files are filtered and formatted in bcftools using vcf_filter script
# STEP2: VCF files are converted to plink an combined using the convert_to_plink files
# STEP3: VCF files are then combined using the merge_plink.3.sh script

### In order to combine the mother/father child plink files we need to generate unique non-overlapping IDs in the fam files
# Additionally we need specify in the fam files the family relationships between siblings

# Remove all multi-alleleic snps plink can't handle these

# Remove snps with a significant batch effect

# Generate new SNP IDs

setwd("~/Nuture/vcf_merge_phase/")

# Identify overlapping snps and those that need to be flipped
g3 = fread("./kids/GenR3_kids.bim")
g3$SNP = paste(g3$V1, g3$V4, sep=":")
g4 = fread("./kids/GenR4_kids.bim")
g4$SNP = paste(g4$V1, g4$V4, sep=":")

over = merge(g4[g4$SNP %in% g3$SNP,], g3,"SNP") 
cat(nrow(over), "SNPs overlap between GENR3 and 4 \n")
flip =  over %>% filter(V5.x == "T" & V5.y == "A" | V5.x == "A" & V5.y == "T" | V5.x == "C" & V5.y == "G" | V5.x == "G" & V5.y == "C")

fwrite(over[,9], "./filter_files/g3_overlaping_snps.txt", row.names = F, quote = F, col.names = F, sep = " ")
fwrite(flip[,c(9,12,13,6,7)], "./filter_files/g3_flip_snps.txt", row.names = F, quote = F, col.names = F, sep = " ")

### GenR3 and GenR4 fam files need to be combined
# Filter overlaping snps, flip snps to align strand
plink_cmd2 = "plink19 --bfile ./kids/GenR3_kids --extract ./filter_files/g3_overlaping_snps.txt --flip ./filter_files/g3_flip_snps.txt --alleleACGT --make-bed --keep-allele-order --out ./kids/GenR3_tmp --threads 20"
system(plink_cmd2)

# Same for GenR4
plink_cmd4 = "plink19 --bfile ./kids/GenR4_kids --extract ./filter_files/g3_overlaping_snps.txt --make-bed --keep-allele-order --out ./kids/GenR4_tmp"
system(plink_cmd4)

# Merge files in plink and remove snps with excessive missing genotypes 1%
plink_cmd6 = "plink19 --bfile ./kids/GenR3_kids --bmerge ./kids/GenR4_kids.bed ./kids/GenR4_kids.bim ./kids/GenR4_kids.fam --geno 0.01 --keep-allele-order --make-bed --out ./kids/GenR3_4_combined"
system(plink_cmd6)

# Create new parent ids that don't overlap with the childs
genr = fread("./kids/GenR3_4_combined.fam")
parents = fread("./parents/GENR_parents.fam")
parents$V7 = seq(20000,19999+nrow(parents))
new_ids = parents[,c(1:2,3,7)]
fwrite(new_ids, "old_to_new_parent_ids.2.txt", col.names=F, row.names=F,quote=F, sep=" ")

# Update parents IDs
plink_cmd6.1 = "plink19 --bfile ./parents/GENR_parents --update-ids old_to_new_parent_ids.2.txt --keep-allele-order --make-bed --out ./parents/GENR_parent_newIDs"
system(plink_cmd6.1)

# Updat sex info
#sex = fread("/data/GENR-Parents/Genotyped/GENR_parents.fam")
#parents_w_sex = parents %>% left_join(sex,"V2")
#fwrite(parents_w_sex[,c(1,7,11)], "update_parents_sex.2.txt", col.names=F, row.names=F,quote=F, sep=" ")

# Update parents IDs
plink_cmd6.2 = "plink19 --bfile ./parents/GENR_parent_newIDs --update-sex update_parents_sex.3.txt --keep-allele-order --make-bed --out ./parents/GENR_parent_newIDs"
system(plink_cmd6.2)

# Get overlapping variants between parents and offspring and check for flips
parents = fread("parents/GENR_parent_newIDs.bim")
kids = fread("kids/GenR3_4_combined.bim")

parents$SNP = paste(parents$V1,parents$V4,sep=":")
kids$SNP = paste(kids$V1,kids$V4,sep=":")
overlap = merge(parents[parents$SNP %in% kids$SNP,], kids, "SNP")
cat(nrow(overlap), "SNPs overlap between GENR3 and 4 \n")
fwrite(overlap[,3], "parents_overlaping_snps.txt", row.names = F, quote = F, col.names = F, sep = " ")

flip =  overlap %>% filter(V5.x == "T" & V5.y == "A" | V5.x == "A" & V5.y == "T" | V5.x == "C" & V5.y == "G" | V5.x == "G" & V5.y == "C") %>%
  distinct(V2.y, .keep_all = T)
fwrite(flip[,3], "parents_flip_snps.txt", row.names=F, col.names=F, quote=F, sep=" ")

# Filter to only variants only overlapping between genotype files
plink_cmd7 = "plink19 --bfile ./parents/GENR_parent_newIDs --extract parents_overlaping_snps.txt --alleleACGT --keep-allele-order --make-bed --out ./parents/GENR_p_w_off_newID2"
system(plink_cmd7)

# Then merge child and parent plink files
plink_cmd9 = "plink19 --bfile ./parents/GENR_p_w_off_newID2 --exclude ./merged/parents_kids_combined-merge.missnp --bmerge ./kids/GenR3_4_combined.bed ./kids/GenR3_4_combined.bim ./kids/GenR3_4_combined.fam --geno 0.01 --keep-allele-order --make-bed --out ./merged/parents_kids_combined"
system(plink_cmd9)

# Further QC
plink_cmd10 = "plink19 --bfile ./merged/parents_kids_combined --mind 0.01 --make-bed --maf 0.01 --nonfounders --out ./merged/parents_kids_combined_qc"
system(plink_cmd10)

# FID = IID
fam = fread("./merged/parents_kids_combined_qc.fam")
fwrite(fam[,c(2,2,3,4,5,6)], "./merged/parents_kids_combined_qc.fam", quote=F, row.names=F, col.names=F, sep = "\t")

# Use kinship to assign parents
king = "king -b ./merged/parents_kids_combined_qc.bed --related --degree 1"
system(king)

kin = fread("king.kin0")
kin2 = kin[Kinship >= 0.177]
#ped = fread("kingupdateparents.txt")
parent_sex = fread("update_parents_sex.3.txt")
colnames(parent_sex) = c("FID","ID2", "sex")

kin3 = kin2[,c(1:4,14)] %>% left_join(parent_sex,"ID2") %>% group_by(ID1) %>% summarise(father = ifelse(any(InfType == "PO" & sex == 1), ID2[InfType == "PO" & sex == 1], NA),
            mother = ifelse(any(InfType == "PO" & sex == 2), ID2[InfType == "PO" & sex == 2], NA)) %>%
  ungroup() %>%
  replace_na(list(father = 0, mother = 0)) %>% mutate(FID = ID1)
  
fwrite(kin3[,c(4,1,2,3)], "update_parents.txt", col.names=F, row.names=F,quote=F, sep=" ")

plink_cmd12 = "plink19 --bfile ./merged/parents_kids_combined_qc --update-parents update_parents.txt --make-bed --out ./merged/parents_kids_combined_qc_2"
system(plink_cmd12)

# Update plink files
plink_cmd12.1 = "plink19 --bfile ./merged/parents_kids_combined_qc_2 --update-ids kingupdateids.txt --make-bed --out ./merged/parents_kids_combined_qc_3"
system(plink_cmd12.1)

# Check mendel errors
plink_cmd13 = "plink19 --bfile ./merged/parents_kids_combined_qc_3 --me 0.05 0.05 --me-exclude-one --set-me-missing --mendel-duos --keep-allele-order --out trios_duos_me_qc --make-bed"
system(plink_cmd13)




