library(data.table)
library(readxl)
library(haven)
library(tidyverse)

# Before this script is run:
# VCF files are filtered and formatted in bcftools using vcf_filter script
# Next, is ran the vcf files are converted to plink an combined using the convert_to_plink files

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
flip =  over %>% filter(V5.x == "T" & V5.y == "A" | V5.x == "A" & V5.y == "T" | V5.x == "C" & V5.y == "G" | V5.x == "G" & V5.y == "C")

fwrite(over[,9], "./filter_files/g3_overlaping_snps.txt", row.names = F, quote = F, col.names = F, sep = " ")
fwrite(flip[,c(9,12,13,6,7)], "./filter_files/g3_flip_snps.txt", row.names = F, quote = F, col.names = F, sep = " ")

### GenR3 and GenR4 fam files need to be combined
# Filter overlaping snps, flip snps to align strand, Generate new DISTINCT IDS
plink_cmd2 = "plink19 --bfile ./kids/GenR3_kids --extract ./filter_files/g3_overlaping_snps.txt --flip ./filter_files/g3_flip_snps.txt --alleleACGT --make-bed --keep-allele-order --out ./kids/GenR3_tmp"
system(plink_cmd2)

# Same for GenR4
plink_cmd4 = "plink19 --bfile ./kids/GenR4_kids --extract ./filter_files/g3_overlaping_snps.txt --make-bed --keep-allele-order --out ./kids/GenR4_tmp"
system(plink_cmd4)

# remove kids without parents
fam_map = fread("/home/r055442/Nuture/merge_phase/plink_merge_files/GenR_kids_w_par_newID.fam")
fam_g3 = fread("kids/GenR3_kids.fam") %>% filter(V2 %in% fam_map$V2)
fam_g4 = fread("kids/GenR4_kids.fam") %>% filter(V2 %in% fam_map$V2)

fwrite(rbind(fam_g3[,c(1,2)], fam_g4[,c(1,2)]), "kids_w_parents.txt", row.names=F,quote=F, col.names=F, sep = " " )

# Merge files in plink and remove snps with excessive missing genotypes 1%
plink_cmd6 = "plink --bfile ./kids/GenR3_kids --bmerge ./kids/GenR4_kids.bed ./kids/GenR4_kids.bim ./kids/GenR4_kids.fam --geno 0.01 --keep kids_w_parents.txt --keep-allele-order --make-bed --out ./kids/GenR3_4_combined"
system(plink_cmd6)

# Add new non-overlapping parent IDs
id_map = fread("old_to_new_parent_ids.txt") %>% distinct(Parent_ID, .keep_all=T) %>% select(V2 = Parent_ID, new_parent_ID)
fam_p = fread("./parents/GenRp_tmp.fam")[,1:2] %>% left_join(id_map, "V2")
# update parent plink fam files
fam_pmap = fread("../merge_phase/plink_merge_files/GENR_p_w_off_newID.fam") %>% rename(new_parent_ID = V2)
fam_p = fam_p %>% left_join(fam_pmap[,2:6], "new_parent_ID") %>% select(-V2)
# Write updated fam file
fwrite(fam_p, "./parents/GENR_p_w_off_newID.fam", row.names=F, quote=F, sep = " ", col.names=F)

# Rename bim and bed files accordingly
from_files = c("./parents/GenRp_tmp.bim", "./parents/GenRp_tmp.bed")
to_files = c("./parents/GENR_p_w_off_newID.bim", "./parents/GENR_p_w_off_newID.bed")
file.rename(from_files, to_files)

# Update kid plink fam files
fam = fread("./kids/GenR3_4_combined.fam")[,1:2] %>% left_join(fam_map[!duplicated(V2),2:6], "V2")
fwrite(fam, "kids/GenR_kids_w_par_newID.fam", sep = " ", row.names = F, quote=F, col.names = F)

# Rename bim and bed files accordingly
from_files = c("./kids/GenR3_4_combined.bim", "./kids/GenR3_4_combined.bed")
to_files = c("./kids/GenR_kids_w_par_newID.bim", "./kids/GenR_kids_w_par_newID.bed")
file.rename(from_files, to_files)

# Get overlapping variants between parents and offspring and check for flips
parents = fread("parents/GENR_p_w_off_newID.bim")
kids = fread("kids/GenR_kids_w_par_newID.bim")

parents$SNP = paste(parents$V1,parents$V4,sep=":")
kids$SNP = paste(kids$V1,kids$V4,sep=":")
overlap = merge(parents[parents$SNP %in% kids$SNP,], kids, "SNP")
fwrite(overlap[,3], "parents_overlaping_snps.txt", row.names = F, quote = F, col.names = F, sep = " ")

flip =  overlap %>% filter(V5.x == "T" & V5.y == "A" | V5.x == "A" & V5.y == "T" | V5.x == "C" & V5.y == "G" | V5.x == "G" & V5.y == "C") %>%
  distinct(V2.y, .keep_all = T)
fwrite(flip[,3], "parents_flip_snps.txt", row.names=F, col.names=F, quote=F, sep=" ")

# Filter to only variants only overlapping between genotype files
plink_cmd7 = "plink --bfile ./parents/GENR_p_w_off_newID --extract parents_overlaping_snps.txt --alleleACGT --keep-allele-order --make-bed --out ./parents/GENR_p_w_off_newID2"
system(plink_cmd7)

# Then merge child and parent plink files
plink_cmd9 = "plink --bfile ./parents/GENR_p_w_off_newID2 --exclude ./merged/parents_kids_combined-merge.missnp --bmerge ./kids/GenR_kids_w_par_newID.bed ./kids/GenR_kids_w_par_newID.bim ./kids/GenR_kids_w_par_newID.fam --geno 0.01 --keep-allele-order --make-bed --out ./merged/parents_kids_combined"
system(plink_cmd9)

# Further QC
plink_cmd10 = "plink --bfile ./merged/parents_kids_combined --mind 0.01 --make-bed --maf 0.01 --nonfounders --keep-allele-order --out ./merged/parents_kids_combined_qc"
system(plink_cmd10)

# Now lets check after merging and QC if any individuals don't have relations, if so we need to remove
fam_qc = fread("./merged/parents_kids_combined_qc.fam")
# Load newID map
id_map = fread("old_to_new_parent_ids.txt")
# first check if any kids IDs don't have parent IDs in the file
k_id = fam_qc[V2 %in% id_map$Child_ID & !V2 %in% no_real2$V2,]
m_id = fam_qc[V2 %in% id_map$new_parent_ID[id_map$Category == "Mother"] & !V2 %in% no_real2$V2,]
f_id = fam_qc[V2 %in% id_map$new_parent_ID[id_map$Category == "Partner"] & !V2 %in% no_real2$V2,]

# Remove individuals I identifed as wrong
no_real2 = fam_qc[V2 %in% c(3875, 20106, 11156)]

k_real = k_id[V3 %in% f_id$V2 | V4 %in% m_id$V2 ,]
m_real = m_id[V2 %in% k_real$V4,]
f_real = f_id[V2 %in% k_real$V3,]

no_real = fam_qc[!V2 %in% k_real$V2 & !V2 %in% m_real$V2 & !V2 %in% f_real$V2,]

cat("Fathers with multiple children", sum(duplicated(k_real$V3[k_real$V3 != 0])))
cat("Mothers with multiple children", sum(duplicated(k_real$V4[k_real$V4 != 0])))

cat("Number of trios ",nrow(k_real[V3 %in% f_id$V2 & V4 %in% m_id$V2,]), "\n")
cat("Number of duo fathers",nrow(k_real[V3 %in% f_id$V2 & !V4 %in% m_id$V2,]), "\n")
cat("Number of duo mothers",nrow(k_real[V4 %in% m_id$V2 & !V3 %in% f_id$V2,]), "\n")

# Write no relation IDs to txt file
fwrite(rbind(no_real[,c(1,2)], no_real2[,c(1,2)]), "no_relations_after_qc.txt", sep = " ", row.names = F, quote = F, col.names = F)

# Remove individuals who no longer have relations
plink_cmd11 = "/opt/tools/plink2/plink2 --bfile ./merged/parents_kids_combined_qc --remove no_relations_after_qc.txt --make-bed --out ./merged/trios_duos_qc"
system(plink_cmd11)

# Check mendel errors
plink_cmd12 = "plink --bfile ./merged/trios_duos_qc --me 0.05 0.05 --me-exclude-one --set-me-missing --mendel-duos --keep-allele-order --out trios_duos_me_qc --make-bed"
system(plink_cmd12)




