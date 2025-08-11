library(data.table)
library(readxl)
library(haven)
library(tidyverse)

### In order to combine the mother/father child plink files we need to generate unique non-overlapping IDs in the fam files
# Additionally we need specify in the fam files the family relationships between siblings

# Remove all multi-alleleic snps plink can't handle these

# Remove snps with a significant batch effect

# Generate new SNP IDs

setwd("~/Nuture/merge_phase/")

# Identify overlapping snps and those that need to be flipped
g3 = fread("~/GENR3/Genotyped/build37hwe/GENRbuild37hwe.bim")
g3$SNP = paste(g3$V1, g3$V4, sep=":")
g4 = fread("~/GENR4/Genotyped/GenR.Kids.bim")
g4$SNP = paste(g4$V1, g4$V4, sep=":")

over = merge(g4[g4$SNP %in% g3$SNP,], g3,"SNP") 
flip =  over %>% filter(V5.x == "T" & V5.y == "A" | V5.x == "A" & V5.y == "T" | V5.x == "C" & V5.y == "G" | V5.x == "G" & V5.y == "C")

fwrite(over[,9], "~/Nuture/g3_overlaping_snps.txt", row.names = F, quote = F, col.names = F, sep = " ")
fwrite(flip[,c(9,12,13,6,7)], "~/Nuture/g3_flip_snps.txt", row.names = F, quote = F, col.names = F, sep = " ")

# Load family data from Jard
jard_ids = fread("All_ParentOffspring_relations_GenR.txt")
colnames(jard_ids) = c("Child_group","Child_ID","Category","Parent_ID","Relation")

# Children need to be removed after qc (from Claudia)
ex_kids = fread("ExcludedChildren_October2022.csv")
jard_ids_base = jard_ids[!Child_ID %in% ex_kids$IDC,]

# translate incorrect IDs (from Jard)
trans_ids = fread("translated_GENR_IDs.csv") %>% rename(Parent_ID = old_IID)
jard_ids = jard_ids_base %>% left_join(trans_ids[,c(2,4)], "Parent_ID") %>% mutate(new_IID = if_else(is.na(new_IID) == T, Parent_ID, new_IID)) %>% select(-Parent_ID) %>% rename(Parent_ID = new_IID) %>% select(1,2,3,5,4)

# First lets create new parent IDs that don't overlap with the childs
no_id = length(unique(jard_ids$Parent_ID))
uniq_parents = jard_ids %>% distinct(Parent_ID, .keep_all=T) %>%
  mutate(new_parent_ID = seq(max(jard_ids$Child_ID)+1,max(jard_ids$Child_ID)+no_id,1))
  
# Rejoin new IDs to original dataframe
jard_ids = jard_ids %>% left_join(uniq_parents[,c("Parent_ID", "new_parent_ID")], "Parent_ID")

sum(jard_ids_base$Parent_ID != jard_ids$Parent_ID)

# double check for no overlap
sum(jard_ids$Child_ID %in% jard_ids$new_parent_ID)

# Correct MOTHER to mother
jard_ids$Category[jard_ids$Category == "MOTHER"] = "Mother"

# two children with two mothers mixed up, remove them
jard_ids = jard_ids[!Parent_ID %in% c(8428,4351)]

# Create file of old to new ids
fwrite(jard_ids, "old_to_new_parent_ids.txt", row.names=F, quote=F, sep = " ")

# load full fam file and filter out parents without offspring genotpye data
fam = fread("/home/r055442/GENR-Parents/Genotyped/GENR_parents.fam")
colnames(fam)[2] = "Parent_ID"

# filter to those in the jards relation file
fam_filtered = fam %>% filter(Parent_ID %in% jard_ids$Parent_ID)

# Write filtered parents IDs to file
fwrite(fam_filtered[,1:2], "parents_w_offspring_ids.txt", col.names = F, row.names = F, quote=F, sep = " ")

# Create fam IDs and add new fam IDs and IIDs to fam file
# Create seperate columns for mom/dad
sams_ids = reshape(jard_ids, idvar = "Child_ID", timevar="Category",direction="wide", drop = c("Child_group", "Parent_ID","Relation"))
# Only 6558 children in dataset?

# Create family IDs
sams_ids2 = sams_ids %>% mutate(fam = if_else(is.na(new_parent_ID.Mother) == F, new_parent_ID.Mother-max(jard_ids$Child_ID), new_parent_ID.Partner-max(jard_ids$Child_ID)))

# reformat to long
tmp = reshape(sams_ids2, varying=c("new_parent_ID.Mother", "new_parent_ID.Partner"), idvar="Child_ID", direction="long") %>% filter(is.na(new_parent_ID)==F)
# create unique ids to merge
jard_ids$uniq_id = paste(jard_ids$Category, jard_ids$new_parent_ID, sep="_")
tmp$uniq_id = paste(tmp$time, tmp$new_parent_ID, sep="_")
jard_ids2 = merge(jard_ids,tmp[,c(2,4,5)], "uniq_id")
jard_ids3 = jard_ids2[!duplicated(jard_ids2),]

# First new plink binary files are generated containing only those parents with PO realtions (see jards file) and with snps with significant batch effects removed
plink_cmd1 = "/opt/tools/plink2/plink2 --bfile /home/r055442/GENR-Parents/Genotyped/GENR_parents --keep parents_w_offspring_ids.txt --exclude case_control_sig_snps.txt --make-bed --out ./plink_merge_files/GENR_parents_w_offspring"
system(plink_cmd1)

# load fam file with old ids
fam = fread("./plink_merge_files/GENR_parents_w_offspring.fam")
colnames(fam)[2] = "Parent_ID"

# Fix ambiguous sex IDs
fam$V5[fam$V5 == 0 & fam$V1 == "Mother"] = 2
fam$V5[fam$V5 == 0 & fam$V1 == "Partner"] = 1

# Remove duplicate parent ids
uniq_parents = jard_ids3 %>% distinct(new_parent_ID.x, .keep_all=T) %>% select(Parent_ID, fam, new_parent_ID.x)

# merge fam file with new ids and fam ids
new_fam = fam[,c(2:6)] %>% left_join(uniq_parents, "Parent_ID") %>% select(fam,new_parent_ID.x,V3,V4,V5,V6)
# New fam only contains those indiviudals with parent off-spring info from Jards file, write fam file
fwrite(new_fam, "./plink_merge_files/GENR_p_w_off_newID.fam", row.names=F, quote=F, sep = " ", col.names=F)

# Rename bim and bed files accordingly
from_files = c("./plink_merge_files/GENR_parents_w_offspring.bim", "./plink_merge_files/GENR_parents_w_offspring.bed")
to_files = c("./plink_merge_files/GENR_p_w_off_newID.bim", "./plink_merge_files/GENR_p_w_off_newID.bed")
file.rename(from_files, to_files)

### GenR3 and GenR4 fam files need to be combined
# Filter overlaping snps, flip snps to align strand, Generate new DISTINCT IDS
plink_cmd2 = "plink --bfile /home/r055442/GENR3/Genotyped/build37hwe/GENRbuild37hwe --extract g3_overlaping_snps.txt --flip g3_flip_snps.txt --alleleACGT --make-bed --keep-allele-order --out ./plink_merge_files/GenR3_tmp"
system(plink_cmd2)
# Generate new DISTINCT IDS
plink_cmd3 = "/opt/tools/plink2/plink2 --bfile ./plink_merge_files/GenR3_tmp --set-all-var-ids @:#\\$1:\\$2 --make-bed --out ./plink_merge_files/GenR3_newID"
system(plink_cmd3)
# Same for GenR4
plink_cmd4 = "plink --bfile /home/r055442/GENR4/Genotyped/GenR.Kids --extract g4_overlaping_snps.txt --make-bed --keep-allele-order --out ./plink_merge_files/GenR4_tmp"
system(plink_cmd4)
plink_cmd5 = "/opt/tools/plink2/plink2 --bfile ./plink_merge_files/GenR4_tmp --set-all-var-ids @:#\\$1:\\$2 --make-bed --out ./plink_merge_files/GenR4_newID"
system(plink_cmd5)

# Identify kids without parental relations in fam file
fam_g3 = fread("./plink_merge_files/GenR3_newID.fam") %>% filter(V2 %in% jard_ids$Child_ID)
fam_g4 = fread("./plink_merge_files/GenR4_newID.fam") %>% filter(V2 %in% jard_ids$Child_ID)

fwrite(rbind(fam_g3[,c(1,2)], fam_g4[,c(1,2)]), "kids_w_parents.txt", row.names=F,quote=F, col.names=F, sep = " " )

# Merge files in plink and remove snps with excessive missing genotypes 1%
plink_cmd6 = "plink --bfile ./plink_merge_files/GenR3_newID --merge-list allfiles.txt --geno 0.01 --keep kids_w_parents.txt --keep-allele-order --make-bed --out ./plink_merge_files/GenR3_4_combined"
system(plink_cmd6)

# Now map the new family IDs (FID) to the kids fam files and mother/partner IDs to the fam files
kids = fread("./plink_merge_files/GenR3_4_combined.fam")
colnames(kids) = c("FID","IDC","FATHER_ID","MOTHER_ID","SEX","PHENO")
colnames(sams_ids2)[1] = "IDC"
kids2 = kids %>% left_join(sams_ids2[,c("IDC","fam", "new_parent_ID.Mother","new_parent_ID.Partner")], "IDC") %>% select(fam, IDC, new_parent_ID.Partner, new_parent_ID.Mother, SEX, PHENO)
kids2[is.na(kids2)] = 0

fwrite(kids2, "plink_merge_files/GenR_kids_w_par_newID.fam", sep = " ", row.names = F, quote=F, col.names = F)

# Rename bim and bed files accordingly
from_files = c("./plink_merge_files/GenR3_4_combined.bim", "./plink_merge_files/GenR3_4_combined.bed")
to_files = c("./plink_merge_files/GenR_kids_w_par_newID.bim", "./plink_merge_files/GenR_kids_w_par_newID.bed")
file.rename(from_files, to_files)

# Get overlapping variants between parents and offspring and check for flips
parents = fread("plink_merge_files/GENR_p_w_off_newID.bim")
kids = fread("plink_merge_files/GenR_kids_w_par_newID.bim")

parents$SNP = paste(parents$V1,parents$V4,sep=":")
kids$SNP = paste(kids$V1,kids$V4,sep=":")
overlap = merge(parents[parents$SNP %in% kids$SNP,], kids, "SNP")

fwrite(overlap[,3], "parents_overlaping_snps.txt", row.names = F, quote = F, col.names = F, sep = " ")

flip =  overlap %>% filter(V5.x == "T" & V5.y == "A" | V5.x == "A" & V5.y == "T" | V5.x == "C" & V5.y == "G" | V5.x == "G" & V5.y == "C") %>%
  distinct(V2.y, .keep_all = T)
  
fwrite(flip[,3], "parents_flip_snps.txt", row.names=F, col.names=F, quote=F, sep=" ")

# Filter to only variants only overlapping between genotype files
plink_cmd7 = "plink --bfile ./plink_merge_files/GENR_p_w_off_newID --extract parents_overlaping_snps.txt --flip parents_flip_snps.txt --alleleACGT --keep-allele-order --make-bed --out ./plink_merge_files/GENR_p_w_off_newID2"
system(plink_cmd7)
plink_cmd8 = "/opt/tools/plink2/plink2 --bfile ./plink_merge_files/GENR_p_w_off_newID2 --set-all-var-ids @:#\\$1:\\$2 --make-bed --out ./plink_merge_files/GENR_p_w_off_newID3"
system(plink_cmd8)

# Then merge child and parent plink files
plink_cmd9 = "plink --bfile ./plink_merge_files/GENR_p_w_off_newID3 --merge-list allfiles2.txt --geno 0.01 --keep-allele-order --make-bed --out ./plink_merge_files/parents_kids_combined"
system(plink_cmd9)

# Further QC
plink_cmd10 = "plink --bfile ./plink_merge_files/parents_kids_combined --mind 0.01 --make-bed --maf 0.025 --nonfounders --keep-allele-order --out ./plink_merge_files/parents_kids_combined_qc"
system(plink_cmd10)

# Set fam IDs to 0
cmd1 = "awk '{print \"0\", $2, $3, $4,$5, $6}' ./plink_merge_files/parents_kids_combined_qc.fam > tmp && mv tmp ./plink_merge_files/parents_kids_combined_qc.fam"
system(cmd1)

# Now lets check after merging and QC if any individuals don't have relations, if so we need to remove
fam_qc = fread("./plink_merge_files/parents_kids_combined_qc.fam")
# Load newID map
id_map = fread("old_to_new_parent_ids.txt")
# first check if any kids IDs don't have parent IDs in the file
k_id = fam_qc[V2 %in% id_map$Child_ID,]
m_id = fam_qc[V2 %in% id_map$new_parent_ID[id_map$Category == "Mother"],]
f_id = fam_qc[V2 %in% id_map$new_parent_ID[id_map$Category == "Partner"],]

k_real = k_id[V3 %in% f_id$V2 | V4 %in% m_id$V2,]
m_real = m_id[V2 %in% k_real$V4,]
f_real = f_id[V2 %in% k_real$V3,]

no_real = fam_qc[!V2 %in% k_real$V2 & !V2 %in% m_real$V2 & !V2 %in% f_real$V2,]

cat("Number of trios ",nrow(k_real[V3 %in% f_id$V2 & V4 %in% m_id$V2,]), "\n")
cat("Number of duos",nrow(k_real[V3 %in% f_id$V2 & !V4 %in% m_id$V2 | V4 %in% m_id$V2 & !V3 %in% f_id$V2]), "\n")

# Write no relation IDs to txt file
fwrite(no_real[,c(1,2)], "no_relations_after_qc.txt", sep = " ", row.names = F, quote = F, col.names = F)

# Remove individuals who no longer have relations
plink_cmd11 = "/opt/tools/plink2/plink2 --bfile ./plink_merge_files/parents_kids_combined_qc --remove no_relations_after_qc.txt --make-bed --out ./plink_merge_files/trios_duos_qc"
system(plink_cmd11)

# Check mendel errors
plink_cmd12 = "plink --bfile /home/r055442/Nuture/merge_phase/plink_merge_files/trios_duos_qc --me 0.05 0.05 --me-exclude-one --set-me-missing --mendel-duos --keep-allele-order --out trios_duos_me_qc --make-bed"
system(plink_cmd12)

# Remove individuals with more than 5% mendel errors
plink_cmd13 = "plink --bfile ./plink_merge_files/trios_duos_qc --mendel --mendel-duos --keep-allele-order --out me_report"
system(plink_cmd13)

# fam without mendel errors
old_fam = fread("./plink_merge_files/trios_duos_qc.fam")
fam_no_me = fread("trios_duos_me_qc.fam")

me = old_fam[!old_fam$V2 %in% fam_no_me$V2 & V5 != 0,]
me_ex = old_fam[V2 %in% me$V2 | V2 %in% me$V3 | V2 %in% me$V4]

fwrite(me_ex[,c(1,2)], "me_exclude.txt", sep = " ", row.names=F, col.names=F,quote=F)

# Check IBD and quality metrics of these samples
plink_cmd14 = "plink --bfile ./plink_merge_files/trios_duos_qc --keep me_exclude.txt --indep-pairwise 50 5 2 --genome --out me_excluded"
