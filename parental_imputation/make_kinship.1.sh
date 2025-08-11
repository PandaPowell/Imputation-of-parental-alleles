#!/bin/bash
#SBATCH --mem=50G
#SBATCH -c20
#SBATCH -n1

# Kinship file needs to be generated without pedigree information in fam file

# FID should be IID and mother and father IDS should be 0

awk '{print$1" "$2" "0" "0" "$5" "$6}' "/home/r055442/GenR_trio_duos/Unphased_Plink/trios_duos_me_qc.fam" > /home/r055442/GenR_trio_duos/Unphased_Plink/tmp.fam

rm "/home/r055442/GenR_trio_duos/Unphased_Plink/trios_duos_me_qc.fam"

mv /home/r055442/GenR_trio_duos/Unphased_Plink/tmp.fam "/home/r055442/GenR_trio_duos/Unphased_Plink/trios_duos_me_qc.fam"

# Use king cluster to create family IDs

king -b /home/r055442/GenR_trio_duos/Unphased_Plink/trios_duos_me_qc.bed --cluster --degree 1

king -b /home/r055442/GenR_trio_duos/Unphased_Plink/trios_duos_me_qc.bed --related --degree 1

# Filter to EU only

plink19 --bfile /home/r055442/GenR_trio_duos/Unphased_Plink/trios_duos_me_qc --keep ../EU_kids_parents_master.txt --make-bed --out Unphased_plink/EU_trio_duos_qc

# Create kinship file
king -b ./Unphased_plink/EU_trio_duos_qc.bed --related --degree 1

# Remove individuals without any 1st degree kinship
awk '{print$1,$2}' king.kin0 > tmp1.txt
awk '{print$3,$4}' king.kin0 | tail -n +2 > tmp2.txt
paste -d'\n' tmp1.txt tmp2.txt > first_relatives.txt
rm tmp1.txt
rm tmp2.txt
plink19 --bfile Unphased_plink/EU_trio_duos_qc --keep first_relatives.txt --make-bed --out Unphased_plink/EU_trio_duos_related


# Obtain list of independent parents
mkdir ./indep_families
# Filter plink files to just parents
awk '{ if ($2 > 19999) {print$1,$2} }' Unphased_plink/EU_trio_duos_related.fam > ./indep_families/parents.txt
plink19 --bfile Unphased_plink/EU_trio_duos_related --keep ./indep_families/parents.txt --make-bed --out ./indep_families/parents
king -b ./indep_families/parents.bed --unrelated --degree 3
mv kingunrelated_toberemoved.txt kingparents_toberemoved.txt

# Obtain list of independent kids
# Filter plink files to just kids
awk '{ if ($2 < 19999) {print$1,$2} }' Unphased_plink/EU_trio_duos_related.fam > ./indep_families/kids.txt
plink19 --bfile Unphased_plink/EU_trio_duos_related --keep ./indep_families/kids.txt --make-bed --out ./indep_families/kids
king -b ./indep_families/kids.bed --unrelated --degree 3
mv kingunrelated_toberemoved.txt kingkids_toberemoved.txt

# Remove kids with relations
plink19 --bfile ./Unphased_plink/EU_trio_duos_related --remove kingkids_toberemoved.txt --make-bed --out ./indep_families/unrelated_removed
# Remove parents with relations
plink19 --bfile ./indep_families/unrelated_removed --remove kingparents_toberemoved.txt --make-bed --out ./indep_families/unrelated_removed2

# Remove kids without any 1st degree kinship
king -b ./indep_families/unrelated_removed.bed --related --degree 1
awk '{print$1,$2}' king.kin0 > tmp1.txt
awk '{print$3,$4}' king.kin0 | tail -n +2 > tmp2.txt
paste -d'\n' tmp1.txt tmp2.txt > ./indep_families/first_relatives.txt
rm tmp1.txt
rm tmp2.txt
plink19 --bfile ./indep_families/unrelated_removed2 --keep ./indep_families/first_relatives.txt --make-bed --out ./indep_families/EU_indpendent_fams

# Test to check if there is anymore relatedness missed
king -b ./indep_families/EU_indpendent_fams.bed --related --degree 3

# Make ids
awk '{print$1,$2}' ./indep_families/EU_indpendent_fams.fam > ./indep_families/EU_indpendent_fams.ids.txt

# Make kinship for snipar
king -b ./indep_families/EU_indpendent_fams.bed --related --degree 1

# Create pedigree file
mkdir pedigree

king -b ./indep_families/EU_indpendent_fams.bed --cluster --degree 1

plink19 --bfile ./indep_families/EU_indpendent_fams --update-ids kingupdateids.txt --make-bed --out ./pedigree/pedigree

# Create pedigree file for just EU complete trios

king -b ./Unphased_plink/EU_trio_duos_qc.bed --build --degree 1 --prefix compl_trios

plink19 --bfile ./Unphased_plink/EU_trio_duos_qc --update-ids compl_triosupdateids.txt --make-bed --out pedigree_eu

plink19 --bfile pedigree_eu --update-parents compl_triosupdateparents.txt --make-bed --out pedigree_eu2
