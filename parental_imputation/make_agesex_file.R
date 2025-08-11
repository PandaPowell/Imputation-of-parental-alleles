library(data.table)
library(tidyverse)
library(haven)

# Read your data from the text file (assuming it's named 'your_data.txt')
fam <- read.table("/home/r055442/GenR_trio_duos/European/Unphased_plink/EU_trio_duos_qc.fam", header = F)

# Split into parents and kids

kids = fam %>% filter(V2 < 19999)
par = fam %>% filter(V2 > 19999) %>% mutate(sex = ifelse(V5 == 2, "F",ifelse(V5 == 1,"M",0))) %>% mutate(age = 60)

all = read_sav("/home/r055442/Nuture/CHILD-ALLGENERALDATA_25052022.sav")
all2 = all[,c(1,3,4,118)]
colnames(all2)[1] = "V2"

kids2 = kids %>% left_join(all2,"V2")
kids2[is.na(kids2$GENDER) == T, 'GENDER'] = c(1,2)
kids2$sex = ifelse(kids2$GENDER == 1, "M", "F")
kids2$age = 5

comb = bind_rows(kids2[,c(2,10,11)],par[,c(2,7,8)])
comb$FID = comb$V2
colnames(comb)[1] = "IID"
fwrite(comb[,c(4,1,2,3)], "agesex.txt", sep=" ", row.names=F, quote=F)


ped = fread("pedigree.fam")

comb2 = comb %>% left_join(ped[,c(1:2)],"V2")

colnames(comb2) = c("IID","sex","age","FID")

fwrite(comb2[,c(4,1,2,3)], "agesex_eu.txt", quote=F, row.names=F, sep=" ")

# Make pedigree file

fam2 = fam %>% left_join(ped,"V2")
fam3 = fam2[,c(7,2,3,4)]
colnames(fam3) = c("FID","IID", "FATHER_ID", "MOTHER_ID")

# Make pedigree file without siblings

