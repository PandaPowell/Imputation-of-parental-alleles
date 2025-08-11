library(data.table)
library(tidyverse)
library(foreign)

prsice = fread("/home/r055442/Nuture/GW_PRS/TB_PRS/stage2/tb_sk_thirteen_pheno.txt_score_transmitted.snp")

# Make sure snp is column one
sumstat = fread("/home/r055442/Nuture/GW_PRS/TB_PRS/TB_sumstats_formatted.txt") %>% filter(variant %in% prsice$SNP)

fwrite(sumstat, "TBsnps_GW_focus13.txt", quote=F, row.names=F, sep=" ")