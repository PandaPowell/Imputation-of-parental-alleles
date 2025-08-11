library(data.table)
library(rhdf5)
library(dplyr)
library(bigsnpr)
options(bigstatsr.check.parallel.blas = FALSE)
options(default.nproc.blas = NULL)

# Compare the genome-wide PGS scores of imputed parents and ground truth parents

imp = fread("/home/r055442/GenR_trio_duos/European/QC/impute_trios/PGS/combined.pgs.txt") %>% filter(is.na(FATHER_ID) == T | is.na(MOTHER_ID) == T)

ground_truth  = fread("/home/r055442/GenR_trio_duos/European/PGS/combined.pgs.txt") %>% filter(IID %in% imp$IID,is.na(FATHER_ID) == F & is.na(MOTHER_ID) == F )

imp2 = imp %>% filter(IID %in% ground_truth$IID)

cor(imp2$proband,ground_truth$proband)

cor(imp2$paternal,ground_truth$paternal)

cor(imp2$maternal,ground_truth$maternal)