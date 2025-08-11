library(data.table)
library(rhdf5)
library(dplyr)
library(bigsnpr)
options(bigstatsr.check.parallel.blas = FALSE)
options(default.nproc.blas = NULL)


directory <- "/home/r055442/GenR_trio_duos/European/snipar/"  # Directory containing the text files
output_file <- "./Imputed_parents_mafs.txt"  # Path to the output combined file

file_list <- list.files(directory, pattern = "GENRchr_[1-9][0-9]?.hdf5", full.names = TRUE)

bim_values = h5read(file_list[1],"bim_values")
snp_ids = data.frame(t(bim_values)[,c(1,6)])
colnames(snp_ids) = c("snp","alleles")

# Read in imputed parental genotypes
genos = data.frame(h5read(file_list[1], "imputed_par_gts"))
genos_bg = round(genos,2)

# Read in family IDs corresponding to imputed genotypes
fam = h5read(file_list[1], "families")
# Change column names to fam ids
colnames(genos_bg) = fam

# Which parent from the family ID was imputed?
ped = data.frame(t(h5read(file_list[1], "pedigree")))

# Assign the first row as column names
colnames(ped) <- ped[1, ]

# Remove the first row (since it's now the column names)
ped <- ped[-1, ]

ped2 = ped %>% filter(FID %in% fam) %>% mutate(imputed_kid_id = ifelse(has_father == "False" & has_mother == "False", paste(IID,"PM",sep = "_"), ifelse(has_father == "False" & has_mother == "True", paste(IID,"P",sep = "_"), paste(IID,"M",sep = "_")))) %>% distinct(FATHER_ID,.keep_all=T)

# Check which twins IDs are missing from the pgs file
#twin_ids = c(405,1076,445,1233,1090,1195,1716,1717,2113,2114,2263,2264,2329,2330,2767,3082,3123,3124,4262,7642,4425,4426,4820,8852,7001,7002,7768,8035)
#pgs = fread("/home/r055442/GenR_trio_duos/European/PGS/combined.pgs.txt")

combined = cbind(snp_ids, genos_bg)

# Iterate over the remaining files and perform a left join
for (i in 2:length(file_list)) {

  cat("Reading", file_list[i], "\n")

  bim_values = h5read(file_list[i],"bim_values")

  file = data.frame(t(bim_values)[,c(1,6)])
  colnames(file) = c("snp","alleles")
  
  # Perform a left join based on the "IID" column
  snp_ids <- bind_rows(snp_ids, file)
}

# Now load the genotype data of the non-imputed parents
obj.bigSNP <- snp_attach("/home/r055442/GenR_trio_duos/European/Unphased_plink/EU_trio_duos_qc.rds")
genos = snp_fastImputeSimple(obj.bigSNP$genotypes)
maf_ni = snp_MAF(genos)

genos = h5read("/home/r055442/GenR_trio_duos/European/snipar/GENRchr_21_chunk4.hdf5","imputed_par_gts")