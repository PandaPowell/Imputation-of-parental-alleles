library(data.table)
library(rhdf5)
library(dplyr)
library(bigsnpr)
options(bigstatsr.check.parallel.blas = FALSE)
options(default.nproc.blas = NULL)

directory <- "/home/r055442/GenR_trio_duos/European/snipar/"  # Directory containing the text files
output_file <- "./Imputed_parents_mafs.txt"  # Path to the output combined file

file_list <- list.files(directory, pattern = "GENRchr_[1-9][0-9]?.hdf5", full.names = TRUE)

# Read chrm22 file to initialize the combined data
gts = h5read(file_list[1],"imputed_par_gts")

# Calculate MAF
# MAF = SUM of dosages/2*number of samples
maf = rowSums(gts, na.rm=T)/(2*ncol(gts))

bim_values = h5read(file_list[1],"bim_values")

snp_ids = t(bim_values)[,c(1,6)]

maf_df = data.frame(snp = snp_ids, eaf = maf)

split_cols = strsplit(maf_df$snp.2,",")

maf_df$EA = sapply(split_cols,function(x) x[1])
maf_df$NEA = sapply(split_cols,function(x) x[2])

# Rename the columns in the combined data
combined_data = maf_df[,c(1,4,5,3)]

# Iterate over the remaining files and perform a left join
for (i in 2:length(file_list)) {

  cat("Reading", file_list[i], "\n")

  gts = h5read(file_list[i],"imputed_par_gts")
  maf = rowSums(gts, na.rm=T)/(2*ncol(gts))
  bim_values = h5read(file_list[i],"bim_values")
  snp_ids = t(bim_values)[,c(1,6)]
  maf_df = data.frame(snp = snp_ids, eaf = maf)
  split_cols = strsplit(maf_df$snp.2,",")
  maf_df$EA = sapply(split_cols,function(x) x[1])
  maf_df$NEA = sapply(split_cols,function(x) x[2])

  # Rename the columns in the combined data
  file = maf_df[,c(1,4,5,3)]
  
  # Perform a left join based on the "IID" column
  combined_data = bind_rows(combined_data, file)
}

# Now load the genotype data of the non-imputed EU parents
#snp_readBed("/home/r055442/GenR_trio_duos/European/indep_families/parents.bed")
obj.bigSNP <- snp_attach("/home/r055442/GenR_trio_duos/European/QC/impute_trios/plink_files/complete_trios.rds")
map = obj.bigSNP$map
genos = snp_fastImputeSimple(obj.bigSNP$genotypes)
map$maf = snp_MAF(genos)
map2 = map[map$marker.ID %in% combined_data$snp.1,]

# Create a new data frame with the required columns
combined_data2 <- data.frame(
  snp = combined_data$snp,
  maf = ifelse(combined_data$eaf > 0.5, 1 - combined_data$eaf, combined_data$eaf),
  allele1 = ifelse(combined_data$eaf > 0.5, combined_data$NEA, combined_data$EA),
  allele2 = ifelse(combined_data$eaf > 0.5, combined_data$EA, combined_data$NEA)
)


tiff(file = "maf_correlations.tiff", width = 12, height = 10, units = "in", res = 300)

par(mfrow = c(4, 6))

for (i in 1:22){
  cat("chr",i,"\n")
  map_test = map2[map2$chromosome == i,]
  comb_test = combined_data2[combined_data2$snp %in% map_test$marker.ID,]
  plot(comb_test$maf, map_test$maf,cex=0.1, main = paste("Chr",i))
  # Calculate the correlation coefficient
  correlation_coeff <- cor(map_test$maf, comb_test$maf)
  # Add the correlation coefficient to the plot
  text( x = 0, y =0.5, labels = paste("Cor:", round(correlation_coeff, 3)), pos = 4)
}

dev.off()

# Open a TIFF graphics device
tiff(file = "imp_parent_maf_histogram.tiff", width = 8, height = 6, units = "in", res = 300)
hist(combined_data2$maf, main = "MAF of imputed parental alleles")
dev.off()

tiff(file = "nonimp_parent_maf_histogram.tiff", width = 8, height = 6, units = "in", res = 300)
hist(map2$maf, main = "MAF of non-imputed parental alleles")
dev.off()