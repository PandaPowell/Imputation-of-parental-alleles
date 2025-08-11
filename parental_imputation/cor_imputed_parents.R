library(data.table)
library(rhdf5)
library(dplyr)
library(bigsnpr)
options(bigstatsr.check.parallel.blas = FALSE)
options(default.nproc.blas = NULL)


directory <- "/home/r055442/GenR_trio_duos/European/QC/impute_trios/snipar/"  # Directory containing the text files
output_file <- "./Imputed_parents_mafs.txt"  # Path to the output combined file

file_list <- list.files(directory, pattern = "GENRchr_[1-9][0-9]?.hdf5", full.names = TRUE)

# Now load the genotype data of the non-imputed EU parents
#snp_readBed("/home/r055442/GenR_trio_duos/European/QC/impute_trios/plink_files/complete_trios.bed")
obj.bigSNP <- snp_attach("/home/r055442/GenR_trio_duos/European/QC/impute_trios/plink_files/complete_trios.rds")
trio_genos = obj.bigSNP$genotypes
map = obj.bigSNP$map
fam = obj.bigSNP$fam
colnames(fam)[2] = "IID"

for (i in 1:length(file_list)){

  cat("Reading", file_list[i], "\n")

  bim_values = h5read(file_list[i],"bim_values")
  snp_ids = data.frame(t(bim_values)[,c(1,4,6)])
  split_cols = strsplit(snp_ids$X3,",")
  snp_ids$X3 = sapply(split_cols,function(x) x[1])
  snp_ids$X4 = sapply(split_cols,function(x) x[2])
  colnames(snp_ids) = c("snp","pos","allele1","allele2")
  
  # Read in imputed parental genotypes
  genos = data.frame(h5read(file_list[i], "imputed_par_gts"))
  
  # Read in family IDs corresponding to imputed genotypes
  snipar_fam = h5read(file_list[i], "families")
  
  # Which parent from the family ID was imputed?
  ped = data.frame(t(h5read(file_list[i], "pedigree")))
  # Assign the first row as column names
  colnames(ped) <- ped[1, ]
  # Remove the first row (since it's now the column names)
  ped <- ped[-1, ]
  
  # Make genotype column names correspond to the family IDs from snipar
  colnames(genos) = snipar_fam
  # Combine snp ids and imputed genotypes
  imputed_genos = cbind(snp_ids, genos)
  
  # Merge family IDs from snipar and family IDs from plink fam file
  ped3 = ped %>% mutate(IID = as.integer(IID)) %>% left_join(fam, "IID") %>% mutate(imputed_parental_id = ifelse(has_father == "False" & has_mother == "False", IID, ifelse(has_father == "False" & has_mother == "True", paternal.ID, maternal.ID)))
  
  corr_genos = function(snipar_fid){
  
    # Convert snipar family ID into imputed parent ID
    imp_parent_id = unique(ped3$imputed_parental_id[ped3$FID == snipar_fid])
  
    # Filter measured genotypes to those that present in imputed
    tmp_snps = map[which(map$marker.ID %in% imputed_genos$snp),]
    tmp_genos = data.frame(trio_genos[which(fam$IID == imp_parent_id),which(map$marker.ID %in% imputed_genos$snp)])
    real_genos = cbind(tmp_snps, tmp_genos)
    colnames(real_genos)[7] = "gts"
    
    # Filter imputed genos to individuals
    imputed_genos_ind = imputed_genos[,c("snp","pos","allele1","allele2",snipar_fid)]
    
    # make sure that the alleles are alligned to the same strands
    real_genos$gts_aligned = ifelse(real_genos$allele1 == imputed_genos_ind$allele1 & real_genos$allele2 == imputed_genos_ind$allele2, real_genos$gts, -1*(real_genos$gts - 2))
    
    # Calculate correlation for dosages
    #cat("The correlation between measured genotypes and dosages for ", imp_parent_id, "is ", cor(real_genos$gts_aligned, imputed_genos_ind[,5], use="complete.obs"), "\n")
    
    # Calculate correlation for rounded dosages
    #cat("The correlation between measured genotypes and rounded dosages for ", imp_parent_id, "is ", cor(real_genos$gts_aligned, round(imputed_genos_ind[,5],0), use="complete.obs"),"\n")
    
    df = data.frame(id = imp_parent_id, cor = cor(real_genos$gts_aligned, imputed_genos_ind[,5], use="complete.obs"), cor2 = cor(real_genos$gts_aligned, round(imputed_genos_ind[,5],0), use="complete.obs"))
    
    return(df)
  }
  
  corr_genos = purrr::possibly(corr_genos, otherwise=NA)
  res = sapply(snipar_fam, corr_genos)
  res2 = do.call(rbind, res)
  # remove cases were both parents were imputed
  res3 = res2[res2$id > 20000,]
  print(nrow(res3))
  print(mean(res3$cor, na.rm=T))
  print(mean(res3$cor2, na.rm=T))

}




tiff(file = "genotype_correlations.tiff", width = 12, height = 10, units = "in", res = 300)

# Make plot
plot(comb_test$maf, map_test$maf,cex=0.1, main = paste("Chr",i))
  # Calculate the correlation coefficient
  correlation_coeff <- cor(map_test$maf, comb_test$maf)
  # Add the correlation coefficient to the plot
  text( x = 0, y =0.5, labels = paste("Cor:", round(correlation_coeff, 3)), pos = 4)




for (i in 2:length(file_list)) {

  cat("Reading", file_list[i], "\n")

  bim_values = h5read(file_list[i],"bim_values")

  file = data.frame(t(bim_values)[,c(1,6)])
  colnames(file) = c("snp","alleles")
  
  # Perform a left join based on the "IID" column
  snp_ids <- bind_rows(snp_ids, file)
}


# Iterate over the remaining files and perform a left join
for (i in 2:length(file_list)) {

  cat("Reading", file_list[i], "\n")

  gts = data.frame(h5read(file_list[i], "imputed_par_gts"))
  bim_values = h5read(file_list[i],"bim_values")
  snp_ids = data.frame(t(bim_values)[,c(1,4,6)])
  split_cols = strsplit(snp_ids$X3,",")
  snp_ids$X3 = sapply(split_cols,function(x) x[1])
  snp_ids$X4 = sapply(split_cols,function(x) x[2])
  colnames(snp_ids) = c("snp","pos","allele1","allele2")
  colnames(genos) = snipar_fam
  snipar_fam = h5read(file_list[i], "families")
  colnames(gts) = snipar_fam
  # Combine snp ids and imputed genotypes
  file = cbind(snp_ids, gts)
  
  # Perform a left join based on the "IID" column
  imputed_genos = bind_rows(imputed_genos, file)
}
