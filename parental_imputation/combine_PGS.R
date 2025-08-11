library(dplyr)

#This R script reads a set of text files from a specified directory, combines them based on a common column, and calculates new summary columns for each row. Here's a step-by-step explanation of what the script does:

#directory: Specifies the directory containing the text files to be processed.
#output_file: Specifies the path to the output combined file where the processed data will be saved.
#The script uses the list.files function to retrieve a list of all text files in the specified directory that match the ".txt" pattern.
#The script reads the first file from the list (file_list[1]) using read.table and stores it as combined_data. This serves as the initial data to which other files will be joined.
#The column names of combined_data are renamed using colnames to more descriptive names: "FID", "IID", "FATHER_ID", "MOTHER_ID", "proband", "paternal", and "maternal".
#A loop iterates over the remaining files (starting from the second file) using for (i in 2:length(file_list)). For each file, the content is read into a data frame named file.
#A left join is performed between combined_data and file based on the common "IID" column using left_join from the dplyr package.
#The result of each iteration updates combined_data with additional columns from the current file.
#The script extracts specific columns from combined_data representing different types of information ("proband", "paternal", "maternal").
#Using apply with sum as the function, it calculates the sum of values for each row along these columns.
#These summary columns are stored in pro_sum, pat_sum, and mat_sum.
#The relevant columns from the original combined_data are extracted and stored in comb_sum.
#The calculated summary columns are added to comb_sum with appropriate names ("proband", "paternal", "maternal").

directory <- "./PGS/"  # Directory containing the text files
output_file <- "./PGS/combined.pgs.txt"  # Path to the output combined file

file_list <- list.files(directory, pattern = "direct.pgs.txt", full.names = TRUE)  # Get a list of all files in the directory

# Read the first file to initialize the combined data
combined_data <- read.table(file_list[1], header = T, stringsAsFactors = FALSE)

# Rename the columns in the combined data
colnames(combined_data) <- c("FID", "IID", "FATHER_ID", "MOTHER_ID", "proband", "paternal", "maternal")

# Iterate over the remaining files and perform a left join
for (i in 2:length(file_list)) {
  file <- read.table(file_list[i], header = T, stringsAsFactors = FALSE)
  
  # Perform a left join based on the "IID" column
  combined_data <- left_join(combined_data, file, by = "IID")
}

pro = combined_data[,seq(5,ncol(combined_data)-2,6)]
pro_sum = apply(pro, 1, sum)

pat = combined_data[,seq(6,ncol(combined_data)-1,6)]
pat_sum = apply(pat, 1, sum)

mat = combined_data[,seq(7,ncol(combined_data),6)]
mat_sum = apply(mat, 1, sum)

comb_sum = combined_data[,c(1:4)]
comb_sum$proband = pro_sum
comb_sum$paternal = pat_sum
comb_sum$maternal = mat_sum

colnames(comb_sum) <- c("FID", "IID", "FATHER_ID", "MOTHER_ID", "proband", "paternal", "maternal")

# Write the combined data to the output file
write.table(comb_sum, file = output_file, sep = " ", quote = FALSE, row.names = FALSE)

print(paste("Combination completed. The combined file is saved at:", output_file))

cat("Cleaning up files")

for (file_to_remove in file_list) {
  file.remove(file_to_remove)
  print(paste("Removed:", file_to_remove))
}