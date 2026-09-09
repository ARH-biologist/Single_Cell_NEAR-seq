#Written and updated by Alyssa R. Hamm, September 2026

#Now you can do some manual trimming of the data to prepare for Seurat
#Here you change some formatting and remove rRNA/tRNA counts if wanted


#set your working diectory
wd <- "Insert/Working/Directory/Here"
setwd(wd)
getwd()

#import libraries
library(dplyr)
library(tidyr)
library(stringr)
library(tools)
library(tibble)
library(naniar)
library(janitor)

sessionInfo()

#import and name operon matrix
M1 <-read.csv2("M1_Gene_Matrix_Alloperons.csv", sep ="," , header=TRUE)
M1checksum <- md5sum("M1_Gene_Matrix_Alloperons.csv")
    print(M1checksum)


#format the table
M1 <- M1 %>% 
  as_tibble()

M1 <- M1 %>%
  select(-"X")

#remove rRNA and tRNA operon counts (based on the naming of the operons)
M1 <- M1 %>%
  mutate(across(contains("RNA"), ~NA))



#remove barcodes with over 5000 reads
columns_to_select <- c("A", "S")
M1 <- M1 %>%
  mutate(across(starts_with(columns_to_select), as.numeric))

# Function to check the sum condition and replace the column with NAs
NA_IfOver5000 <- function(col) {
  if (sum(col, na.rm = TRUE) > 5000) {
    return(rep(NA, length(col)))
  } else {
    return(col)
  }
}

# Apply the function to specific columns using mutate(across(...))
M1 <- M1 %>%
  mutate(across(starts_with(columns_to_select), NA_IfOver5000))

M1 <- M1 %>% replace(is.na(.), 0)

#get barcodes on top, operons on side
M1 <- M1 %>% relocate(Cell.Barcode)

M1 <- t(M1)

M1 <- M1 %>% row_to_names(row_number = 1)

#save the gene matrix
write.csv(M1, "M1_gene_matrix.csv")

#repeat for all datasets

#Move on to 3_Analysis_and_NEARseq scripts
