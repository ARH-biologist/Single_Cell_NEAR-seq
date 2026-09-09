#Written and updated by Alyssa R. Hamm, September 2026

#Add all operons to gene matrix
#Your dataset needs to include a column for every single operon possible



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


#We need a csv file that has all of the operons listed on the top row

operonchecksum <- md5sum("operonrow.csv")
    print(operonchecksum)

operonrow <- read.csv2("operonrow.csv", header=FALSE, sep=",")

operonrow <- operonrow %>% 
  as_tibble()


#Open your specific gene matrix 
matrixchecksum <- md5sum("M1_gene_matrix.txt")
    print(matrixchecksum)

M1 <- read.csv2("M1_gene_matrix.txt", sep ="\t" , header=FALSE)


#remove extra tags on the operon names

M1 <- mutate_if(M1, 
                is.character, 
                str_replace_all, 
                pattern = "NC_009785.1.", 
                replacement = "")

M1 <- mutate_if(M1, 
                is.character, 
                str_replace_all, 
                pattern = "NZ_CP012958.1.", 
                replacement = "")

#format the table
M1 <- M1 %>% 
  as_tibble()

M1 <- M1 %>% row_to_names(row_number = 1)


operonrow <- operonrow %>% 
  as_tibble()

operonrow <- operonrow %>% row_to_names(row_number = 1)


#combine the operon table with the barcode data
M1 <-full_join(operonrow,M1)

columns_to_select <- c("A", "S")
M1 <- M1 %>%
  mutate(across(starts_with(columns_to_select), as.numeric))

M1 <- M1 %>% replace(is.na(.), 0)


#Save the gene matrix
write.csv(GeneMatrix, "M1_Gene_Matrix_Alloperons.csv")

###Move on to the script 2b_Trimming.R

