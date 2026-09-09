#Written and updated by Alyssa R. Hamm, May 2025

#Making the AaSg Integrated Dataset in Seurat

#open your libraries
library(SeuratObject)
library(Seurat)
library(tidyverse)


#set your working diectory
wd <- "Insert/Working/Directory/Here"
setwd(wd)
getwd()

#input the data
M1 <-read.csv2("M1_gene_matrix.csv", sep ="," , header=TRUE)
M1checksum <- tools::md5sum("M1_gene_matrix.csv")
    print(M1checksum)
M1 <- M1 %>%
  column_to_rownames(var = "X")

#Make the Seurat Object
M1 <- CreateSeuratObject(counts = M1, assay="RNA", min.cells = 15, min.features = 5)
M1

M1 <- NormalizeData(M1, normalization.method = "LogNormalize", scale.factor = 10000)
M1 <- FindVariableFeatures(M1, selection.method = "vst", nfeatures = 200)
M1$stim <- "ctrl"

saveRDS(M1, file = "M1_Raw.rds")

#Repeat to get Seurat objects for each dataset






############################Run the integration############################
#Create a list of Seurat objects and select features for integration
AaSg_datasets <- list(M1, M2, M3, C1, C2, C3)
AaSg_features <- SelectIntegrationFeatures(object.list = AaSg_datasets, nfeatures = 2000)


#Perform anchor-based integration
AaSg.anchors <- FindIntegrationAnchors(object.list = AaSg_datasets, anchor.features = AaSg_features, scale = TRUE, 
                                       normalization.method = "LogNormalize", reduction = "cca",dims = 1:10,)

###
all_genes <- lapply(AaSg_datasets, row.names) %>% Reduce(intersect, .) # get gene names present in ALL SCTransform'd datasets

AaSgIntegrated <- IntegrateData(anchorset = AaSg.anchors, dims = 1:10, normalization.method = "LogNormalize",
                              features.to.integrate= all_genes)


#Specify the "integrated" assay as default for further analysis
DefaultAssay(AaSgIntegrated) <- "integrated"

Aa <- AaSgIntegrated

##Save the Object
saveRDS(Aa, file = "AaSgIntegrated.rds")
