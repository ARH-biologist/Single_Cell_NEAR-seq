#Written and updated by Alyssa R. Hamm, June 2025

#Run data analysis and NEAR-seq

#open your libraries
library(SeuratObject)
library(Seurat)
library(dplyr)
library(Matrix)
library(ggthemes)
library(RColorBrewer)
library(EnhancedVolcano)

#set your working diectory
wd <- "Insert/Working/Directory/Here"
setwd(wd)
getwd()


#input Seurat object
Aa_Raw <-readRDS(file = "AaSgIntegrated.rds")

#Add all metadata
#Need to have a document with barcode names in the first column and your data in another column.

metasheet <- read.csv("MetaData.csv", header=TRUE, sep= " ")

metasheet <- metasheet %>%
  tibble::column_to_rownames(var = "X")

Aa_Raw <- AddMetaData(Aa_Raw, metasheet, row.names("X"))
head(Aa_Raw)


###Object fot the single-cell analysis

Aa <- subset(Aa_Raw, subset = nCount_RNA > 10 & nCount_RNA < 100)

Aa <- ScaleData(Aa)
Aa <- RunPCA(Aa, npcs = 10)
Aa <- RunUMAP(Aa, reduction = "pca", dims = 1:10)
Aa <- FindNeighbors(Aa, reduction = "pca", dims = 1:10, k.param = 41, prune.SNN = 1/20)
Aa <- FindClusters(Aa, resolution = 0.75)


AllMarkers <-FindAllMarkers(Aa, assay="integrated", min.pct=0, logfc.threshold=0.000000001)
write.table(AllMarkers, "AaSgIntegrated_AllMarkers.txt")

###Object for the NEAR-seq analysis

NEAR <- subset(Aa_Raw, subset = nCount_RNA > 10 & nCount_RNA < 5000)

NEAR <- SetIdent(NEAR, value = "Agg")

AaSgVsAaOnly <- FindMarkers(NEAR, assay= "integrated", ident.1= "AaSg", ident.2= "AaOnly", min.pct=-Inf, logfc.threshold=-Inf, min.cells.feature = -Inf,
                      min.cells.group = -Inf,
                      test.use = "wilcox")
write.table(AaSgVsAaOnly, "AaSgVsAaOnly_NEARseq_AllMarkers.txt")

saveRDS(NEAR, file = "NEAR.rds")
