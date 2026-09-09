#Written and updated by Alyssa R. Hamm, September 2026

#Make graphs to visualize data

#open your libraries
library(SeuratObject)
library(Seurat)
library(EnhancedVolcano)
library(RColorBrewer)
library(ggthemes)

#set your working diectory
wd <- "Insert/Working/Directory/Here"
setwd(wd)
getwd()


###Single cell analysis 


#Violin plots

VlnPlot(Aa, assay="RNA", features="nCount_RNA", pt.size=0, log=TRUE)

VlnPlot(Aa, assay="RNA", features="nFeature_RNA", pt.size=0, log=TRUE)


#UMAP of all barcodes
DimPlot(Aa, reduction = "umap")


#UMAP of all barcodes, split between monoculture and coculture
DimPlot(Aa, reduction = "umap", split.by = "stim")



#Cluster tree of subpopulations
Revised10min100max <- BuildClusterTree(Revised10min100max, slot = "data", reorder = T)


#Dotplot of significant operons

significant <- 
c("ACT74-operon1767",
"ACT74-operon1522",
"ACT74-operon1559",
"ACT74-operon1818",
"ACT74-operon1256",
"ACT74-operon1540",
"ACT74-operon1399",
"ACT74-operon1163",
"ACT74-operon1844",
"ACT74-operon1528",
"ACT74-operon1731",
"ACT74-operon1856",
"ACT74-operon1778",
"ACT74-operon1196")

DotPlot(object=Aa, assay= "integrated", features = significant) + scale_color_gradient2(low = "#0066CC", mid = "#D9D9D9",high = "#CC0000")


#Violin plot of a single operon, split between mono- and coculture, shown in all subpopulations

VlnPlot(Aa, assay= "RNA", features = "ACT74-operon1559", pt.size=0, split.by= "stim", y.max=8, slot="data")



###NEAR-seq figures

#NEAR volcano plot

NEAR <- SetIdent(NEAR, value = "Agg")

EnhancedVolcano(AaSgVsAaOnly,
                lab = rownames(AaSgVsAaOnly),
                x = 'avg_log2FC',
                y = 'p_val_adj',
                col=c("grey30", "#00513B", "#0072B2", "#D55E00"),
                pCutoff = 0.05,
                FCcutoff = 0.5,
                labSize = 0)

#Count matrix
Matrix <-NEAR@assays[["RNA"]]@counts
Seurat_Count_Matrix <- t(Matrix)

write.csv(Seurat_Count_Matrix, "NEAR_Count_Matrix_RNA.csv")


#violin plot for NEAR-seq data
NEAR <- SetIdent(NEAR, value = "orig.ident")

VlnPlot(NEAR, assay="RNA", features="nCount_RNA", pt.size=0, log=TRUE)

VlnPlot(NEAR, assay="RNA", features="nFeature_RNA", pt.size=0, log=TRUE)


#metadata output table
meta <- NEAR10min@meta.data
write.csv(meta, "NEAR_metadata_output.csv")


#scaled data output table
Matrix <- NEAR@assays[["integrated"]]@data
Seurat_Count_Matrix <- t(Matrix)

write.csv(Seurat_Count_Matrix, "NEAR_Count_Matrix_scaled.csv")
