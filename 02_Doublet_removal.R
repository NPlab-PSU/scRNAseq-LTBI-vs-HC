# Script: 02_DoubletFinder.R  ------------------------------------------------------------------------------
# Description: Doublet prediction and filtering using DoubletFinder and Demuxlet ground truth for individual scRNA-seq datasets. This script uses the GEX_LTBI dataset as a representative example.


# 1. Load Libraries ------------------------------------------------------------------------------
library(Seurat)
library(SeuratData)
library(SeuratDisk)
library(SeuratObject)
library(SeuratWrappers)
library(DoubletFinder)
library(Azimuth)
library(tidyverse)
library(patchwork)
library(ggplot2)


# 2. Load Data and Run Azimuth Annotation ------------------------------------------------------------------------------
# Load the SoupX-corrected Seurat object from the previous step
seuobj <- readRDS("path/to/LTB_SoupX_corrected.rds")

# Initial Normalization and Perform preliminary cell type annotation using the Azimuth PBMC reference.
seuobj <- NormalizeData(seuobj)
seuobj <- RunAzimuth(seuobj, reference = "pbmcref")


# 3. Filtering by QC metrics and Pre-processing ------------------------------------------------------------------------------
# Filter out low-quality cells prior to doublet detection following the recommendations from the DoubletFinder tutorial.
seuobj <- subset(seuobj, subset = percent.mt < 10 & nFeature_RNA > 200)

# Standard Pre-processing
seuobj <- NormalizeData(seuobj, normalization.method = "LogNormalize", scale.factor = 10000) 
seuobj <- FindVariableFeatures(seuobj, selection.method = "vst", nfeatures = 2000) 
seuobj <- ScaleData(seuobj)
seuobj <- RunPCA(seuobj, features = VariableFeatures(object = seuobj))
seuobj <- FindNeighbors(seuobj, reduction = "pca", dims = 1:30)
seuobj <- FindClusters(seuobj, resolution = 0.8)
seuobj <- RunUMAP(seuobj, reduction = "pca", dims = 1:30)


# 4. Integrate Ground Truth (Demuxlet) & DoubletFinder Setup ------------------------------------------------------------------------------
# Add ground truth (GT) from Demuxlet genetic demultiplexing
seuobj$GT <- "Doublet"
seuobj$GT[seuobj$DROPLET.TYPE == "SNG"] <- "Singlet"
seuobj$GT[seuobj$DROPLET.TYPE == "DBL"] <- "Doublet"
seuobj$GT[seuobj$DROPLET.TYPE == "AMB"] <- "Doublet"

# pK Identification (ground-truth)
sweep.res.list <- paramSweep(seuobj, PCs = 1:30, sct = FALSE)
gt.calls <- seuobj@meta.data[rownames(sweep.res.list[[1]]), "GT"]
sweep.stats <- summarizeSweep(sweep.res.list, GT = TRUE, GT.calls = gt.calls)
bcmvn <- find.pK(sweep.stats)

# Save DF parameters
saveRDS(sweep.res.list, file = "path/to/LTB_sweep.res.list.rds") 
write.csv(bcmvn, file = "path/to/LTB_bcmvn.csv") 

# Find optimal pK from BCmetric
optimal_pK <- bcmvn %>% filter(BCmetric == max(BCmetric)) %>% select(pK) 
optimal_pK <- as.numeric(as.character(optimal_pK[[1]]))

# Homotypic Doublet Proportion Estimate 
# Calculate the expected doublet rate (nExp) : which is derived from the 10x Genomics protocol based on the number of cells loaded/recovered in this specific experiment.
nExp = 0.175 
homotypic.prop <- modelHomotypic(seuobj@meta.data$RNA_snn_res.0.8)       
nExp_poi <- round(nExp * nrow(seuobj@meta.data))
nExp_poi.adj <- round(nExp_poi * (1 - homotypic.prop)) 


# 5. Run DoubletFinder ------------------------------------------------------------------------------
# Run DoubletFinder with varying classification stringencies 
LTB.df <- doubletFinder(seuobj, PCs = 1:30, pN = 0.25, pK = optimal_pK, nExp = nExp_poi, reuse.pANN = FALSE, sct = FALSE)

pANN_col <- paste0("pANN_0.25_", optimal_pK, "_", nExp_poi)

LTB.df <- doubletFinder(LTB.df, PCs = 1:30, pN = 0.25, pK = optimal_pK, nExp = nExp_poi.adj, reuse.pANN = pANN_col, sct = FALSE)

# Rename the final classification column 
colnames(LTB.df@meta.data)[length(LTB.df@meta.data)] <- "DoubletFinder"


# 6. Visualization and Save Outputs ------------------------------------------------------------------------------
# Visualize results from Demuxlet (GT) and DoubletFinder

png("path/to/LTB_DropletType_Prediction.png", width = 1200, height = 400)
DimPlot(LTB.df, reduction = "umap", group.by = c("GT","DROPLET.TYPE","DoubletFinder"))
dev.off()

# Export metadata and full processed object
write.csv(LTB.df@meta.data, "path/to/LTB_meta_DF_complete.csv")
saveRDS(LTB.df, "path/to/LTB_DF_complete.rds")


# 7. Subset Singlets for Further Analysis ------------------------------------------------------------------------------
# Subset cells that are singlets in both Demuxlet and DoubletFinder
LTB_singlet <- subset(LTB.df, subset = DROPLET.TYPE == "SNG" & DoubletFinder == "Singlet")

# Re-run standard pre-processing on the singlet object
LTB_singlet <- NormalizeData(LTB_singlet, normalization.method = "LogNormalize", scale.factor = 10000) 
LTB_singlet <- FindVariableFeatures(LTB_singlet, selection.method = "vst", nfeatures = 2000) 
LTB_singlet <- ScaleData(LTB_singlet)
LTB_singlet <- RunPCA(LTB_singlet, features = VariableFeatures(object = LTB_singlet))
LTB_singlet <- FindNeighbors(LTB_singlet, reduction = "pca", dims = 1:30)
LTB_singlet <- FindClusters(LTB_singlet, resolution = 0.8)
LTB_singlet <- RunUMAP(LTB_singlet, reduction = "pca", dims = 1:30)

# Save the singlet object
saveRDS(LTB_singlet, "path/to/LTB_singlet.rds")
