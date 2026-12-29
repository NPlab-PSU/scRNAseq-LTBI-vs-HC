# Script: 01_SoupX_correction.R ------------------------------------------------------------------------------
# Description: Ambient RNA removal (SoupX) and initial pre-processing for individual scRNA-seq datasets. This script uses the GEX_LTBI dataset as a representative example.

# 1. Load Libraries------------------------------------------------------------------------------
library(Seurat)
library(tidyverse)
library(patchwork)
library(SoupX)
library(ggplot2)


# 2. Load Data and Metadata ------------------------------------------------------------------------------
# Load filtered matrix
filtered_file <- Read10X(data.dir = "path/to/outs/filtered_feature_bc_matrix") 

# Load and clean demuxlet metadata
LTB.meta <- read.table("path/to/demuxlet_outputs/demuxlet_AIDA2_LTB_GEX_maf0.05_nominsnp_20240312.best", row.names = 2, header = TRUE) 

LTB.meta  = subset(LTB.meta , select = -c(INT_ID, NUM.SNPS, NUM.READS,
                                          BEST.LLK, NEXT.GUESS, NEXT.LLK, DIFF.LLK.BEST.NEXT,
                                          BEST.POSTERIOR, SNG.POSTERIOR, SNG.BEST.LLK, SNG.NEXT.GUESS,
                                          SNG.NEXT.LLK, SNG.ONLY.POSTERIOR, DBL.BEST.GUESS, DBL.BEST.LLK,
                                          DIFF.LLK.SNG.DBL, BEST.GUESS))


# 3. Create Initial Seurat Object ------------------------------------------------------------------------------
seuobj <- CreateSeuratObject(counts = filtered_file,
                             meta.data = LTB.meta, 
                             project = "GEX_LTB")

seuobj[["percent.mt"]] <- PercentageFeatureSet(seuobj, pattern = "^MT-")
 
seuobj  <-NormalizeData(seuobj , normalization.method = "LogNormalize", scale.factor = 10000) 
seuobj <- FindVariableFeatures(seuobj, selection.method = "vst", nfeatures = 2000) 
seuobj <- ScaleData(seuobj)
seuobj <- RunPCA(seuobj, features = VariableFeatures(object =seuobj))
seuobj <- FindNeighbors(seuobj, reduction = "pca", dims = 1:30)
seuobj <- FindClusters(seuobj, resolution = 0.8)
seuobj <- RunUMAP(seuobj ,reduction = "pca",  dims = 1:30)

# Save uncorrected metadata
write.csv(seuobj@meta.data, "path/to/LTB_meta_uncorrected.csv")  


# 4. Ambient RNA Removal (SoupX) ------------------------------------------------------------------------------
# Load 10X data to create a SoupChannel object
# Note: The "outs" directory contain both the "raw_feature_bc_matrix" and "filtered_feature_bc_matrix" for SoupX to work properly.
soup_channel <- load10X("path/to/outs") 

# Add clustering and UMAP information
meta <- seuobj@meta.data
umap <- seuobj@reductions$umap@cell.embeddings
soup_channel <- setClusters(soup_channel, setNames(meta$RNA_snn_res.0.8, rownames(meta)))
soup_channel <- setDR(soup_channel, umap)

# Estimate contamination fraction (rho)
# Step 1: Try running the automated method first to get a baseline estimation.
#soup_channel <- autoEstCont(soup_channel)

# Step 2: Manually adjust the rho value to optimize the removal of ambient RNA.
manual_rho <- 0.10 
soup_channel <- setContaminationFraction(soup_channel, manual_rho)

# Correct the expression profile
out <- adjustCounts(soup_channel)


# 5. Create Corrected Seurat Object ------------------------------------------------------------------------------
LTB_corrected <- CreateSeuratObject(counts = out, 
                                 project = "GEX_LTB", 
                                 assay = "RNA", 
                                 meta.data = LTB.meta) 

# Calculate additional QC metrics
LTB_corrected[["percent.mt"]] <- PercentageFeatureSet(LTB_corrected, pattern = "^MT-")
LTB_corrected[["percent.ribo"]] <- PercentageFeatureSet(LTB_corrected, pattern = "^RPS|^RPL") 
LTB_corrected[["percent.hb"]] <- PercentageFeatureSet(LTB_corrected, pattern = "^HB[^P]")

# Pre-process corrected object
LTB_corrected <- NormalizeData(LTB_corrected, normalization.method = "LogNormalize", scale.factor = 10000)
LTB_corrected <- FindVariableFeatures(LTB_corrected, selection.method = "vst", nfeatures = 2000)
LTB_corrected <- ScaleData(LTB_corrected)
LTB_corrected <- RunPCA(LTB_corrected, features = VariableFeatures(object = LTB_corrected))
LTB_corrected <- FindNeighbors(LTB_corrected, reduction = "pca", dims = 1:30)
LTB_corrected <- FindClusters(LTB_corrected, resolution = 0.8)
LTB_corrected <- RunUMAP(LTB_corrected, reduction = "pca", dims = 1:30)


# 6. Save Outputs ------------------------------------------------------------------------------
write.csv(LTB_corrected@meta.data, "path/to/LTB_meta_corrected.csv")
saveRDS(LTB_corrected, "path/to/LTB_SoupX_corrected.rds")

