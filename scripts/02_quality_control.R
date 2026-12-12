# ==============================================
# Project: Cirrhosis scRNA-seq Assessment
# Script: 02_quality_control.R
# Purpose: Quality control of 10 CD45+ samples
# ==============================================

library(Seurat)

#loading previuosly saved seurat objects

seurat_list<- readRDS("results/seurat_raw_samples.rds")

#calculating the mitochondrial percentage

for (sample in names(seurat_list)) {
  
  seurat_list[[sample]][["percent.mt"]]<- 
    PercentageFeatureSet(seurat_list[[sample]], pattern = "^MT-")
}

#Generating the vln plot for the sample

VlnPlot(seurat_list[["cirrhotic_1"]], 
        features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
