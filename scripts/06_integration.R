library(Seurat)

# Loading the singlet only samples

seurat_singlets<- readRDS("results/seurat_singlets.rds")

# Giving each cell a unique sample prefix

for (sample in names(seurat_singlets)) {
  
  seurat_singlets[[sample]]<- RenameCells(seurat_singlets[[sample]], 
                                          add.cell.id = sample)
  
}

combined<- merge(x= seurat_singlets[[1]], 
                 y= seurat_singlets[-1],
                 project="Cirrhosis_CD45")


# Normalize and identify variable features

combined<- NormalizeData(combined)

combined<- FindVariableFeatures(combined, selection.method = "vst",
                                nfeatures = 2000)

#scaling data and RunPCA

combined<- ScaleData(combined)

combined<- RunPCA(combined, npcs = 30)

# Integrating using RPCA

combined<- IntegrateLayers(object = combined, method = RPCAIntegration,
                           orig.reduction = "pca", new.reduction = "integrated.rpca",
                           verbose = FALSE
                           )

# Saving the integrated object

saveRDS(combined, "results/seurat_integrated.rds")


# Generating the UMAP

combined <- RunUMAP(
  combined,
  reduction = "integrated.rpca",
  dims = 1:20
)

# Visualising the samples and conditions

DimPlot(combined, reduction = "umap",
        group.by = "sample_id")

DimPlot(combined, reduction = "umap",
        group.by = "condition")

#Saving UMAP results

saveRDS(
  combined,
  "results/seurat_integrated_umap.rds"
)

