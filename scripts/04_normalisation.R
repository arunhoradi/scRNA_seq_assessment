library(Seurat)

# Load singlet-only samples

seurat_singlets <- readRDS(
  "results/seurat_singlets.rds"
)

# Create a list for normalized objects

seurat_normalized <- list()

# Normalize each sample

for (sample in names(seurat_singlets)) {
  
  cat("\nNormalizing:", sample, "\n")
  
  obj <- seurat_singlets[[sample]]
  
  obj <- NormalizeData(
    obj,
    normalization.method = "LogNormalize",
    scale.factor = 10000
  )
  
  # Identify highly variable genes
  
  obj <- FindVariableFeatures(
    obj,
    selection.method = "vst",
    nfeatures = 2000
  )
  
  seurat_normalized[[sample]] <- obj
}

# Save normalized samples

saveRDS(
  seurat_normalized,
  "results/seurat_normalized_samples.rds"
)

cat("\nNormalization completed!\n")

