library(Seurat)

#Load normalized samples

seurat_normalized<- readRDS("results/seurat_normalized_samples.rds")

#Create empty list

seurat_pca<- list()

for (sample in names(seurat_normalized)) {
  
  cat("\nProcessing", sample, "\n")
  
  obj<- seurat_normalized[[sample]]
  
  #Scale Data
  
  obj<- ScaleData(obj,
                  feautures = VariableFeatures(obj))
  
  # Run PCA
  
  obj<- RunPCA(obj, features = VariableFeatures(obj),
               npcs=30)
  
  #storing the result
  
  seurat_pca[[sample]]<- obj
  
}

#Creating and saving a dimplot and elbow for all samples

library(ggplot2)

for (sample in names(seurat_pca)) {
  
  obj <- seurat_pca[[sample]]
  
  # PCA DimPlot
  p1 <- DimPlot(
    obj,
    reduction = "pca"
  ) + ggtitle(paste("PCA:", sample))
  
  # ElbowPlot
  p2 <- ElbowPlot(
    obj,
    ndims = 30
  ) + ggtitle(paste("Elbow Plot:", sample))
  
  # Save PCA plot
  ggsave(
    filename = paste0(
      "results/PCA_plots/",
      sample,
      "_PCA.pdf"
    ),
    plot = p1,
    width = 7,
    height = 5
  )
  
  # Save Elbow plot
  ggsave(
    filename = paste0(
      "results/PCA_plots/",
      sample,
      "_Elbow.pdf"
    ),
    plot = p2,
    width = 7,
    height = 5
  )
}
