# ==========================================
# Project: Cirrhosis scRNA-seq Assessment
# Script: 07_clustering.R
# Purpose: Cluster CD45+ immune cells
# ==========================================

library(Seurat)
library(ggplot2)

# Loading the Intigrated UMAP object

combined<- readRDS("results/seurat_integrated_umap.rds")

#Finding the nearest neighbours

combined <- FindNeighbors(combined, reduction= "integrated.rpca",
                          dims=1:20)

# Identifying the clusters

combined <- FindClusters(combined, resolution = 0.5)

# calculating the UMAP

combined <- RunUMAP(combined, reduction = "integrated.rpca",
                    dims = 1:30)

# Visualizing the clusters

p1 <- DimPlot(combined, reduction = "umap",
        group.by = "seurat_clusters",
        label = TRUE) + ggtitle("CD45+ Immune cell clusters")

print(p1)

ggsave("results/CD45+_clusters_UMAP.pdf", 
       plot = p1, width = 9,
       height = 7)

# Saving the clustered seurat object

saveRDS(combined, "results/seurat_clustered.rds")

cat("\nClustering completed!\n")

#Creating the cluster summary

cluster_summary <- as.data.frame( table
                                  ( cluster = combined$seurat_clusters, 
                                    condition = combined$condition))
print(cluster_summary)

write.csv(cluster_summary, "results/cluster_summary.csv", 
          row.names = FALSE)
