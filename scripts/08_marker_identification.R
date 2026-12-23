# ==========================================
# Project: Cirrhosis scRNA-seq Assessment
# Script: 08_marker_identification.R
# Purpose: Identify cluster marker genes
# ==========================================

library(Seurat)
library(dplyr)
library(ggplot2)

#Loading the clustered seurat objects

combined <- readRDS("results/seurat_clustered.rds")

# Using RNA assay for marker identification

DefaultAssay(combined) <- "RNA"

#Joining RNA layers

combined<- JoinLayers(combined, assay = "RNA")

# Identifying the marker gene for all clusters

markers <- FindAllMarkers(combined, only.pos = TRUE,
                          min.pct = 0.25,
                          logfc.threshold = 0.25)

#Selecting the significant markers

significant_markers <- markers %>%
  filter(
    p_val_adj < 0.05,
    avg_log2FC > 0.25
  )

# Finding top 10 markers using pipe operator

top10_markers <- 
  significant_markers %>% group_by(cluster) %>% slice_max(order_by = avg_log2FC,
                               n = 10, with_ties = FALSE)
# Save top markers

write.csv(
  top10_markers,
  "results/top10_cluster_markers.csv",
  row.names = FALSE
)

cat("\nMarker identification completed!\n")

# Visualising known immune cell markers


# Create FeaturePlot

p1 <- FeaturePlot(
  combined,
  features = c("CD3D", "MS4A1", "NKG7", "LYZ"),
  ncol = 2
)

print(p1)

# Save FeaturePlot

ggsave(
  filename = "results/immune_marker_FeaturePlot.pdf",
  plot = p1,
  width = 12,
  height = 10
)

#Generating the marker heat map
combined <- ScaleData(
  combined,
  features = unique(top10_markers$gene)
)

p2 <- DoHeatmap(
  combined,
  features = unique(top10_markers$gene)
)

print(p2)

ggsave(
  filename = "results/cluster_marker_heatmap.pdf",
  plot = p2,
  width = 14,
  height = 10
)

