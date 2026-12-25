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

top10_markers %>%
  select(cluster, gene, avg_log2FC, p_val_adj) %>%
  print(n = Inf)

immune_markers <- c(
  "CD3D", "CD3E", "TRAC",
  "CD4", "IL7R",
  "CD8A", "CD8B",
  "NKG7", "GNLY", "KLRD1",
  "MS4A1", "CD79A",
  "JCHAIN", "MZB1",
  "LYZ", "FCN1", "S100A8",
  "C1QA", "C1QB", "CD68",
  "FCER1A", "CD1C"
)

# Keep markers present in the dataset
immune_markers <- intersect(
  immune_markers,
  rownames(combined)
)

p <- DotPlot(
  combined,
  features = immune_markers
) + RotatedAxis()

print(p)

ggsave(
  "results/immune_cell_marker_DotPlot.pdf",
  plot = p,
  width = 15,
  height = 7
)

# Preparing the cluster annotation table 

clusters <- levels(Idents(combined))

annotation_table <- data.frame(
  cluster = clusters,
  cell_type = NA_character_
)

print(annotation_table)

#extracting the top 5 markers for each cluster

top5 <- top10_markers %>% group_by(cluster) %>%
  slice_max(
    order_by = avg_log2FC,
    n = 5,
    with_ties = FALSE
  ) %>%
  summarise(
    markers = paste(gene, collapse = ", "),
    .groups = "drop"
  )

print(top5, n = Inf)

write.csv(
  top5,
  "results/top5_markers_by_cluster.csv",
  row.names = FALSE
)

#since we have got non immune cell populations, 
#validating the cd45+ expression

p1 <- FeaturePlot(
  combined,
  features = "PTPRC",
  reduction = "umap"
)

print(p1)

p2 <- DotPlot(
  combined,
  features = "PTPRC"
) + RotatedAxis()

print(p2)

ggsave(
  "results/PTPRC_FeaturePlot.pdf",
  plot = p1,
  width = 8,
  height = 6
)

ggsave(
  "results/PTPRC_DotPlot.pdf",
  plot = p2,
  width = 9,
  height = 6
)

# Additional marker validation

validation_markers <- c(
  "PTPRC",
  "CD3D",
  "CD79A",
  "NKG7",
  "LYZ",
  "PECAM1",
  "VWF",
  "EPCAM",
  "KRT19",
  "RGS5",
  "ACTA2"
)

validation_markers <- intersect(
  validation_markers,
  rownames(combined)
)

p3 <- DotPlot(
  combined,
  features = validation_markers
) + RotatedAxis()

print(p3)

ggsave(
  "results/cell_identity_validation_DotPlot.pdf",
  plot = p3,
  width = 13,
  height = 7
)

# Creating the annotation table

# Create cluster annotations
cell_annotations <- c(
  "CD4 T cells",              # 0
  "CD8 T cells",              # 1
  "NK cells",                 # 2
  "Classical monocytes",      # 3
  "Cytotoxic NK cells",       # 4
  "B cells",                  # 5
  "Endothelial cells",        # 6
  "cDC2",                     # 7
  "Epithelial-like cells",    # 8
  "TREM2+ macrophages",       # 9
  "Kupffer-like macrophages", # 10
  "Cytotoxic lymphocytes",    # 11
  "Plasma cells",             # 12
  "Proliferating cells",      # 13
  "Pericyte-like cells",      # 14
  "cDC1",                     # 15
  "pDC-like cells",           # 16
  "Endothelial cells",        # 17
  "Unresolved immune cells",  # 18
  "Unresolved cells",         # 19
  "Mast cells"                # 20
)

names(cell_annotations) <- as.character(0:20)

Idents(combined) <- "seurat_clusters"

combined <- RenameIdents(
  combined,
  cell_annotations
)

combined <- RenameIdents(
  combined,
  cell_annotations
)

combined$cell_type <- Idents(combined)

# Generating annotated UMAP

p <- DimPlot(
  combined,
  reduction = "umap",
  group.by = "cell_type",
  label = TRUE,
  repel = TRUE
) +
  ggtitle("CD45+ Liver Cell-Type Annotation")

print(p)

ggsave(
  filename = "results/annotated_celltypes_UMAP.pdf",
  plot = p,
  width = 12,
  height = 9
)
# Visualising the healthy and cirrhotic samples seperately

p2 <- DimPlot(
  combined,
  reduction = "umap",
  group.by = "cell_type",
  split.by = "condition",
  label = TRUE,
  repel = TRUE
)

print(p2)

ggsave(
  filename = "results/annotated_celltypes_by_condition.pdf",
  plot = p2,
  width = 16,
  height = 8
)

saveRDS(
  combined,
  file = "results/seurat_annotated.rds"
)
