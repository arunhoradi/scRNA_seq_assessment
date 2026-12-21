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

# Select first cirrhotic sample

obj <- seurat_list[["cirrhotic_1"]]

# Count cells with mitochondrial percentage > 5%

sum(obj$percent.mt > 5)

# Count cells with mitochondrial percentage > 10%

sum(obj$percent.mt > 10)

# Count cells with mitochondrial percentage > 20%

sum(obj$percent.mt > 20)

#calculate the cells aboven 10% mt content

sum(obj$percent.mt > 10) / ncol(obj) * 100

#creating vln plot for all 10 samples using for loop and saving them
#on newly created QC_plots folder

for (sample in names(seurat_list)) {
  
  obj <- seurat_list[[sample]]
  
  p <- VlnPlot(
    obj,
    features = c(
      "nFeature_RNA",
      "nCount_RNA",
      "percent.mt"
    ),
    ncol = 3
  )
  
  ggsave(
    filename = paste0(
      "results/QC_plots/",
      sample,
      "_QC_violin.pdf"
    ),
    plot = p,
    width = 12,
    height = 5
  )
  
}

#creating a QC summary table

qc_summary <- do.call(
  rbind,
  lapply(names(seurat_list), function(sample) {
    
    obj <- seurat_list[[sample]]
    
    data.frame(
      sample = sample,
      condition = unique(obj$condition)[1],
      cells = ncol(obj),
      median_genes = median(obj$nFeature_RNA),
      median_counts = median(obj$nCount_RNA),
      median_mt = median(obj$percent.mt),
      cells_mt_above_10 = sum(obj$percent.mt > 10),
      percent_cells_mt_above_10 =
        mean(obj$percent.mt > 10) * 100
    )
    
  })
)




print(qc_summary)

write.csv(qc_summary, "results/qc_summary.csv", row.names = FALSE)

#comparing the QC threshold across all sample

qc_comparison<- do.call(rbind, 
                        lapply(names(seurat_list), function(sample){
                          
                          obj <- seurat_list[[sample]]
                          
                          data.frame(sample = sample, 
                                     
                                     condition = unique(obj$condition),
                                     
                                     total_cells= ncol(obj), 
                                     
                                     retained_10= mean(obj$nFeature_RNA > 200&
                                                       obj$nFeature_RNA < 6000&
                                                       obj$percent.mt < 10)*100,
                                     
                                     retained_20= mean(obj$nFeature_RNA > 200&
                                                         obj$nFeature_RNA < 6000&
                                                         obj$percent.mt < 20)*100)
                          
                          
                        }) 
                        )

print(qc_comparison)

# Saving the QC comparison table in CSV format

write.csv(qc_comparison, "results/QC_threshold_comparison.csv", 
          row.names = FALSE)

# Visualizing the relation between QC metrics

obj<- seurat_list[["cirrhotic_1"]]

p1<- FeatureScatter(obj, feature1 = "nCount_RNA", feature2 = "percent.mt")

p2<- FeatureScatter(obj,feature1 = "nCount_RNA", feature2 = "nFeature_RNA")

p1+p2

# Creating the filtered Seurat list

seurat_filtered<- list()

for (sample in names(seurat_list)) {
  
  obj<- seurat_list[[sample]]
  
  filtered_obj<- subset(obj, subset = nFeature_RNA>200 &
                          nFeature_RNA<6000 &
                          percent.mt<20)
  seurat_filtered[[sample]]<- filtered_obj
  
  cat(sample, ": Before =", ncol(obj),
      "| After = ", ncol(filtered_obj), 
      "\n")
}
# Comparing cell numbers before and after filtering

filter_summary<- data.frame(
  sample= names(seurat_list),
  before= sapply(seurat_list, ncol),
  after= sapply(seurat_filtered, ncol)
  )
filter_summary$retention_percent<- 
  filter_summary$after / filter_summary$before *100

print(filter_summary)

write.csv(
  filter_summary,
  "results/QC_filter_summary.csv", row.names = FALSE)

saveRDS(seurat_filtered, file = "results/seurat_filtered_samples.rds")

#checking BiocManager package availability

print(requireNamespace("BiocManager", quietly = TRUE))

#checking scDblFinder package availability

print(requireNamespace("scDblFinder", quietly = TRUE))

#Installing scDblFinder using BiocManager

BiocManager::install("scDblFinder", ask = FALSE, update = FALSE)

#Installing scDblFinder

library(scDblFinder)
library(SingleCellExperiment)

