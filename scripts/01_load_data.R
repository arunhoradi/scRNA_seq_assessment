# ==============================================
# Project: Cirrhosis scRNA-seq Assessment
# Script: 01_load_data.R
# Purpose: Load 10 CD45+ liver samples
# ==============================================

library(Seurat)

# Define sample names

samples <- c(paste0("cirrhotic_", 1:5), paste0("healthy_", 1:5))

# Here I am creating a empty seurat list and then i will load data in to it

seurat_list<- list()

#load each sample using for loop

for (sample in samples){
 cat("\nloading:", sample, "\n")
  
  sample_dir<- file.path("data", sample)
  
  #Identifying the three input files in each sample
  
  matrix_file <- list.files(sample_dir, pattern = "_matrix\\.mtx$", full.names = TRUE )
  
  barcode_file <- list.files(sample_dir, pattern = "_barcodes\\.tsv$", full.names = TRUE)
  
  gene_file <- list.files(sample_dir, pattern = "_genes\\.tsv$", full.names = TRUE)
  
  #To check and confirm that 1 of each file exists in the sample folder
  
  stopifnot(
    length(matrix_file)==1,
    length(barcode_file)==1,
    length(gene_file)==1
  )
  
  #Read count matrix
  
  counts<- ReadMtx(mtx = matrix_file,
                   cells = barcode_file,
                   features = gene_file,
                   feature.column = 2)
  
  #Create Seurat object
  obj<- CreateSeuratObject(counts = counts,
                           project = sample,
                           min.cells=0, 
                           min.features=0)
  #Add sample metadata
  
  obj$sample_id<- sample
  obj$condition<- ifelse(grepl("cirrhotic_", sample), 
                         "cirrhotic", "healthy")
  
  #store object
  
  seurat_list[[sample]]<- obj
  
  # Display sample summary
  cat(
    "Cells:", ncol(obj),
    "| Genes:", nrow(obj),
    "\n"
  )
}

# Save all samples
saveRDS(
  seurat_list,
  file = "results/seurat_raw_samples.rds"
)

cat("\nAll 10 samples loaded successfully!\n")

seurat_list <- readRDS("results/seurat_raw_samples.rds")
  
  
  
  







