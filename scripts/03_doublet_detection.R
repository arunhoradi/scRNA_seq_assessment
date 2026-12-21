# ==========================================
# Project: Cirrhosis scRNA-seq Assessment
# Script: 03_doublet_detection.R
# Purpose: Detect doublets in 10 CD45+ samples
# ==========================================

library(Seurat)
library(scDblFinder)
library(SingleCellExperiment)

# Load QC-filtered samples

seurat_filtered <- readRDS(
  "results/seurat_filtered_samples.rds"
)

# Create empty lists

doublet_results <- list()
doublet_summary <- list()

# Set seed for reproducibility

set.seed(123)

# Process each sample

for (sample in names(seurat_filtered)) {
  
  cat("\nProcessing:", sample, "\n")
  
  obj <- seurat_filtered[[sample]]
  
  # Convert to SingleCellExperiment
  
  sce <- as.SingleCellExperiment(obj)
  
  # Run doublet detection
  
  sce <- scDblFinder(sce)
  
  # Add doublet information to Seurat metadata
  
  obj$doublet_score <- sce$scDblFinder.score
  
  obj$doublet_class <- sce$scDblFinder.class
  
  # Storing updated Seurat object
  
  doublet_results[[sample]] <- obj
  
  # Create summary
  
  doublet_summary[[sample]] <- data.frame(
    sample = sample,
    condition = unique(obj$condition)[1],
    total_cells = ncol(obj),
    singlets = sum(obj$doublet_class == "singlet"),
    doublets = sum(obj$doublet_class == "doublet"),
    doublet_percent =
      mean(obj$doublet_class == "doublet") * 100
  )
  
}

# Combine summaries

doublet_summary_df <- do.call(
  rbind,
  doublet_summary
)


# Display results

print(doublet_summary_df)

# Save doublet summary

write.csv(
  doublet_summary_df,
  "results/doublet_summary.csv",
  row.names = FALSE
)

# Save Seurat objects with doublet annotations

saveRDS(
  doublet_results,
  "results/seurat_doublet_annotated.rds"
)

cat("\nDoublet detection completed!\n")

#Creating an empty list

seurat_singlets<-list()

#Filtering and keeping only predicted singlets for each sample

for (sample in names(doublet_results)) {
  
  obj<- doublet_results[[sample]]
  
  singlet_obj<- subset(obj, subset= doublet_class == "singlet")
  
  seurat_singlets[[sample]]<- singlet_obj
  
  cat(sample, "|before:", ncol(obj), 
      "|After:", ncol(singlet_obj), "\n")
  
}

#Creating singlet summary dataframe

singlet_summary<- data.frame(sample = names(doublet_results),
                             before = sapply(doublet_results, ncol),
                             after = sapply(seurat_singlets, ncol))

singlet_summary$removed <-
  singlet_summary$before - singlet_summary$after

singlet_summary$retention_percent <-
  singlet_summary$after /
  singlet_summary$before * 100

print(singlet_summary)
   
#Saving the seurat_singlet obj in results folder

saveRDS(
  seurat_singlets,
  "results/seurat_singlets.rds"
)

write.csv(singlet_summary, "results/singlet_summary.csv", 
          row.names = FALSE)


