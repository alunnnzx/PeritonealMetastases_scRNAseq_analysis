# =============================================================================
# Script: 01_data_import_and_preprocessing.R
# Purpose: Data import, quality control, and preprocessing for carcinoma scRNA-seq analysis
# Author: Jonny Ong
# Date: 2024
# =============================================================================

# Load required libraries
library(Seurat)
library(rhdf5)
library(ggplot2)
library(dplyr)

# Set random seed for reproducibility
set.seed(42)

# =============================================================================
# Data Import
# =============================================================================

#' Import and process carcinoma scRNA-seq data
#' @param root_directory Path to directory containing h5 files
#' @param sample_indices Vector of indices to select specific samples
#' @return List of Seurat objects
import_carcinoma_data <- function(root_directory, sample_indices = c(1,4,7,8,9,10)) {
  
  # Get h5 file paths
  h5_file_paths <- list.files(path = root_directory, pattern = "\\.h5$", full.names = TRUE)[sample_indices]
  
  # Create Seurat objects
  seu.list <- list()
  for (i in 1:length(h5_file_paths)) {
    seu.list[[i]] <- CreateSeuratObject(
      counts = Read10X_h5(h5_file_paths[i]), 
      min.cells = 3, 
      min.features = 200
    )
  }
  
  # Name samples
  names(seu.list) <- c("P_2_A","P_2_T","P_4_A","P_4_T","P_5_A","P_5_T")
  
  return(seu.list)
}

# =============================================================================
# Quality Control
# =============================================================================

#' Perform quality control on Seurat objects
#' @param seu.list List of Seurat objects
#' @return List of filtered Seurat objects
perform_quality_control <- function(seu.list) {
  
  for(i in 1:length(seu.list)) {
    # Calculate mitochondrial percentage
    seu.list[[i]][["percent.mt"]] <- PercentageFeatureSet(seu.list[[i]], pattern = "^MT-")
    
    # Add sample source information
    seu.list[[i]]@meta.data$source <- names(seu.list)[i]
    
    # Filter cells based on QC metrics
    seu.list[[i]] <- subset(seu.list[[i]], 
                           subset = nFeature_RNA > 500 & 
                                   nFeature_RNA < 5000 & 
                                   percent.mt < 20)
  }
  
  return(seu.list)
}

# =============================================================================
# Data Integration
# =============================================================================

#' Perform batch correction and data integration
#' @param seu.list List of Seurat objects
#' @return Integrated Seurat object
integrate_data <- function(seu.list) {
  
  # Normalize data and find variable features
  seu.list <- lapply(X = seu.list, FUN = function(x) {
    x <- NormalizeData(x)
    x <- FindVariableFeatures(x, selection.method = "vst", nfeatures = 2000)
  })
  
  # Select integration features
  features <- SelectIntegrationFeatures(object.list = seu.list)
  
  # Find integration anchors
  data.anchors <- FindIntegrationAnchors(
    object.list = seu.list, 
    anchor.features = features,
    reduction = "cca", 
    verbose = FALSE
  )
  
  # Integrate data
  data.combined <- IntegrateData(anchorset = data.anchors, verbose = FALSE)
  
  # Add sample group information
  barcode.df <- data.frame(barcode = colnames(data.combined))
  splitstr.f <- function(x) return(unlist(strsplit(x, split = "-"))[2])
  barcode.df$group <- unlist(lapply(barcode.df$barcode, FUN = splitstr.f))
  data.combined$sample_group <- barcode.df$group
  
  return(data.combined)
}

# =============================================================================
# Dimensionality Reduction and Clustering
# =============================================================================

#' Perform dimensionality reduction and clustering
#' @param data.combined Integrated Seurat object
#' @return Processed Seurat object
run_dimension_reduction <- function(data.combined) {
  
  # Set default assay to integrated
  DefaultAssay(data.combined) <- "integrated"
  
  # Scale data
  data.combined <- ScaleData(data.combined, verbose = FALSE)
  
  # Run PCA
  data.combined <- RunPCA(data.combined, npcs = 20, verbose = FALSE)
  
  # Run UMAP
  data.combined <- RunUMAP(data.combined, reduction = "pca", 
                          dims = 1:20, verbose = FALSE, seed.use = 42)
  
  # Find neighbors and clusters
  data.combined <- FindNeighbors(data.combined, reduction = "pca", 
                                dims = 1:20, verbose = FALSE)
  data.combined <- FindClusters(data.combined, resolution = 0.4, 
                               verbose = FALSE, random.seed = 42)
  
  # Switch back to RNA assay for downstream analysis
  DefaultAssay(data.combined) <- "RNA"
  
  return(data.combined)
}

# =============================================================================
# Add Sample Metadata
# =============================================================================

#' Add sample metadata including primary site and histology
#' @param data.combined Seurat object
#' @return Seurat object with metadata
add_sample_metadata <- function(data.combined) {
  
  # Add primary site information
  data.combined$Primary <- data.combined$source
  data.combined$Primary <- ifelse(grepl("4", data.combined$Primary), "Cervix",
                                 ifelse(grepl("5", data.combined$Primary), "Colorectal",
                                        ifelse(grepl("1", data.combined$Primary), "Peritoneal",
                                               ifelse(grepl("2", data.combined$Primary), "Gastric",
                                                      ifelse(grepl("3", data.combined$Primary), "Pelvic",
                                                             data.combined$Primary)))))
  
  # Add histology information
  data.combined$Histology <- data.combined$source
  data.combined$Histology <- ifelse(grepl("4", data.combined$Histology), "Adenocarcinoma",
                                   ifelse(grepl("5", data.combined$Histology), "Metastatic Adenocarcinoma",
                                          ifelse(grepl("1", data.combined$Histology), "Epithelioid Mesothelioma",
                                                 ifelse(grepl("2", data.combined$Histology), "Metastatic Carcinoma",
                                                        ifelse(grepl("3", data.combined$Histology), "GIST",
                                                               data.combined$Histology)))))
  
  return(data.combined)
}

# =============================================================================
# Main Execution
# =============================================================================

#' Main function to run complete data preprocessing pipeline
#' @param root_directory Path to data directory
#' @param output_dir Path to save processed data
#' @return Processed Seurat object
main_preprocessing <- function(root_directory, output_dir = "output") {
  
  cat("Starting data preprocessing pipeline...\n")
  
  # Create output directory if it doesn't exist
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }
  
  # Import data
  cat("Importing data...\n")
  seu.list <- import_carcinoma_data(root_directory)
  
  # Quality control
  cat("Performing quality control...\n")
  seu.list <- perform_quality_control(seu.list)
  
  # Data integration
  cat("Performing data integration...\n")
  data.combined <- integrate_data(seu.list)
  
  # Dimensionality reduction and clustering
  cat("Running dimensionality reduction and clustering...\n")
  data.combined <- run_dimension_reduction(data.combined)
  
  # Add metadata
  cat("Adding sample metadata...\n")
  data.combined <- add_sample_metadata(data.combined)
  
  # Save processed data
  cat("Saving processed data...\n")
  saveRDS(data.combined, file.path(output_dir, "carcinoma_processed_data.rds"))
  
  # Generate QC plots
  cat("Generating QC plots...\n")
  
  # UMAP by sample
  p1 <- DimPlot(data.combined, reduction = "umap", group.by = "source", 
                shuffle = TRUE, raster = TRUE) + 
    ggtitle("UMAP by Sample")
  ggsave(file.path(output_dir, "umap_sample_carcinoma.jpg"), 
         p1, width = 7, height = 4, dpi = 1000)
  
  # UMAP by cluster
  p2 <- DimPlot(data.combined, reduction = "umap", group.by = "seurat_clusters") + 
    ggtitle("UMAP by Cluster")
  ggsave(file.path(output_dir, "umap_cluster_carcinoma.jpg"), 
         p2, width = 7, height = 4, dpi = 500)
  
  cat("Data preprocessing completed successfully!\n")
  
  return(data.combined)
}

# =============================================================================
# Example Usage (commented out)
# =============================================================================

# Uncomment and modify the path below to run the pipeline
# root_directory <- "/path/to/your/carcinoma_input"
# data.combined <- main_preprocessing(root_directory)
