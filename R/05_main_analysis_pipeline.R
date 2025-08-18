# =============================================================================
# Script: 05_main_analysis_pipeline.R
# Purpose: Main pipeline script for carcinoma scRNA-seq analysis
# Author: Jonny Ong
# Date: 2024
# =============================================================================

# Load required libraries
library(Seurat)
library(ggplot2)
library(dplyr)

# Set random seed for reproducibility
set.seed(42)

# =============================================================================
# Configuration
# =============================================================================

#' Configuration settings for the analysis pipeline
#' @return List of configuration parameters
get_config <- function() {
  config <- list(
    # Data paths
    root_directory = "/path/to/your/carcinoma_input",  # Update this path
    output_dir = "output",
    
    # Analysis parameters
    min_cells = 3,
    min_features = 200,
    n_features = 2000,
    n_pcs = 20,
    resolution = 0.4,
    
    # Quality control thresholds
    min_nFeature_RNA = 500,
    max_nFeature_RNA = 5000,
    max_percent_mt = 20,
    
    # Genes of interest
    genes_of_interest = c("S100A10", "SERPINE1"),
    
    # Cell type colors
    celltype_colors = c(
      "Macrophages" = "#A6CEE3",
      "T_cells" = "#1F78B4", 
      "NK_cells" = "#B2DF8A",
      "B_cells" = "#33A02C",
      "Plasma_cells" = "#FB9A99",
      "Dendritic_cells" = "#E31A1C",
      "Mast_cells" = "#FDBF6F",
      "Fibroblasts" = "#FF7F00",
      "Endothelial_cells" = "#CAB2D6",
      "Epithelial_cells" = "#6A3D9A",
      "Neutrophils" = "#666666"
    )
  )
  
  return(config)
}

# =============================================================================
# Main Pipeline Function
# =============================================================================

#' Main pipeline function for carcinoma scRNA-seq analysis
#' @param config Configuration parameters
#' @param run_preprocessing Whether to run data preprocessing
#' @param run_deg_analysis Whether to run differential expression analysis
#' @param run_gene_analysis Whether to run gene expression analysis
#' @param run_fibroblast_analysis Whether to run fibroblast subpopulation analysis
#' @return List of analysis results
main_pipeline <- function(config = get_config(),
                         run_preprocessing = TRUE,
                         run_deg_analysis = TRUE,
                         run_gene_analysis = TRUE,
                         run_fibroblast_analysis = TRUE) {
  
  cat("Starting carcinoma scRNA-seq analysis pipeline...\n")
  cat("Configuration:\n")
  cat("  Root directory:", config$root_directory, "\n")
  cat("  Output directory:", config$output_dir, "\n")
  cat("  Genes of interest:", paste(config$genes_of_interest, collapse = ", "), "\n\n")
  
  # Create output directory
  if (!dir.exists(config$output_dir)) {
    dir.create(config$output_dir, recursive = TRUE)
  }
  
  results <- list()
  
  # Step 1: Data preprocessing
  if (run_preprocessing) {
    cat("Step 1: Data preprocessing...\n")
    tryCatch({
      # Source the preprocessing script
      source("01_data_import_and_preprocessing.R")
      
      # Run preprocessing
      data.combined <- main_preprocessing(config$root_directory, config$output_dir)
      results$preprocessing <- data.combined
      
      cat("✓ Data preprocessing completed successfully\n\n")
    }, error = function(e) {
      cat("✗ Error in data preprocessing:", e$message, "\n")
      stop("Pipeline failed at preprocessing step")
    })
  } else {
    cat("Step 1: Data preprocessing skipped\n")
    # Load preprocessed data if available
    if (file.exists(file.path(config$output_dir, "carcinoma_processed_data.rds"))) {
      data.combined <- readRDS(file.path(config$output_dir, "carcinoma_processed_data.rds"))
      results$preprocessing <- data.combined
      cat("✓ Loaded preprocessed data\n\n")
    } else {
      stop("Preprocessed data not found. Please run preprocessing first.")
    }
  }
  
  # Step 2: Differential expression analysis
  if (run_deg_analysis) {
    cat("Step 2: Differential expression analysis...\n")
    tryCatch({
      # Source the DEG analysis script
      source("02_differential_expression_analysis.R")
      
      # Run DEG analysis
      annotated_data <- main_deg_analysis(data.combined, config$output_dir)
      results$deg_analysis <- annotated_data
      
      cat("✓ Differential expression analysis completed successfully\n\n")
    }, error = function(e) {
      cat("✗ Error in differential expression analysis:", e$message, "\n")
      stop("Pipeline failed at DEG analysis step")
    })
  } else {
    cat("Step 2: Differential expression analysis skipped\n")
    # Load annotated data if available
    if (file.exists(file.path(config$output_dir, "carcinoma_annotated_data.rds"))) {
      annotated_data <- readRDS(file.path(config$output_dir, "carcinoma_annotated_data.rds"))
      results$deg_analysis <- annotated_data
      cat("✓ Loaded annotated data\n\n")
    } else {
      stop("Annotated data not found. Please run DEG analysis first.")
    }
  }
  
  # Step 3: Gene expression analysis
  if (run_gene_analysis) {
    cat("Step 3: Gene expression analysis...\n")
    tryCatch({
      # Source the gene expression analysis script
      source("03_gene_expression_analysis.R")
      
      # Run gene expression analysis
      gene_results <- main_gene_expression_analysis(annotated_data, config$output_dir)
      results$gene_analysis <- gene_results
      
      cat("✓ Gene expression analysis completed successfully\n\n")
    }, error = function(e) {
      cat("✗ Error in gene expression analysis:", e$message, "\n")
      warning("Gene expression analysis failed, continuing with remaining steps")
    })
  } else {
    cat("Step 3: Gene expression analysis skipped\n\n")
  }
  
  # Step 4: Fibroblast subpopulation analysis
  if (run_fibroblast_analysis) {
    cat("Step 4: Fibroblast subpopulation analysis...\n")
    tryCatch({
      # Source the fibroblast analysis script
      source("04_fibroblast_subpopulation_analysis.R")
      
      # Run fibroblast analysis
      fibroblast_results <- main_fibroblast_analysis(annotated_data, config$output_dir)
      results$fibroblast_analysis <- fibroblast_results
      
      cat("✓ Fibroblast subpopulation analysis completed successfully\n\n")
    }, error = function(e) {
      cat("✗ Error in fibroblast analysis:", e$message, "\n")
      warning("Fibroblast analysis failed, continuing with remaining steps")
    })
  } else {
    cat("Step 4: Fibroblast subpopulation analysis skipped\n\n")
  }
  
  # Save final results
  cat("Saving final results...\n")
  saveRDS(results, file.path(config$output_dir, "complete_analysis_results.rds"))
  
  # Generate summary report
  generate_summary_report(results, config$output_dir)
  
  cat("Pipeline completed successfully!\n")
  cat("Results saved to:", config$output_dir, "\n")
  
  return(results)
}

# =============================================================================
# Summary Report Generation
# =============================================================================

#' Generate a summary report of the analysis
#' @param results Analysis results
#' @param output_dir Output directory
generate_summary_report <- function(results, output_dir) {
  
  cat("Generating summary report...\n")
  
  # Create report file
  report_file <- file.path(output_dir, "analysis_summary.txt")
  
  sink(report_file)
  
  cat("CARCINOMA scRNA-seq ANALYSIS SUMMARY\n")
  cat("=====================================\n\n")
  
  cat("Analysis Date:", Sys.Date(), "\n")
  cat("Analysis Time:", Sys.time(), "\n\n")
  
  # Preprocessing summary
  if (!is.null(results$preprocessing)) {
    cat("1. DATA PREPROCESSING\n")
    cat("   - Number of cells:", ncol(results$preprocessing), "\n")
    cat("   - Number of genes:", nrow(results$preprocessing), "\n")
    cat("   - Number of samples:", length(unique(results$preprocessing$source)), "\n")
    cat("   - Samples:", paste(unique(results$preprocessing$source), collapse = ", "), "\n\n")
  }
  
  # DEG analysis summary
  if (!is.null(results$deg_analysis)) {
    cat("2. DIFFERENTIAL EXPRESSION ANALYSIS\n")
    cat("   - Number of clusters:", length(levels(results$deg_analysis$seurat_clusters)), "\n")
    cat("   - Cell types identified:", paste(unique(results$deg_analysis$CellType), collapse = ", "), "\n\n")
  }
  
  # Gene expression analysis summary
  if (!is.null(results$gene_analysis)) {
    cat("3. GENE EXPRESSION ANALYSIS\n")
    cat("   - Genes analyzed: S100A10, SERPINE1\n")
    if (!is.null(results$gene_analysis$correlation)) {
      cat("   - Correlation coefficient (S100A10 vs SERPINE1):", 
          round(results$gene_analysis$correlation$correlation_coefficient, 3), "\n")
      cat("   - P-value:", format.pval(results$gene_analysis$correlation$p_value, digits = 3), "\n")
    }
    cat("\n")
  }
  
  # Fibroblast analysis summary
  if (!is.null(results$fibroblast_analysis)) {
    cat("4. FIBROBLAST SUBPOPULATION ANALYSIS\n")
    if (!is.null(results$fibroblast_analysis$fibroblast_data)) {
      fibro_data <- results$fibroblast_analysis$fibroblast_data
      cat("   - Number of fibroblast cells:", ncol(fibro_data), "\n")
      cat("   - Subpopulations identified:", 
          paste(unique(fibro_data$subpopulation), collapse = ", "), "\n")
    }
    cat("\n")
  }
  
  cat("FILES GENERATED\n")
  cat("===============\n")
  
  # List generated files
  files <- list.files(output_dir, recursive = TRUE)
  for (file in files) {
    cat("  -", file, "\n")
  }
  
  sink()
  
  cat("Summary report saved to:", report_file, "\n")
}

# =============================================================================
# Utility Functions
# =============================================================================

#' Check if required packages are installed
#' @return Logical indicating if all packages are available
check_packages <- function() {
  required_packages <- c(
    "Seurat", "ggplot2", "dplyr", "openxlsx", "enrichR", 
    "patchwork", "gridExtra", "grid", "writexl", "monocle", 
    "NMF", "ggalluvial", "CellChat", "rhdf5"
  )
  
  missing_packages <- c()
  
  for (pkg in required_packages) {
    if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
      missing_packages <- c(missing_packages, pkg)
    }
  }
  
  if (length(missing_packages) > 0) {
    cat("Missing packages:", paste(missing_packages, collapse = ", "), "\n")
    cat("Please install missing packages before running the pipeline.\n")
    return(FALSE)
  } else {
    cat("All required packages are available.\n")
    return(TRUE)
  }
}

#' Validate input data
#' @param root_directory Path to data directory
#' @return Logical indicating if data is valid
validate_input_data <- function(root_directory) {
  if (!dir.exists(root_directory)) {
    cat("Error: Data directory does not exist:", root_directory, "\n")
    return(FALSE)
  }
  
  h5_files <- list.files(path = root_directory, pattern = "\\.h5$", full.names = TRUE)
  if (length(h5_files) == 0) {
    cat("Error: No .h5 files found in data directory.\n")
    return(FALSE)
  }
  
  cat("Found", length(h5_files), "h5 files in data directory.\n")
  return(TRUE)
}

# =============================================================================
# Example Usage
# =============================================================================

#' Example usage of the main pipeline
#' @param data_path Path to data directory
#' @param output_path Path to output directory
run_example_analysis <- function(data_path = "/path/to/your/carcinoma_input",
                                output_path = "output") {
  
  cat("Running example carcinoma scRNA-seq analysis...\n\n")
  
  # Check packages
  if (!check_packages()) {
    stop("Required packages not available. Please install missing packages.")
  }
  
  # Validate input data
  if (!validate_input_data(data_path)) {
    stop("Input data validation failed.")
  }
  
  # Set up configuration
  config <- get_config()
  config$root_directory <- data_path
  config$output_dir <- output_path
  
  # Run pipeline
  results <- main_pipeline(config)
  
  cat("\nAnalysis completed successfully!\n")
  cat("Check the output directory for results:", output_path, "\n")
  
  return(results)
}

# =============================================================================
# Command Line Interface
# =============================================================================

#' Parse command line arguments
#' @return List of arguments
parse_arguments <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  
  if (length(args) == 0) {
    cat("Usage: Rscript 05_main_analysis_pipeline.R <data_path> [output_path]\n")
    cat("  data_path: Path to directory containing .h5 files\n")
    cat("  output_path: Path to output directory (default: output)\n")
    stop("Please provide required arguments.")
  }
  
  data_path <- args[1]
  output_path <- ifelse(length(args) > 1, args[2], "output")
  
  return(list(data_path = data_path, output_path = output_path))
}

# =============================================================================
# Main Execution
# =============================================================================

# Check if running from command line
if (!interactive()) {
  args <- parse_arguments()
  results <- run_example_analysis(args$data_path, args$output_path)
} else {
  cat("Interactive mode: Use run_example_analysis() to run the pipeline\n")
  cat("Example:\n")
  cat("  results <- run_example_analysis('/path/to/data', 'output')\n")
}

# =============================================================================
# Documentation
# =============================================================================

#' Print help information
print_help <- function() {
  cat("CARCINOMA scRNA-seq ANALYSIS PIPELINE\n")
  cat("=====================================\n\n")
  
  cat("This pipeline performs comprehensive analysis of carcinoma scRNA-seq data:\n\n")
  
  cat("1. Data Preprocessing (01_data_import_and_preprocessing.R)\n")
  cat("   - Import and quality control of h5 files\n")
  cat("   - Data integration and batch correction\n")
  cat("   - Dimensionality reduction and clustering\n\n")
  
  cat("2. Differential Expression Analysis (02_differential_expression_analysis.R)\n")
  cat("   - Find cluster markers\n")
  cat("   - Enrichment analysis\n")
  cat("   - Cell type annotation\n\n")
  
  cat("3. Gene Expression Analysis (03_gene_expression_analysis.R)\n")
  cat("   - S100A10 and SERPINE1 expression analysis\n")
  cat("   - Cell type distribution analysis\n")
  cat("   - Correlation analysis\n\n")
  
  cat("4. Fibroblast Subpopulation Analysis (04_fibroblast_subpopulation_analysis.R)\n")
  cat("   - Fibroblast subpopulation identification\n")
  cat("   - CAF gene analysis\n")
  cat("   - Trajectory analysis\n")
  cat("   - Cell-cell communication analysis\n\n")
  
  cat("USAGE:\n")
  cat("  Rscript 05_main_analysis_pipeline.R <data_path> [output_path]\n\n")
  
  cat("REQUIRED PACKAGES:\n")
  cat("  Seurat, ggplot2, dplyr, openxlsx, enrichR, patchwork, gridExtra,\n")
  cat("  grid, writexl, monocle, NMF, ggalluvial, CellChat, rhdf5\n\n")
  
  cat("OUTPUT:\n")
  cat("  - Processed Seurat objects (.rds files)\n")
  cat("  - Analysis plots (.jpg, .pdf files)\n")
  cat("  - Results tables (.csv, .xlsx files)\n")
  cat("  - Summary report (analysis_summary.txt)\n")
}
