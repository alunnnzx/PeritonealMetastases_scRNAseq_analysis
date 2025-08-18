# =============================================================================
# Example Usage Script for Peritoneal Metastases scRNA-seq Analysis
# =============================================================================

# This script demonstrates how to use the analysis pipeline

# Load required libraries
library(Seurat)
library(ggplot2)
library(dplyr)

# Set working directory to the repository root
# setwd("/path/to/PeritonealMetastases_scRNAseq_analysis")

# =============================================================================
# Example 1: Run Complete Pipeline
# =============================================================================

cat("Example 1: Running complete analysis pipeline\n")
cat("==============================================\n")

# Source the main pipeline
source("R/05_main_analysis_pipeline.R")

# Run the complete analysis
# Note: Update the data_path to point to your h5 files
results <- run_example_analysis(
  data_path = "data/raw/",  # Update this path
  output_path = "output/"
)

# View results summary
cat("\nAnalysis completed! Check the output directory for results.\n")

# =============================================================================
# Example 2: Run Individual Steps
# =============================================================================

cat("\nExample 2: Running individual analysis steps\n")
cat("=============================================\n")

# Step 1: Data preprocessing
cat("Step 1: Data preprocessing...\n")
source("R/01_data_import_and_preprocessing.R")
data.combined <- main_preprocessing("data/raw/", "output/")

# Step 2: Differential expression analysis
cat("Step 2: Differential expression analysis...\n")
source("R/02_differential_expression_analysis.R")
annotated_data <- main_deg_analysis(data.combined, "output/")

# Step 3: Gene expression analysis
cat("Step 3: Gene expression analysis...\n")
source("R/03_gene_expression_analysis.R")
gene_results <- main_gene_expression_analysis(annotated_data, "output/")

# Step 4: Fibroblast subpopulation analysis
cat("Step 4: Fibroblast subpopulation analysis...\n")
source("R/04_fibroblast_subpopulation_analysis.R")
fibroblast_results <- main_fibroblast_analysis(annotated_data, "output/")

# =============================================================================
# Example 3: Custom Analysis
# =============================================================================

cat("\nExample 3: Custom analysis with modified parameters\n")
cat("===================================================\n")

# Load preprocessed data
if (file.exists("output/carcinoma_processed_data.rds")) {
  data.combined <- readRDS("output/carcinoma_processed_data.rds")
  
  # Custom analysis: Focus on specific cell types
  cat("Analyzing fibroblast cells only...\n")
  fibroblast_cells <- subset(data.combined, subset = CellType == "Fibroblasts")
  
  # Create custom plot
  p <- DimPlot(fibroblast_cells, reduction = "umap", group.by = "source") +
    ggtitle("Fibroblast Cells by Sample")
  
  # Save plot
  ggsave("output/custom_fibroblast_umap.pdf", p, width = 8, height = 6)
  
  cat("Custom analysis completed!\n")
} else {
  cat("Preprocessed data not found. Please run preprocessing first.\n")
}

# =============================================================================
# Example 4: Load and Explore Results
# =============================================================================

cat("\nExample 4: Loading and exploring results\n")
cat("=========================================\n")

# Load analysis results
if (file.exists("output/complete_analysis_results.rds")) {
  results <- readRDS("output/complete_analysis_results.rds")
  
  # Explore results
  cat("Analysis results loaded successfully!\n")
  
  # Check preprocessing results
  if (!is.null(results$preprocessing)) {
    cat("Preprocessing results:\n")
    cat("  - Number of cells:", ncol(results$preprocessing), "\n")
    cat("  - Number of genes:", nrow(results$preprocessing), "\n")
    cat("  - Number of samples:", length(unique(results$preprocessing$source)), "\n")
  }
  
  # Check DEG analysis results
  if (!is.null(results$deg_analysis)) {
    cat("DEG analysis results:\n")
    cat("  - Number of clusters:", length(levels(results$deg_analysis$seurat_clusters)), "\n")
    cat("  - Cell types identified:", paste(unique(results$deg_analysis$CellType), collapse = ", "), "\n")
  }
  
  # Check gene expression results
  if (!is.null(results$gene_analysis)) {
    cat("Gene expression analysis results:\n")
    if (!is.null(results$gene_analysis$correlation)) {
      cat("  - S100A10 vs SERPINE1 correlation:", 
          round(results$gene_analysis$correlation$correlation_coefficient, 3), "\n")
    }
  }
  
} else {
  cat("Analysis results not found. Please run the analysis first.\n")
}

# =============================================================================
# Example 5: Generate Custom Plots
# =============================================================================

cat("\nExample 5: Generating custom plots\n")
cat("===================================\n")

# Load annotated data
if (file.exists("output/carcinoma_annotated_data.rds")) {
  annotated_data <- readRDS("output/carcinoma_annotated_data.rds")
  
  # Create custom UMAP plot
  p1 <- DimPlot(annotated_data, reduction = "umap", group.by = "CellType", label = TRUE) +
    ggtitle("Cell Types") +
    theme(legend.position = "right")
  
  # Create custom feature plot for S100A10
  p2 <- FeaturePlot(annotated_data, features = "S100A10", pt.size = 0.1) +
    ggtitle("S100A10 Expression") +
    scale_color_gradientn(colours = c('#000B71', '#E4E4E4', '#E40623'))
  
  # Create custom feature plot for SERPINE1
  p3 <- FeaturePlot(annotated_data, features = "SERPINE1", pt.size = 0.1) +
    ggtitle("SERPINE1 Expression") +
    scale_color_gradientn(colours = c('#000B71', '#E4E4E4', '#E40623'))
  
  # Combine plots
  combined_plot <- p1 + p2 + p3 + plot_layout(ncol = 3)
  
  # Save combined plot
  ggsave("output/custom_combined_plot.pdf", combined_plot, width = 15, height = 5)
  
  cat("Custom plots generated successfully!\n")
  
} else {
  cat("Annotated data not found. Please run the analysis first.\n")
}

# =============================================================================
# Example 6: Statistical Analysis
# =============================================================================

cat("\nExample 6: Statistical analysis\n")
cat("================================\n")

# Load fibroblast data
if (file.exists("output/fibroblast_analyzed_data.rds")) {
  fibroblast_data <- readRDS("output/fibroblast_analyzed_data.rds")
  
  # Perform statistical analysis
  cat("Performing statistical analysis on fibroblast subpopulations...\n")
  
  # Calculate expression statistics
  expression_stats <- fibroblast_data@meta.data %>%
    group_by(subpopulation) %>%
    summarise(
      n_cells = n(),
      mean_s100a10 = mean(S100A10, na.rm = TRUE),
      mean_serpine1 = mean(SERPINE1, na.rm = TRUE),
      sd_s100a10 = sd(S100A10, na.rm = TRUE),
      sd_serpine1 = sd(SERPINE1, na.rm = TRUE)
    )
  
  # Print statistics
  cat("Expression statistics by subpopulation:\n")
  print(expression_stats)
  
  # Save statistics
  write.csv(expression_stats, "output/fibroblast_expression_stats.csv", row.names = FALSE)
  
  cat("Statistical analysis completed!\n")
  
} else {
  cat("Fibroblast data not found. Please run fibroblast analysis first.\n")
}

# =============================================================================
# Summary
# =============================================================================

cat("\nExample usage completed!\n")
cat("========================\n")
cat("Check the output directory for generated files.\n")
cat("For more information, see the README.md file.\n")
