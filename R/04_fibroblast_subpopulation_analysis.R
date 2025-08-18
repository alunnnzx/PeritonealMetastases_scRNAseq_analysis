# =============================================================================
# Script: 04_fibroblast_subpopulation_analysis.R
# Purpose: Analysis of fibroblast subpopulations and their gene expression patterns
# Author: Jonny Ong
# Date: 2024
# =============================================================================

# Load required libraries
library(Seurat)
library(ggplot2)
library(dplyr)
library(enrichR)
library(writexl)
library(monocle)
library(NMF)
library(ggalluvial)
library(RColorBrewer)
library(ggrepel)
library(scales)

# Set random seed for reproducibility
set.seed(42)

# =============================================================================
# Enhanced CAF Subpopulation Analysis
# =============================================================================

#' Extract and analyze fibroblast cells with enhanced CAF subpopulation analysis
#' @param seurat_obj Seurat object
#' @param output_dir Directory to save results
#' @return Seurat object with fibroblast subpopulations
analyze_fibroblast_subpopulations <- function(seurat_obj, output_dir = "output") {
  
  cat("Extracting and analyzing fibroblast cells with enhanced CAF analysis...\n")
  
  # Extract fibroblast cells
  sample.fibro <- subset(seurat_obj, subset = CellType == "Fibroblasts")
  
  # Run standard workflow for fibroblast analysis
  sample.fibro <- FindVariableFeatures(sample.fibro)
  sample.fibro <- ScaleData(sample.fibro, verbose = FALSE)
  sample.fibro <- RunPCA(sample.fibro, npcs = 20, verbose = FALSE)
  sample.fibro <- RunUMAP(sample.fibro, reduction = "pca", 
                         dims = 1:20, verbose = FALSE, seed.use = 42)
  sample.fibro <- FindNeighbors(sample.fibro, reduction = "pca", 
                               dims = 1:20, verbose = FALSE)
  sample.fibro <- FindClusters(sample.fibro, resolution = 0.2, 
                              verbose = FALSE, random.seed = 42)
  
  # Create UMAP plot
  p1 <- DimPlot(sample.fibro, reduction = "umap", group.by = "seurat_clusters", pt.size = 0.1)
  ggsave(file.path(output_dir, "fibro_umap_cluster.jpg"), 
         p1, width = 8, height = 6, dpi = 500)
  
  # Set default assay
  DefaultAssay(sample.fibro) <- "RNA"
  
  return(sample.fibro)
}

#' Define CAF marker genes and perform enhanced subpopulation analysis
#' @param sample.fibro Fibroblast Seurat object
#' @param output_dir Directory to save results
#' @return Seurat object with CAF subpopulation annotations
assign_caf_subpopulations <- function(sample.fibro, output_dir = "output") {
  
  cat("Assigning CAF subpopulations using enhanced marker analysis...\n")
  
  # Define CAF marker genes
  iCAF_genes <- c("CXCL12", "CXCL14", "IL6", "PDPN", "PPARG")
  myCAF_genes <- c("ACTA2", "FAP", "TAGLN", "MYL9", "CNN1")
  csCAF_genes <- c("COL1A1", "COL3A1", "DCN", "LUM", "ASPN")
  apCAF_genes <- c("HLA-DRA", "HLA-DRB1", "CD74", "CIITA", "CD83")
  
  # Combined CAF marker list
  all_CAF_genes <- list(iCAF_genes, myCAF_genes, csCAF_genes, apCAF_genes)
  names(all_CAF_genes) <- c("iCAF", "myCAF", "csCAF", "apCAF")
  
  # Create dot plot for CAF markers
  limited_type_gene <- unique(unlist(all_CAF_genes))
  p_dot <- DotPlot(sample.fibro, group.by = "seurat_clusters", features = limited_type_gene) + 
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    scale_color_gradient2(low = muted("blue"), mid = "whitesmoke", high = muted("red"), midpoint = 0)
  
  ggsave(file.path(output_dir, "cell_type_dotplot_cluster_CAF.jpg"), 
         p_dot, width = 10, height = 6, dpi = 500)
  
  # Calculate module scores for each CAF type
  sample.fibro.ave <- sample.fibro
  for(i in 1:length(all_CAF_genes)) {
    if(sum(all_CAF_genes[[i]] %in% rownames(sample.fibro.ave)) <= 1) {
      next
    }
    sample.fibro.ave <- AddModuleScore(object = sample.fibro.ave, 
                                      features = list(all_CAF_genes[[i]]), 
                                      name = paste("Average", names(all_CAF_genes)[i], sep = "_"), 
                                      ctrl = length(all_CAF_genes[[i]]))
  }
  
  ave_names <- paste("Average_", names(all_CAF_genes), "1", sep = "")
  
  # Calculate expression statistics
  cat("Calculating expression statistics...\n")
  
  # Standardization function
  standardize <- function(x) {
    z <- (x - mean(x)) / sd(x)
    return(z)
  }
  
  # Function to calculate average expression across clusters
  ave_ex_cal <- function(seurat) {
    output <- data.frame(matrix(nrow = length(levels(seurat$seurat_clusters)), ncol = length(ave_names)))
    for(i in 1:nrow(output)) {
      tmp_df <- seurat@meta.data[seurat$seurat_clusters == (i-1), ]
      output[i, ] <- as.numeric(colMeans(tmp_df[, colnames(tmp_df) %in% ave_names]))
    }
    output <- as.data.frame(apply(output, 2, standardize))
    colnames(output) <- names(all_CAF_genes)
    return(output)
  }
  
  # Function to calculate average expression scaled across clusters
  ave_ex_cal_2 <- function(seurat) {
    output <- data.frame(matrix(nrow = length(levels(seurat$seurat_clusters)), ncol = length(ave_names)))
    for(i in 1:nrow(output)) {
      tmp_df <- seurat@meta.data[seurat$seurat_clusters == (i-1), ]
      output[i, ] <- as.numeric(colMeans(tmp_df[, colnames(tmp_df) %in% ave_names]))
    }
    output <- as.data.frame(apply(t(output), 2, standardize))
    rownames(output) <- names(all_CAF_genes)
    return(output)
  }
  
  # Function to calculate percentage of cells expressing genes
  per_ex_cal <- function(seurat) {
    output <- data.frame(matrix(nrow = length(levels(seurat$seurat_clusters)), ncol = length(ave_names)))
    for(i in 1:nrow(output)) {
      tmp_df <- as.data.frame(seurat@assays$RNA@data[, seurat$seurat_clusters == (i-1)])
      for(j in 1:ncol(output)) {
        tmp_all_CAF_genes <- all_CAF_genes[[j]][all_CAF_genes[[j]] %in% rownames(tmp_df)]
        output[i, j] <- sum(colSums(tmp_df[tmp_all_CAF_genes, ]) != 0) / ncol(tmp_df)
      }
    }
    output <- as.data.frame(t(output))
    rownames(output) <- names(all_CAF_genes)
    return(output)
  }
  
  # Calculate statistics
  tb1 <- ave_ex_cal(sample.fibro.ave)  # Scale across each cell-type
  tb2 <- ave_ex_cal_2(sample.fibro.ave)  # Scale across each cluster
  tb3 <- per_ex_cal(sample.fibro.ave)  # Percentage of cells expressed
  
  # Save annotation tables
  write.csv(tb2, file.path(output_dir, "CAF_celltype_annotation_tb.csv"))
  write.csv(tb1, file.path(output_dir, "CAF_celltype_feature_expression_tb.csv"))
  write.csv(tb3, file.path(output_dir, "CAF_percent_of_cell_expressed_tb.csv"))
  
  # Assign cell types based on cluster analysis
  cell_type <- c(
    "apCAF", "csCAF", "General_Fibroblasts", "csCAF", "apCAF",
    "General_Fibroblasts", "General_Fibroblasts", "apCAF", "myCAF", "General_Fibroblasts"
  )
  names(cell_type) <- levels(sample.fibro.ave)
  
  CellType <- sample.fibro.ave$seurat_clusters
  tmp <- as.character(CellType)
  tmp <- as.integer(tmp)
  tmp2 <- tmp
  for(i in 1:length(tmp)) {
    tmp[i] <- cell_type[(tmp2[i] + 1)]
  }
  sample.fibro.ave@meta.data$Subpopulation <- tmp
  
  # Create color scheme
  celltype_color <- brewer.pal(8, "Dark2")[1:length(unique(cell_type))]
  names(celltype_color) <- unique(cell_type)
  
  # Create UMAP with subpopulations
  p_umap <- DimPlot(sample.fibro.ave, reduction = "umap", label = TRUE, 
                    group.by = "Subpopulation", label.size = 0) + 
    scale_color_manual(values = celltype_color)
  
  ggsave(file.path(output_dir, "cell_type_umap_CAF.jpg"), 
         p_umap, width = 8, height = 5, dpi = 1000)
  ggsave(file.path(output_dir, "cell_type_umap_CAF.pdf"), 
         p_umap, width = 8, height = 5, dpi = 1000)
  
  # Create dot plot by subpopulation
  limited_type_gene <- unique(unlist(list(apCAF_genes, csCAF_genes, myCAF_genes)))
  p_dot_sub <- DotPlot(sample.fibro.ave, features = limited_type_gene, group.by = "Subpopulation") + 
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    scale_color_gradient2(low = muted("blue"), mid = "whitesmoke", high = muted("red"), midpoint = 0)
  
  ggsave(file.path(output_dir, "cell_type_dotplot_CAF.jpg"), 
         p_dot_sub, width = 11.5, height = 4.5, dpi = 500)
  ggsave(file.path(output_dir, "cell_type_dotplot_CAF.pdf"), 
         p_dot_sub, width = 11.5, height = 4.5, dpi = 1000)
  
  return(list(sample.fibro.ave = sample.fibro.ave, celltype_color = celltype_color))
}

# =============================================================================
# Enhanced Gene Expression Analysis
# =============================================================================

#' Perform enhanced gene expression analysis for SERPINE1 and S100A10
#' @param sample.fibro.ave Fibroblast Seurat object with subpopulations
#' @param celltype_color Color scheme for cell types
#' @param output_dir Directory to save results
#' @return Gene expression analysis results
analyze_gene_expression_enhanced <- function(sample.fibro.ave, celltype_color, output_dir = "output") {
  
  cat("Performing enhanced gene expression analysis...\n")
  
  # Create violin plots for S100A10
  p_s100a10 <- VlnPlot(subset(sample.fibro.ave, subset = S100A10 > 0), 
                       features = "S100A10", sort = "decreasing", 
                       group.by = "Subpopulation", pt.size = 0) + 
    scale_fill_manual(values = celltype_color)
  
  ggsave(file.path(output_dir, "ridgeplot_S100A10_CAF.jpg"), 
         p_s100a10, width = 8, height = 5, dpi = 500)
  
  # Create violin plots for SERPINE1
  p_serpine1 <- VlnPlot(subset(sample.fibro.ave, subset = SERPINE1 > 0), 
                        features = "SERPINE1", sort = "decreasing", 
                        group.by = "Subpopulation", pt.size = 0) + 
    scale_fill_manual(values = celltype_color)
  
  ggsave(file.path(output_dir, "ridgeplot_SERPINE1_CAF.jpg"), 
         p_serpine1, width = 8, height = 5, dpi = 500)
  
  # Create enhanced violin plots with box plots
  create_enhanced_violin_plot(sample.fibro.ave, "S100A10", celltype_color, output_dir)
  create_enhanced_violin_plot(sample.fibro.ave, "SERPINE1", celltype_color, output_dir)
  
  return(list(s100a10_plot = p_s100a10, serpine1_plot = p_serpine1))
}

#' Create enhanced violin plots with box plots
#' @param seurat_obj Seurat object
#' @param gene Gene name
#' @param celltype_color Color scheme
#' @param output_dir Output directory
create_enhanced_violin_plot <- function(seurat_obj, gene, celltype_color, output_dir) {
  
  # Extract data from the Seurat object
  plot_data <- subset(seurat_obj, subset = !!sym(gene) > 0) %>%
    FetchData(vars = c(gene, "Subpopulation")) %>%
    mutate(Subpopulation = factor(Subpopulation, 
                                 levels = names(sort(tapply(!!sym(gene), Subpopulation, median), 
                                                   decreasing = TRUE))))
  
  # Create the plot
  p <- ggplot(plot_data, aes(x = Subpopulation, y = !!sym(gene), fill = Subpopulation)) +
    geom_violin(trim = FALSE, scale = "width", alpha = 1) +
    geom_boxplot(width = 0.1, fill = "white", color = "black", outlier.shape = NA) +
    scale_fill_manual(values = celltype_color) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.1))) +
    theme_minimal(base_size = 12) +
    theme(
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      panel.grid.major.x = element_blank(),
      panel.border = element_rect(fill = NA, color = "black", size = 0.5),
      legend.position = "right",
      legend.title = element_text(face = "bold"),
      legend.text = element_text(size = 8),
      legend.key.size = unit(0.8, "lines"),
      plot.margin = margin(t = 20, r = 20, b = 20, l = 20, unit = "pt")
    ) +
    labs(x = NULL, y = "Expression Level", fill = "Cell Type") +
    coord_cartesian(clip = "off") +
    guides(fill = guide_legend(ncol = 1, byrow = TRUE))
  
  # Save the plot
  filename <- paste0("CAF_", gene, "_expression_violin_box_plot_1000.pdf")
  ggsave(file.path(output_dir, filename), plot = p, width = 6.5, height = 8, dpi = 1000)
  
  return(p)
}

# =============================================================================
# Correlation Analysis
# =============================================================================

#' Perform correlation analysis between S100A10 and SERPINE1
#' @param sample.fibro.ave Fibroblast Seurat object
#' @param celltype_color Color scheme
#' @param output_dir Directory to save results
#' @return Correlation analysis results
analyze_gene_correlation <- function(sample.fibro.ave, celltype_color, output_dir = "output") {
  
  cat("Performing correlation analysis between S100A10 and SERPINE1...\n")
  
  # Subset cells expressing both genes
  sample.subset <- subset(sample.fibro.ave, subset = S100A10 > 0 & SERPINE1 > 0)
  sample.subset.tb <- as.data.frame(sample.subset@assays$RNA@data[c("S100A10", "SERPINE1"), ])
  
  # Prepare data for plotting
  plot_data <- as.data.frame(t(sample.subset.tb))
  colnames(plot_data) <- c("S100A10", "SERPINE1")
  
  # Calculate correlation
  cor_coef <- cor(plot_data$S100A10, plot_data$SERPINE1)
  cat("Correlation coefficient:", round(cor_coef, 3), "\n")
  
  # Perform correlation test
  cor_test_result <- cor.test(plot_data$S100A10, plot_data$SERPINE1)
  cat("P-value:", format.pval(cor_test_result$p.value, digits = 3), "\n")
  
  # Calculate ratio and cutoffs
  plot_data$ratio <- plot_data$S100A10 / plot_data$SERPINE1
  
  # Function to calculate cutoffs based on percentiles
  calculate_cutoffs <- function(data, lower_percentile, upper_percentile) {
    lower_cutoff <- quantile(data, lower_percentile, na.rm = TRUE)
    upper_cutoff <- quantile(data, upper_percentile, na.rm = TRUE)
    return(list(lower = lower_cutoff, upper = upper_cutoff))
  }
  
  # Calculate cutoffs using 25th and 75th percentiles for the ratio
  ratio_cutoffs <- calculate_cutoffs(plot_data$ratio, 0.25, 0.75)
  
  # Assign groups based on ratio
  plot_data$group <- case_when(
    plot_data$ratio > ratio_cutoffs$upper ~ "S100A10 enriched",
    plot_data$ratio < ratio_cutoffs$lower ~ "SERPINE1 enriched",
    TRUE ~ "Other"
  )
  
  # Add subpopulation information
  plot_data$Subpopulation <- unlist(sample.fibro.ave$Subpopulation)[rownames(plot_data)]
  
  # Create correlation plots
  # Plot 1: Grouped by expression ratio
  p1 <- ggplot(plot_data, aes(x = S100A10, y = SERPINE1)) +
    geom_point(aes(color = group), alpha = 0.7) +
    geom_smooth(method = "lm", color = "black", se = FALSE, linetype = "dashed") +
    scale_color_manual(values = c("S100A10 enriched" = "blue", 
                                 "SERPINE1 enriched" = "red", "Other" = "gray")) +
    theme_minimal() +
    labs(title = "S100A10 vs SERPINE1 Expression",
         x = "S100A10 Expression", 
         y = "SERPINE1 Expression",
         color = "Group") +
    theme(plot.title = element_text(hjust = 0.5),
          legend.position = "bottom")
  
  # Plot 2: Grouped by subpopulation
  p2 <- ggplot(plot_data, aes(x = S100A10, y = SERPINE1)) +
    geom_point(aes(color = Subpopulation), alpha = 0.7) +
    geom_smooth(method = "lm", color = "black", se = FALSE, linetype = "dashed") +
    scale_color_manual(values = celltype_color) +
    theme_minimal() +
    labs(title = "S100A10 vs SERPINE1 Expression by Subpopulation",
         x = "S100A10 Expression", 
         y = "SERPINE1 Expression",
         color = "Subpopulation") +
    theme(plot.title = element_text(hjust = 0.5),
          legend.position = "bottom")
  
  # Save plots
  ggsave(file.path(output_dir, "CAF_correlationPlot_annotated_Fibroblasts1.pdf"), 
         plot = p1, width = 8, height = 6, dpi = 1000)
  ggsave(file.path(output_dir, "CAF_correlationPlot_annotated_Fibroblasts2.pdf"), 
         plot = p2, width = 8, height = 6, dpi = 1000)
  
  # Create ratio distribution plot
  plot_data$PAI1_ratio <- plot_data$SERPINE1 / plot_data$S100A10
  p3 <- ggplot(plot_data, aes(x = reorder(Subpopulation, PAI1_ratio, decreasing = TRUE), 
                              y = PAI1_ratio, fill = Subpopulation)) +
    geom_boxplot() +
    labs(x = "Subpopulation", y = "SERPINE1/S100A10 Ratio", fill = "Cell Type") +
    scale_fill_manual(values = celltype_color) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))
  
  ggsave(file.path(output_dir, "CAF_ratio_distribution_Fibroblasts.pdf"), 
         plot = p3, width = 8, height = 6, dpi = 1000)
  
  # Save correlation data
  write.csv(plot_data, file.path(output_dir, "correlation_analysis_data.csv"))
  
  return(list(
    correlation_coefficient = cor_coef,
    p_value = cor_test_result$p.value,
    plot_data = plot_data,
    plots = list(grouped = p1, subpopulation = p2, ratio = p3)
  ))
}

# =============================================================================
# Differential Expression Analysis (Enhanced)
# =============================================================================

#' Perform differential expression analysis on CAF subpopulations
#' @param sample.fibro.ave Fibroblast Seurat object with subpopulations
#' @param output_dir Directory to save results
#' @return List of DEG results
perform_caf_deg_analysis <- function(sample.fibro.ave, output_dir = "output") {
  
  cat("Performing differential expression analysis on CAF subpopulations...\n")
  
  # Set identity to subpopulations
  Idents(sample.fibro.ave) <- "Subpopulation"
  
  # Find markers for each CAF subtype vs General Fibroblasts
  deg_results <- list()
  
  caf_types <- c("apCAF", "csCAF", "myCAF")
  for(caf_type in caf_types) {
    deg_results[[caf_type]] <- FindMarkers(sample.fibro.ave, 
                                          ident.1 = caf_type, 
                                          ident.2 = "General_Fibroblasts")
    
    # Save results
    write.csv(deg_results[[caf_type]], 
              file.path(output_dir, paste0("deg_", caf_type, "_vs_General_Fibroblasts.csv")))
  }
  
  # Find markers between CAF subtypes
  deg_results[["apCAF_vs_csCAF"]] <- FindMarkers(sample.fibro.ave, 
                                                ident.1 = "apCAF", 
                                                ident.2 = "csCAF")
  deg_results[["apCAF_vs_myCAF"]] <- FindMarkers(sample.fibro.ave, 
                                                ident.1 = "apCAF", 
                                                ident.2 = "myCAF")
  deg_results[["csCAF_vs_myCAF"]] <- FindMarkers(sample.fibro.ave, 
                                                ident.1 = "csCAF", 
                                                ident.2 = "myCAF")
  
  # Save comparison results
  write.csv(deg_results[["apCAF_vs_csCAF"]], 
            file.path(output_dir, "deg_apCAF_vs_csCAF.csv"))
  write.csv(deg_results[["apCAF_vs_myCAF"]], 
            file.path(output_dir, "deg_apCAF_vs_myCAF.csv"))
  write.csv(deg_results[["csCAF_vs_myCAF"]], 
            file.path(output_dir, "deg_csCAF_vs_myCAF.csv"))
  
  return(deg_results)
}

# =============================================================================
# Enhanced Enrichment Analysis
# =============================================================================

#' Perform enhanced enrichment analysis on CAF DEGs
#' @param deg_results List of DEG results
#' @param output_dir Directory to save results
#' @return List of enrichment results
perform_caf_enrichment_analysis <- function(deg_results, output_dir = "output") {
  
  cat("Performing enhanced enrichment analysis on CAF DEGs...\n")
  
  # Set up Enrichr
  setEnrichrSite("Enrichr")
  dbs <- c("WikiPathways_2019_Human", "KEGG_2021_Human", 
           "GO_Biological_Process_2021", "PanglaoDB_Augmented_2021")
  
  enrichment_results <- list()
  
  # Analyze each CAF type vs General Fibroblasts
  caf_types <- c("apCAF", "csCAF", "myCAF")
  for(caf_type in caf_types) {
    deg_data <- deg_results[[caf_type]]
    
    # Up-regulated genes
    up_genes <- rownames(deg_data[deg_data$avg_log2FC > 0 & deg_data$p_val < 0.05, ])
    if(length(up_genes) > 0) {
      results_up <- enrichr(up_genes, dbs)
      enrichment_results[[paste0(caf_type, "_up")]] <- results_up
      
      # Save results
      write_xlsx(results_up, 
                file.path(output_dir, paste0(caf_type, "_vs_General_Fibroblasts_enrichr_up.xlsx")))
      
      # Create enrichment plots
      if(length(results_up$WikiPathways_2019_Human) > 0) {
        ep <- plotEnrich(results_up$WikiPathways_2019_Human, showTerms = 20, 
                        numChar = 60, y = "Count", orderBy = "P.value", 
                        title = paste0(caf_type, " up-regulated Enrichment"))
        ggsave(file.path(output_dir, paste0(caf_type, "_up_enrichment.jpg")), 
               ep, width = 8, height = 6, dpi = 500)
      }
    }
    
    # Down-regulated genes
    down_genes <- rownames(deg_data[deg_data$avg_log2FC < 0 & deg_data$p_val < 0.05, ])
    if(length(down_genes) > 0) {
      results_down <- enrichr(down_genes, dbs)
      enrichment_results[[paste0(caf_type, "_down")]] <- results_down
      
      # Save results
      write_xlsx(results_down, 
                file.path(output_dir, paste0(caf_type, "_vs_General_Fibroblasts_enrichr_down.xlsx")))
    }
  }
  
  return(enrichment_results)
}

# =============================================================================
# Main Execution Function (Enhanced)
# =============================================================================

#' Main function to run complete enhanced fibroblast subpopulation analysis
#' @param seurat_obj Seurat object
#' @param output_dir Directory to save results
#' @return Analysis results
main_fibroblast_analysis <- function(seurat_obj, output_dir = "output") {
  
  cat("Starting enhanced fibroblast subpopulation analysis pipeline...\n")
  
  # Create output directory if it doesn't exist
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }
  
  # Analyze fibroblast subpopulations
  sample.fibro <- analyze_fibroblast_subpopulations(seurat_obj, output_dir)
  
  # Assign CAF subpopulations
  caf_results <- assign_caf_subpopulations(sample.fibro, output_dir)
  sample.fibro.ave <- caf_results$sample.fibro.ave
  celltype_color <- caf_results$celltype_color
  
  # Perform enhanced gene expression analysis
  gene_expr_results <- analyze_gene_expression_enhanced(sample.fibro.ave, celltype_color, output_dir)
  
  # Perform correlation analysis
  correlation_results <- analyze_gene_correlation(sample.fibro.ave, celltype_color, output_dir)
  
  # Perform differential expression analysis
  deg_results <- perform_caf_deg_analysis(sample.fibro.ave, output_dir)
  
  # Perform enrichment analysis
  enrichment_results <- perform_caf_enrichment_analysis(deg_results, output_dir)
  
  # Save fibroblast data
  saveRDS(sample.fibro.ave, file.path(output_dir, "fibroblast_analyzed_data.rds"))
  
  cat("Enhanced fibroblast subpopulation analysis completed successfully!\n")
  
  return(list(
    fibroblast_data = sample.fibro.ave,
    celltype_color = celltype_color,
    gene_expr_results = gene_expr_results,
    correlation_results = correlation_results,
    deg_results = deg_results,
    enrichment_results = enrichment_results
  ))
}

# =============================================================================
# Example Usage (commented out)
# =============================================================================

# Uncomment and modify the path below to run the pipeline
# annotated_data <- readRDS("output/carcinoma_annotated_data.rds")
# results <- main_fibroblast_analysis(annotated_data)
