# =============================================================================
# Script: 02_differential_expression_analysis.R
# Purpose: Differential expression analysis and enrichment analysis
# Author: Jonny Ong
# Date: 2024
# =============================================================================

# Load required libraries
library(Seurat)
library(dplyr)
library(openxlsx)
library(enrichR)
library(ggplot2)
library(cowplot)

# Set random seed for reproducibility
set.seed(42)

# =============================================================================
# Differential Expression Analysis
# =============================================================================

#' Find differentially expressed genes for all clusters
#' @param seurat_obj Seurat object
#' @param output_dir Directory to save results
#' @return List of marker genes for each cluster
find_cluster_markers <- function(seurat_obj, output_dir = "output") {
  
  cat("Finding differentially expressed genes for all clusters...\n")
  
  # Ensure we're using RNA assay
  DefaultAssay(seurat_obj) <- "RNA"
  
  # Find all markers
  clus.markers <- FindAllMarkers(seurat_obj, 
                                only.pos = TRUE, 
                                logfc.threshold = 0.1, 
                                min.pct = 0.1)
  
  # Organize markers by cluster
  each.markers <- list()
  for (i in 0:(length(levels(seurat_obj$seurat_clusters))-1)) {
    each <- clus.markers[clus.markers$cluster == i & clus.markers$p_val_adj < 0.05, ]
    each.markers <- c(each.markers, list(each))
  }
  
  # Remove the first blank element
  each.markers <- each.markers[-1]
  
  # Save results to Excel file
  wb <- createWorkbook()
  cluster_names <- paste("clus_", 0:(length(each.markers)-1), sep = "")
  
  for (i in 1:length(each.markers)) {
    addWorksheet(wb, sheetName = cluster_names[i])
    writeData(wb, sheet = i, x = each.markers[[i]])
  }
  
  saveWorkbook(wb, file.path(output_dir, "cluster_markers.xlsx"))
  
  cat("DEG analysis completed. Results saved to cluster_markers.xlsx\n")
  
  return(each.markers)
}

# =============================================================================
# Enrichment Analysis
# =============================================================================

#' Perform enrichment analysis on differentially expressed genes
#' @param each.markers List of marker genes for each cluster
#' @param output_dir Directory to save results
#' @return Data frame with top enriched terms
perform_enrichment_analysis <- function(each.markers, output_dir = "output") {
  
  cat("Performing enrichment analysis...\n")
  
  # Set up Enrichr
  setEnrichrSite("Enrichr")
  dbs <- c("WikiPathways_2019_Human", 
           "KEGG_2021_Human", 
           "GO_Biological_Process_2021",
           "PanglaoDB_Augmented_2021")
  
  # Initialize results data frame
  top_terms <- data.frame(matrix(nrow = 0, ncol = 5))
  colnames(top_terms) <- c("clus", dbs)
  row_count <- 0
  
  # Process each cluster
  for (i in 0:(length(each.markers) - 1)) {
    
    # Get markers for current cluster
    tmp.markers <- each.markers[[i + 1]]
    if (nrow(tmp.markers) == 0) {
      next
    }
    
    # Initialize term row
    term_row <- c("", "", "", "")
    
    # Perform enrichment analysis
    tmp.enriched <- enrichr(rownames(tmp.markers[which(tmp.markers$p_val_adj < 0.05), ]), dbs)
    
    # Create plots for each database
    plot.list <- list()
    for (j in 1:length(dbs)) {
      if (nrow(tmp.enriched[[j]][which(tmp.enriched[[j]]$P.value < 0.05), ]) == 0) {
        next
      }
      plot.list[[j]] <- plotEnrich(tmp.enriched[[j]][which(tmp.enriched[[j]]$P.value < 0.05), ], 
                                  showTerms = 10, 
                                  numChar = 40, 
                                  y = "Count", 
                                  orderBy = "P.value") + 
        ggtitle(dbs[j])
    }
    
    if (length(plot.list) != 0) {
      # Add terms to results
      for (k in 1:length(tmp.enriched)) {
        term_row[k + 1] <- paste(as.character(tmp.enriched[[k]]$Term[1:10]), collapse = "; ")
      }
      term_row[1] <- paste("clus", as.character(i), sep = "#")
      top_terms[row_count + 1, ] <- term_row
      row_count <- row_count + 1
      
      # Save plot
      plot_filename <- file.path(output_dir, paste0("enrichment_cluster_", i, ".jpg"))
      jpeg(plot_filename, width = 35, height = 5, units = "in", res = 500)
      print(plot_grid(plotlist = plot.list, ncol = 4))
      dev.off()
    }
  }
  
  # Save enrichment results
  write.csv(top_terms, file.path(output_dir, "enrichment_results.csv"))
  
  cat("Enrichment analysis completed.\n")
  
  return(top_terms)
}

# =============================================================================
# Cell Type Annotation
# =============================================================================

#' Define cell type marker genes
#' @return List of cell type marker genes
define_cell_type_markers <- function() {
  
  # Define cell type marker genes
  jo_macro <- c('C1QC', 'C1QA', 'AIF1', 'LYZ') # Macrophage
  jo_t <- c('CD3D', 'CD3G', 'IL32', 'CD2') # T cell
  jo_nk <- c('KLRF1', 'GNLY', 'NKG7', 'KLRD1') # NK cell
  jo_b <- c('MS4A1', 'BANK1', 'CD79A', 'CD79B') # B cell
  jo_plasma <- c('JCHAIN', 'MZB1', 'TNFRSF17', 'SPAG4') # Plasma
  jo_DC <- c('LGALS2', 'FLT3') # Dendritic
  jo_mast <- c('TPSB2', 'CPA3', 'MS4A2', 'HDC') # Mast
  jo_fibro <- c('COL1A2', 'DCN', 'LUM', 'PDGFRB') # Fibroblast
  jo_endo <- c('RAMP5', 'VWF', 'IFI27', 'CLEC14A') # Endothelial
  jo_epi <- c('KRT7', 'SLPI', 'KRT19', 'PIGR') # Epithelial
  jo_neu <- c("S100A9", "S100A8", "MPO", "CXCR2", "FCGR3B", "CEACAM8") # Neutrophils
  
  # Create list of cell type markers
  anno_list <- list(jo_macro, jo_t, jo_nk, jo_b, jo_plasma, jo_DC, 
                   jo_mast, jo_fibro, jo_endo, jo_epi, jo_neu)
  names(anno_list) <- c("Macrophages", "T_cells", "NK_cells", "B_cells", 
                        "Plasma_cells", "Dendritic_cells", "Mast_cells", 
                        "Fibroblasts", "Endothelial_cells", "Epithelial_cells", 
                        "Neutrophils")
  
  return(anno_list)
}

#' Calculate average expression scores for cell types
#' @param seurat_obj Seurat object
#' @param anno_list List of cell type marker genes
#' @return Seurat object with cell type scores
calculate_cell_type_scores <- function(seurat_obj, anno_list) {
  
  cat("Calculating cell type expression scores...\n")
  
  for(i in 1:length(anno_list)) {
    if(sum(anno_list[[i]] %in% rownames(seurat_obj)) <= 1) {
      next
    }
    seurat_obj <- AddModuleScore(
      object = seurat_obj, 
      features = list(anno_list[[i]]), 
      name = paste("Average", names(anno_list)[i], sep = "_"), 
      ctrl = length(anno_list[[i]])
    )
  }
  
  return(seurat_obj)
}

#' Create cell type annotation table
#' @param seurat_obj Seurat object with cell type scores
#' @param anno_list List of cell type marker genes
#' @param output_dir Directory to save results
#' @return List of annotation tables
create_annotation_tables <- function(seurat_obj, anno_list, output_dir = "output") {
  
  cat("Creating cell type annotation tables...\n")
  
  ave_names <- paste("Average_", names(anno_list), "1", sep = "")
  
  # Standardization function
  standardize <- function(x) {
    z <- (x - mean(x)) / sd(x)
    return(z)
  }
  
  # Calculate average expression across clusters
  ave_ex_cal_2 <- function(seurat) {
    output <- data.frame(matrix(nrow = length(levels(seurat$seurat_clusters)), 
                               ncol = length(ave_names)))
    for(i in 1:nrow(output)) {
      tmp_df <- seurat@meta.data[seurat$seurat_clusters == (i-1), ]
      output[i, ] <- as.numeric(colMeans(tmp_df[, colnames(tmp_df) %in% ave_names]))
    }
    output <- as.data.frame(apply(t(output), 2, standardize))
    rownames(output) <- names(anno_list)
    return(output)
  }
  
  # Calculate absolute expression
  ave_ex_cal_abs <- function(seurat) {
    output <- data.frame(matrix(nrow = length(levels(seurat$seurat_clusters)), 
                               ncol = length(ave_names)))
    for(i in 1:nrow(output)) {
      tmp_df <- seurat@meta.data[seurat$seurat_clusters == (i-1), ]
      output[i, ] <- as.numeric(colMeans(tmp_df[, colnames(tmp_df) %in% ave_names]))
    }
    output <- as.data.frame(t(output))
    rownames(output) <- names(anno_list)
    return(output)
  }
  
  # Calculate percentage of cells expressing markers
  per_ex_cal <- function(seurat) {
    output <- data.frame(matrix(nrow = length(levels(seurat$seurat_clusters)), 
                               ncol = length(ave_names)))
    for(i in 1:nrow(output)) {
      tmp_df <- as.data.frame(seurat@assays$RNA@data[, seurat$seurat_clusters == (i-1)])
      for(j in 1:ncol(output)) {
        tmp_anno_list <- anno_list[[j]][anno_list[[j]] %in% rownames(tmp_df)]
        output[i, j] <- sum(colSums(tmp_df[tmp_anno_list, ]) != 0) / ncol(tmp_df)
      }
    }
    output <- as.data.frame(t(output))
    rownames(output) <- names(anno_list)
    return(output)
  }
  
  # Generate tables
  tb1 <- ave_ex_cal_2(seurat_obj)  # Scaled across clusters
  tb2 <- ave_ex_cal_abs(seurat_obj)  # Absolute expression
  tb3 <- per_ex_cal(seurat_obj)  # Percentage expression
  
  # Save tables
  write.csv(tb1, file.path(output_dir, "celltype_feature_expression.csv"))
  write.csv(tb2, file.path(output_dir, "celltype_annotation.csv"))
  write.csv(tb3, file.path(output_dir, "percent_cells_expressed.csv"))
  
  return(list(scaled = tb1, absolute = tb2, percentage = tb3))
}

# =============================================================================
# Cell Type Assignment
# =============================================================================

#' Assign cell types based on expression scores
#' @param seurat_obj Seurat object with cell type scores
#' @return Seurat object with cell type annotations
assign_cell_types <- function(seurat_obj) {
  
  cat("Assigning cell types to clusters...\n")
  
  # Define cell types for each cluster (based on manual annotation)
  cell_type <- c(
    "T_cells", "T_cells", "Macrophages", "T_cells", "T_cells", "T_cells",
    "Fibroblasts", "NK_cells", "NK_cells", "Neutrophils", "Epithelial_cells",
    "B_cells", "Neutrophils", "Endothelial_cells", "Dendritic_cells",
    "T_cells", "Plasma_cells", "Fibroblasts", "Mast_cells", "Endothelial_cells"
  )
  
  names(cell_type) <- levels(seurat_obj$seurat_clusters)
  
  # Assign cell types
  CellType <- seurat_obj$seurat_clusters
  tmp <- as.character(CellType)
  tmp <- as.integer(tmp)
  tmp2 <- tmp
  
  for(i in 1:length(tmp)) {
    tmp[i] <- cell_type[(tmp2[i] + 1)]
  }
  
  seurat_obj@meta.data$CellType <- tmp
  
  return(seurat_obj)
}

# =============================================================================
# Visualization Functions
# =============================================================================

#' Create cell type dot plot
#' @param seurat_obj Seurat object
#' @param anno_list List of cell type marker genes
#' @param output_dir Directory to save results
create_cell_type_dotplot <- function(seurat_obj, anno_list, output_dir = "output") {
  
  cat("Creating cell type dot plot...\n")
  
  # Get unique cell type genes
  limited_type_gene <- unique(unlist(anno_list))
  
  # Create dot plot
  p_dot <- DotPlot(seurat_obj, group.by = "seurat_clusters", 
                   features = limited_type_gene) + 
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    scale_color_gradient2(low = "blue", mid = "whitesmoke", high = "red", midpoint = 0)
  
  # Save plot
  ggsave(file.path(output_dir, "cell_type_dotplot_cluster.jpg"), 
         p_dot, width = 10, height = 6, dpi = 500)
  
  return(p_dot)
}

#' Create UMAP with cell type annotations
#' @param seurat_obj Seurat object
#' @param output_dir Directory to save results
create_cell_type_umap <- function(seurat_obj, output_dir = "output") {
  
  cat("Creating cell type UMAP...\n")
  
  # Define colors for cell types
  celltype_color <- c("#A6CEE3", "#1F78B4", "#B2DF8A", "#33A02C", "#FB9A99", 
                      "#E31A1C", "#FDBF6F", "#FF7F00", "#CAB2D6", "#6A3D9A", "#666666")
  names(celltype_color) <- c("Macrophages", "T_cells", "NK_cells", "B_cells", 
                             "Plasma_cells", "Dendritic_cells", "Mast_cells", 
                             "Fibroblasts", "Endothelial_cells", "Epithelial_cells", 
                             "Neutrophils")
  
  # Create UMAP plot
  p <- DimPlot(seurat_obj, reduction = "umap", label = TRUE, 
               group.by = "CellType", label.size = 0) + 
    scale_color_manual(values = celltype_color)
  
  # Save plot
  ggsave(file.path(output_dir, "cell_type_umap_carcinoma.pdf"), 
         p, width = 8, height = 5, dpi = 1000)
  
  return(p)
}

# =============================================================================
# Main Execution Function
# =============================================================================

#' Main function to run complete differential expression analysis
#' @param seurat_obj Seurat object
#' @param output_dir Directory to save results
#' @return Processed Seurat object with annotations
main_deg_analysis <- function(seurat_obj, output_dir = "output") {
  
  cat("Starting differential expression analysis pipeline...\n")
  
  # Create output directory if it doesn't exist
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }
  
  # Find cluster markers
  each.markers <- find_cluster_markers(seurat_obj, output_dir)
  
  # Perform enrichment analysis
  enrichment_results <- perform_enrichment_analysis(each.markers, output_dir)
  
  # Define cell type markers
  anno_list <- define_cell_type_markers()
  
  # Calculate cell type scores
  seurat_obj <- calculate_cell_type_scores(seurat_obj, anno_list)
  
  # Create annotation tables
  annotation_tables <- create_annotation_tables(seurat_obj, anno_list, output_dir)
  
  # Assign cell types
  seurat_obj <- assign_cell_types(seurat_obj)
  
  # Create visualizations
  create_cell_type_dotplot(seurat_obj, anno_list, output_dir)
  create_cell_type_umap(seurat_obj, output_dir)
  
  # Save annotated data
  saveRDS(seurat_obj, file.path(output_dir, "carcinoma_annotated_data.rds"))
  
  cat("Differential expression analysis completed successfully!\n")
  
  return(seurat_obj)
}

# =============================================================================
# Example Usage (commented out)
# =============================================================================

# Uncomment and modify the path below to run the pipeline
# data.combined <- readRDS("output/carcinoma_processed_data.rds")
# annotated_data <- main_deg_analysis(data.combined)
