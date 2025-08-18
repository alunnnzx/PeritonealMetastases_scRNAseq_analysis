# =============================================================================
# Script: 03_gene_expression_analysis.R
# Purpose: Analysis of specific gene expression patterns (S100A10, SERPINE1)
# Author: Jonny Ong
# Date: 2024
# =============================================================================

# Load required libraries
library(Seurat)
library(ggplot2)
library(dplyr)
library(patchwork)
library(gridExtra)
library(grid)

# Set random seed for reproducibility
set.seed(42)

# =============================================================================
# Gene Expression Visualization Functions
# =============================================================================

#' Create violin plots for gene expression across cell types
#' @param seurat_obj Seurat object
#' @param gene Gene name to plot
#' @param output_dir Directory to save results
#' @param celltypes_to_include Specific cell types to include (optional)
#' @return ggplot object
create_gene_violin_plot <- function(seurat_obj, gene, output_dir = "output", 
                                   celltypes_to_include = NULL) {
  
  cat(paste("Creating violin plot for", gene, "...\n"))
  
  # Define colors for cell types
  celltype_color <- c("#A6CEE3", "#1F78B4", "#B2DF8A", "#33A02C", "#FB9A99", 
                      "#E31A1C", "#FDBF6F", "#FF7F00", "#CAB2D6", "#6A3D9A", "#666666")
  names(celltype_color) <- c("Macrophages", "T_cells", "NK_cells", "B_cells", 
                             "Plasma_cells", "Dendritic_cells", "Mast_cells", 
                             "Fibroblasts", "Endothelial_cells", "Epithelial_cells", 
                             "Neutrophils")
  
  # Filter data if specific cell types are specified
  if (!is.null(celltypes_to_include)) {
    plot_data <- subset(seurat_obj, subset = CellType %in% celltypes_to_include)
  } else {
    plot_data <- seurat_obj
  }
  
  # Extract data for plotting
  plot_data_subset <- subset(plot_data, subset = get(gene) > 0) %>%
    FetchData(vars = c(gene, "CellType")) %>%
    mutate(CellType = factor(CellType, 
                            levels = names(sort(tapply(get(gene), CellType, median), 
                                               decreasing = TRUE))))
  
  # Create the plot
  p <- ggplot(plot_data_subset, aes(x = CellType, y = get(gene), fill = CellType)) +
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
    labs(x = NULL, y = "Expression Level", fill = "Cell Type", title = gene) +
    coord_cartesian(clip = "off")
  
  # Adjust legend
  p <- p + guides(fill = guide_legend(ncol = 1, byrow = TRUE))
  
  # Save plot
  filename <- paste0(gene, "_expression_violin_box_plot.pdf")
  ggsave(file.path(output_dir, filename), plot = p, width = 12, height = 8, dpi = 1000)
  
  return(p)
}

#' Create bubble plots for gene expression across samples
#' @param seurat_obj Seurat object
#' @param gene Gene name to plot
#' @param output_dir Directory to save results
#' @return ggplot object
create_gene_bubble_plot <- function(seurat_obj, gene, output_dir = "output") {
  
  cat(paste("Creating bubble plot for", gene, "across samples...\n"))
  
  # Get all unique cell types
  all_celltypes <- unique(seurat_obj$CellType)
  
  # Function to create a dot plot for a single sample
  create_dotplot <- function(seurat_obj, sample_name, is_last = FALSE) {
    
    # Extract data from Seurat object
    sample_data <- FetchData(seurat_obj, vars = c("CellType", gene))
    
    # Calculate percentage and average expression for each cell type
    sample_data_processed <- sample_data %>%
      dplyr::group_by(CellType) %>%
      dplyr::summarise(
        pct.exp = mean(get(gene) > 0) * 100,
        avg.exp.scaled = mean(get(gene))
      )
    
    # Ensure all cell types are present
    missing_celltypes <- setdiff(all_celltypes, sample_data_processed$CellType)
    if(length(missing_celltypes) > 0) {
      missing_data <- data.frame(
        CellType = missing_celltypes,
        pct.exp = 0,
        avg.exp.scaled = 0
      )
      sample_data_processed <- bind_rows(sample_data_processed, missing_data)
    }
    
    # Order cell types consistently
    sample_data_processed$CellType <- factor(sample_data_processed$CellType, 
                                            levels = all_celltypes)
    
    p <- ggplot(sample_data_processed, aes(x = CellType, y = gene, 
                                          size = pct.exp, color = avg.exp.scaled)) +
      geom_point() +
      scale_size_continuous(range = c(0, 6)) +
      scale_color_gradientn(colours = c('#000B71', '#E4E4E4', '#E40623')) +
      theme_minimal() +
      theme(
        axis.text.y = element_text(hjust = 1),
        panel.grid = element_blank(),
        legend.position = "none",
        plot.margin = margin(5, 10, 5, 10)
      ) +
      labs(x = NULL, y = NULL, title = sample_name)
    
    if (!is_last) {
      p <- p + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
    } else {
      p <- p + theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 12))
    }
    
    return(p)
  }
  
  # Create plots for all samples
  sample_names <- unique(seurat_obj$source)[order(unique(seurat_obj$source))]
  plots <- lapply(seq_along(sample_names), function(i) {
    sample_name <- sample_names[i]
    sample_data <- subset(seurat_obj, subset = source == sample_name)
    create_dotplot(sample_data, sample_name, i == length(sample_names))
  })
  
  # Combine plots
  combined_plot <- wrap_plots(plots, ncol = 1) +
    plot_layout(heights = rep(1, length(plots))) +
    plot_annotation(
      title = paste(gene, "Expression"),
      theme = theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold"))
    )
  
  # Save the plot
  filename <- paste0(gene, "_expression_bubbleplot.pdf")
  ggsave(file.path(output_dir, filename), combined_plot, 
         width = 6, height = 2 * length(plots), limitsize = FALSE, dpi = 1000)
  
  return(combined_plot)
}

#' Create feature plots for gene expression
#' @param seurat_obj Seurat object
#' @param gene Gene name to plot
#' @param output_dir Directory to save results
#' @return List of ggplot objects
create_gene_feature_plots <- function(seurat_obj, gene, output_dir = "output") {
  
  cat(paste("Creating feature plots for", gene, "...\n"))
  
  # Create plots for each sample
  plotL <- list()
  sample_names <- unique(seurat_obj$source)[order(unique(seurat_obj$source))]
  
  for(i in sample_names) {
    p <- FeaturePlot(subset(seurat_obj, subset = source == i), features = gene) + 
      scale_color_gradientn(colours = c('#000B71', '#E4E4E4', '#E40623')) 
    p <- p + theme(axis.ticks.x = element_blank(), axis.text.x = element_blank(), 
                   axis.line.x = element_blank(), axis.ticks.y = element_blank(), 
                   axis.text.y = element_blank(), axis.line.y = element_blank())
    p <- p + theme(panel.grid = element_blank())
    p <- p + labs(x = NULL, y = NULL, title = gene)
    p <- p + theme(legend.position = "none")
    
    plotL[[i]] <- p
  }
  
  # Save individual plots
  for(i in 1:length(plotL)) {
    filename <- paste0("featureplot_", gene, "_", names(plotL)[i], ".jpg")
    ggsave(file.path(output_dir, filename), plotL[[i]], 
           width = 6, height = 4, dpi = 500)
  }
  
  # Create combined plot
  all_arrangements <- list()
  for (i in 1:length(plotL)) {
    sample_arrangement <- arrangeGrob(
      plotL[[i]],
      ncol = 1,
      top = textGrob(sample_names[i], gp = gpar(fontsize = 12, font = 2))
    )
    all_arrangements[[i]] <- sample_arrangement
  }
  
  # Calculate total height
  total_height <- 4 * length(plotL)
  
  # Save combined plot
  filename <- paste0("featurePlot_", gene, "_all_samples.pdf")
  pdf(file.path(output_dir, filename), width = 8, height = total_height)
  do.call(grid.arrange, c(all_arrangements, ncol = 1))
  dev.off()
  
  return(plotL)
}

#' Create dot plots for gene expression by cell type and source
#' @param seurat_obj Seurat object
#' @param gene Gene name to plot
#' @param output_dir Directory to save results
#' @return List of ggplot objects
create_gene_dot_plots <- function(seurat_obj, gene, output_dir = "output") {
  
  cat(paste("Creating dot plots for", gene, "by source...\n"))
  
  # Build up the graph
  plotL <- list()
  sample_names <- unique(seurat_obj$source)[order(unique(seurat_obj$source))]
  
  for(i in sample_names) {
    p <- DotPlot(subset(seurat_obj, subset = source == i), 
                 features = gene, group.by = "CellType")
    p <- p + theme(panel.grid = element_blank())
    p <- p + labs(x = NULL, y = NULL, title = i)
    p <- p + scale_color_gradientn(colours = c('#000B71', '#E4E4E4', '#E40623'))
    p <- p + coord_flip()
    p <- p + theme(legend.position = "none")
    p <- p + theme(axis.ticks.x = element_blank(), axis.text.x = element_blank())
    
    plotL[[i]] <- p
  }
  
  # Save combined PDF
  filename <- paste0("cell_type_", gene, "_dotplot_source.pdf")
  pdf(file.path(output_dir, filename), 15, 9)
  margin <- theme(plot.margin = unit(c(0.5, 0.1, 0.5, 0.1), "cm"))
  grid.arrange(grobs = lapply(plotL, "+", margin), ncol = 1, 
               widths = c(1), heights = c(rep(0.5, length(plotL))))
  dev.off()
  
  return(plotL)
}

# =============================================================================
# Cell Type Distribution Analysis
# =============================================================================

#' Analyze cell type distribution across samples
#' @param seurat_obj Seurat object
#' @param output_dir Directory to save results
#' @return Data frame with distribution statistics
analyze_cell_type_distribution <- function(seurat_obj, output_dir = "output") {
  
  cat("Analyzing cell type distribution across samples...\n")
  
  # Sample distribution in each cluster
  sample_distribution <- as.data.frame(cbind(seurat_obj$source, seurat_obj$CellType))
  colnames(sample_distribution) <- c("source", "CellType")
  
  # Calculate the percentage of each source within each cell type
  df_percent_2 <- sample_distribution %>%
    group_by(CellType, source) %>%
    dplyr::summarise(count = n()) %>%
    group_by(source) %>%
    mutate(Percentage = count / sum(count) * 100)
  
  celltype_tb <- as.data.frame(table(seurat_obj$source))
  rownames(celltype_tb) <- celltype_tb$Var1
  df_percent_2$Percentage2 <- df_percent_2$count / celltype_tb[df_percent_2$source, "Freq"]
  
  # Create distribution plot
  p2 <- ggplot(df_percent_2, aes(x = source, y = Percentage2, fill = CellType)) + 
    geom_bar(stat = "identity") +
    labs(title = "Distribution of CellType in samples (carcinoma)",
         x = "Source", y = "Percentage", fill = "CellType") +
    theme_minimal() +
    theme(legend.position = "top") +
    scale_fill_discrete(name = "CellType")
  
  # Save plot
  ggsave(file.path(output_dir, "barplot_celltypeDistribution_source_carcinoma.jpg"), 
         p2, width = 4, height = 5, dpi = 500)
  
  # Save data
  write.csv(df_percent_2, file.path(output_dir, "celltypeDistribution_source_tb_carcinoma.csv"))
  
  return(df_percent_2)
}

#' Create pie charts for cell type distribution
#' @param seurat_obj Seurat object
#' @param output_dir Directory to save results
create_cell_type_pie_charts <- function(seurat_obj, output_dir = "output") {
  
  cat("Creating cell type distribution pie charts...\n")
  
  # Define colors for cell types
  celltype_color <- c("#A6CEE3", "#1F78B4", "#B2DF8A", "#33A02C", "#FB9A99", 
                      "#E31A1C", "#FDBF6F", "#FF7F00", "#CAB2D6", "#6A3D9A", "#666666")
  names(celltype_color) <- c("Macrophages", "T_cells", "NK_cells", "B_cells", 
                             "Plasma_cells", "Dendritic_cells", "Mast_cells", 
                             "Fibroblasts", "Endothelial_cells", "Epithelial_cells", 
                             "Neutrophils")
  
  uni_celltype <- unique(seurat_obj$source)
  
  for(i in uni_celltype) {
    pie_tb <- as.data.frame(table(subset(seurat_obj, subset = source == i)$CellType))
    colnames(pie_tb) <- c("CellType", "Count")
    
    bp <- ggplot(pie_tb, aes(x = "", y = Count, fill = CellType)) +
      geom_bar(width = 1, stat = "identity") +
      coord_polar("y", start = 0) + 
      scale_fill_manual(values = celltype_color) +
      theme_void() +
      theme(legend.position = "none")
    
    filename <- paste0("piechart_celltype_", i, ".jpg")
    ggsave(file.path(output_dir, filename), bp, width = 6, height = 5, dpi = 1000)
  }
}

# =============================================================================
# Correlation Analysis
# =============================================================================

#' Analyze correlation between two genes
#' @param seurat_obj Seurat object
#' @param gene1 First gene name
#' @param gene2 Second gene name
#' @param cell_type_filter Specific cell type to analyze (optional)
#' @param output_dir Directory to save results
#' @return Correlation analysis results
analyze_gene_correlation <- function(seurat_obj, gene1, gene2, 
                                   cell_type_filter = NULL, output_dir = "output") {
  
  cat(paste("Analyzing correlation between", gene1, "and", gene2, "...\n"))
  
  # Filter data if cell type is specified
  if (!is.null(cell_type_filter)) {
    sample.subset <- subset(seurat_obj, 
                           subset = CellType == cell_type_filter & 
                                   get(gene1) > 0 & get(gene2) > 0)
  } else {
    sample.subset <- subset(seurat_obj, 
                           subset = get(gene1) > 0 & get(gene2) > 0)
  }
  
  # Extract expression data
  sample.subset.tb <- as.data.frame(sample.subset@assays$RNA@data[c(gene1, gene2), ])
  plot_data <- as.data.frame(t(sample.subset.tb))
  colnames(plot_data) <- c(gene1, gene2)
  
  # Calculate ratio
  plot_data$ratio <- plot_data[[gene1]] / plot_data[[gene2]]
  
  # Calculate cutoffs based on percentiles
  calculate_cutoffs <- function(data, lower_percentile, upper_percentile) {
    lower_cutoff <- quantile(data, lower_percentile, na.rm = TRUE)
    upper_cutoff <- quantile(data, upper_percentile, na.rm = TRUE)
    return(list(lower = lower_cutoff, upper = upper_cutoff))
  }
  
  ratio_cutoffs <- calculate_cutoffs(plot_data$ratio, 0.25, 0.75)
  
  # Assign groups based on ratio
  plot_data$group <- case_when(
    plot_data$ratio > ratio_cutoffs$upper ~ paste(gene1, "enriched"),
    plot_data$ratio < ratio_cutoffs$lower ~ paste(gene2, "enriched"),
    TRUE ~ "Other"
  )
  
  # Create correlation plot
  p1 <- ggplot(plot_data, aes(x = get(gene1), y = get(gene2))) +
    geom_point(aes(color = group), alpha = 0.7) +
    geom_smooth(method = "lm", color = "black", se = FALSE, linetype = "dashed") +
    scale_color_manual(values = c(paste(gene1, "enriched") = "blue", 
                                 paste(gene2, "enriched") = "red", 
                                 "Other" = "gray")) +
    theme_minimal() +
    labs(title = paste(gene1, "vs", gene2, "Expression"),
         x = paste(gene1, "Expression"), 
         y = paste(gene2, "Expression"),
         color = "Group") +
    theme(plot.title = element_text(hjust = 0.5),
          legend.position = "bottom")
  
  # Save plot
  filename <- paste0("correlation_", gene1, "_", gene2, "_annotated.pdf")
  ggsave(file.path(output_dir, filename), plot = p1, width = 8, height = 6, dpi = 1000)
  
  # Calculate correlation statistics
  cor_coef <- cor(plot_data[[gene1]], plot_data[[gene2]])
  cor_test_result <- cor.test(plot_data[[gene1]], plot_data[[gene2]])
  
  # Print results
  cat("Correlation coefficient:", round(cor_coef, 3), "\n")
  cat("P-value:", format.pval(cor_test_result$p.value, digits = 3), "\n")
  
  # Save results
  results <- list(
    correlation_coefficient = cor_coef,
    p_value = cor_test_result$p.value,
    plot_data = plot_data,
    plot = p1
  )
  
  return(results)
}

# =============================================================================
# Main Execution Function
# =============================================================================

#' Main function to run complete gene expression analysis
#' @param seurat_obj Seurat object
#' @param output_dir Directory to save results
#' @return Analysis results
main_gene_expression_analysis <- function(seurat_obj, output_dir = "output") {
  
  cat("Starting gene expression analysis pipeline...\n")
  
  # Create output directory if it doesn't exist
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }
  
  # Define genes of interest
  genes_of_interest <- c("S100A10", "SERPINE1")
  
  # Analyze each gene
  for (gene in genes_of_interest) {
    cat(paste("\nAnalyzing", gene, "...\n"))
    
    # Create violin plots
    create_gene_violin_plot(seurat_obj, gene, output_dir)
    
    # Create bubble plots
    create_gene_bubble_plot(seurat_obj, gene, output_dir)
    
    # Create feature plots
    create_gene_feature_plots(seurat_obj, gene, output_dir)
    
    # Create dot plots
    create_gene_dot_plots(seurat_obj, gene, output_dir)
  }
  
  # Analyze cell type distribution
  distribution_results <- analyze_cell_type_distribution(seurat_obj, output_dir)
  create_cell_type_pie_charts(seurat_obj, output_dir)
  
  # Analyze correlation between S100A10 and SERPINE1 in fibroblasts
  correlation_results <- analyze_gene_correlation(seurat_obj, "S100A10", "SERPINE1", 
                                                cell_type_filter = "Fibroblasts", 
                                                output_dir)
  
  cat("Gene expression analysis completed successfully!\n")
  
  return(list(
    distribution = distribution_results,
    correlation = correlation_results
  ))
}

# =============================================================================
# Example Usage (commented out)
# =============================================================================

# Uncomment and modify the path below to run the pipeline
# annotated_data <- readRDS("output/carcinoma_annotated_data.rds")
# results <- main_gene_expression_analysis(annotated_data)
