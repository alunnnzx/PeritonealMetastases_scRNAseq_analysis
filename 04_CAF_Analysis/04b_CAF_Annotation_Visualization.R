# =============================================================================
# 04b_CAF_Annotation_Visualization.R
# Peri_Met scRNA-seq — CAF subtype annotation, UMAP, DotPlot,
#                      violin plots, and composition barplots
#
# CAF subtype assignments (harmony_res 0.4, C6 removed):
#   C0 → iCAF    (quiescent; IL6ST+ SPRY1+)
#   C1 → myCAF   (myofibroblastic; ACTA2+ SERPINE1+ LOXL2+)
#   C2 → IFN_CAF (IFN-stimulated; MX1+ S100A10+ ANXA2+)
#   C3 → YAP_CAF (YAP/progenitor; TEAD1+ KMT2C+ ARID1B+)
#   C4 → BM_CAF  (basement membrane; NID1+ LAMA2+ FBLN5+)
#   C5 → imCAF   (immunomodulatory; MERTK+ CD14+ HAVCR2+)
#   C7 → dCAF    (desmoplastic; COL6A1+ ASPN+ THY1+)
#
# Input  : PeriMet_scRNAseq_zoominCAF_SCT_RPCA.rds
# Output : PeriMet_scRNAseq_zoominCAF_SCT_RPCA_celltyped.rds
#          CAF_UMAP_CellType.caf.pdf
#          Dotplot_CellType.caf_diagnal.pdf
#          S100A10_expression_violin_box_plot_1000.pdf
#          SERPINE1_expression_violin_box_plot_1000.pdf
# =============================================================================

library(Seurat)
library(ggplot2)
library(dplyr)
library(scales)
library(patchwork)

# ── USER PATHS — update before running ───────────────────────────────────────
workspace_dir <- "/data/scratch/e1404421/Peri_Met/workspace"
caf_dir       <- file.path(workspace_dir, "zoomin_CAF")
pdf_dir       <- file.path(workspace_dir, "pdf")
dir.create(pdf_dir, showWarnings = FALSE)

# =============================================================================
# STEP 1: Load CAF object and assign subtype labels
# =============================================================================

integrated_obj.sub <- readRDS(
  file.path(caf_dir, "PeriMet_scRNAseq_zoominCAF_SCT_RPCA.rds")
)
Idents(integrated_obj.sub) <- "integrated_snn_res.0.4"
integrated_obj.sub <- subset(integrated_obj.sub, idents = "6", invert = TRUE)

# Cluster → CAF subtype mapping (0-indexed cluster IDs)
cell_type <- c(
  "iCAF", "myCAF", "IFN_CAF", "YAP_CAF",
  "BM_CAF", "imCAF", "", "dCAF"
)
names(cell_type) <- levels(integrated_obj.sub)

tmp  <- as.integer(as.character(integrated_obj.sub$integrated_snn_res.0.4))
integrated_obj.sub@meta.data$CellType.caf <- cell_type[tmp + 1]

CellType.caf_color <- c(
  dCAF    = "#E6550D",
  myCAF   = "#B10026",
  BM_CAF  = "#FD8D3C",
  iCAF    = "#74C476",
  YAP_CAF = "#9E9AC8",
  IFN_CAF = "#2171B5",
  imCAF   = "#016C59"
)

# =============================================================================
# STEP 2: UMAP with CAF subtype annotation
# =============================================================================

p_umap <- DimPlot(integrated_obj.sub, label = FALSE, reduction = "umap.sub",
                  group.by = "CellType.caf", raster = FALSE) +
  scale_color_manual(values = CellType.caf_color)

ggsave(file.path(pdf_dir, "CAF_UMAP_CellType.caf.pdf"),
       p_umap, width = 10, height = 5, dpi = 600)

# =============================================================================
# STEP 3: Diagonal DotPlot of CAF subtype marker genes
# =============================================================================

caf_markers <- c(
  # iCAF
  "ITGB8", "SPRY1", "IL6ST",
  # myCAF
  "ACTA2", "LOXL2", "SERPINE1",
  # IFN_CAF
  "MX1", "ANXA2", "S100A10",
  # YAP_CAF
  "KMT2C", "ARID1B", "TEAD1",
  # BM_CAF
  "LAMA2", "FBLN5", "NID1",
  # imCAF
  "CD14", "HAVCR2", "MERTK",
  # dCAF
  "COL6A1", "ASPN", "THY1"
)
caf_markers <- caf_markers[caf_markers %in% rownames(integrated_obj.sub)]

p_dot <- DotPlot(integrated_obj.sub,
                 features = caf_markers,
                 group.by = "CellType.caf") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) &
  scale_color_gradient2(low = muted("blue"), mid = "whitesmoke",
                        high = muted("red"), midpoint = 0)

ggsave(file.path(pdf_dir, "Dotplot_CellType.caf_diagnal.pdf"),
       p_dot, width = 10, height = 4, dpi = 600)

# =============================================================================
# STEP 4: Violin plots — S100A10 and SERPINE1 across CAF subtypes
# =============================================================================

make_violin_gene <- function(obj, gene, color_vec, group_col, outpath) {
  plot_data <- FetchData(
    subset(obj, subset = !!sym(gene) > 0),
    vars = c(gene, group_col)
  )
  plot_data[[group_col]] <- factor(
    plot_data[[group_col]],
    levels = names(sort(tapply(plot_data[[gene]], plot_data[[group_col]], median),
                        decreasing = TRUE))
  )
  p <- ggplot(plot_data, aes(x = .data[[group_col]], y = .data[[gene]],
                              fill = .data[[group_col]])) +
    geom_violin(trim = FALSE, scale = "width", alpha = 1) +
    geom_boxplot(width = 0.1, fill = "white", color = "black", outlier.shape = NA) +
    scale_fill_manual(values = color_vec) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.1))) +
    theme_minimal(base_size = 12) +
    theme(
      axis.text.x  = element_blank(),
      axis.ticks.x = element_blank(),
      panel.border = element_rect(fill = NA, color = "black", linewidth = 0.5),
      legend.position = "right"
    ) +
    labs(x = NULL, y = "Expression Level", fill = "Cell Type") +
    guides(fill = guide_legend(ncol = 1))
  ggsave(outpath, plot = p, width = 12, height = 8, dpi = 600)
}

make_violin_gene(integrated_obj.sub, "S100A10", CellType.caf_color, "CellType.caf",
                 file.path(caf_dir, "S100A10_expression_violin_box_plot_1000.pdf"))

make_violin_gene(integrated_obj.sub, "SERPINE1", CellType.caf_color, "CellType.caf",
                 file.path(caf_dir, "SERPINE1_expression_violin_box_plot_1000.pdf"))

# =============================================================================
# STEP 5: Save annotated CAF object
# =============================================================================

saveRDS(integrated_obj.sub,
        file.path(caf_dir, "PeriMet_scRNAseq_zoominCAF_SCT_RPCA_celltyped.rds"))

cat("=== CAF annotation complete ===\n")
print(table(integrated_obj.sub$CellType.caf))
