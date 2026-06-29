# =============================================================================
# 02_CellType_Annotation.R
# Peri_Met scRNA-seq — Sample metadata mapping, marker scoring,
#                      cell type annotation, and QC visualization
#
# Input  : PeriMet_scRNAseq_integrated_harmony.rds
# Output : PeriMet_scRNAseq_integrated_harmony_celltyped.rds
#          QC_violin_by_ordered_name.pdf
#          PeriMet_UMAP_celltype.pdf
#          Dotplot_celltype_diagnal.pdf
#          stackbarplot_Celltype_composition_*.jpg
# =============================================================================

library(Seurat)
library(ggplot2)
library(patchwork)
library(dplyr)
library(scales)
library(cowplot)
library(RColorBrewer)

# ── USER PATHS — update before running ───────────────────────────────────────
workspace_dir <- "/data/scratch/e1404421/Peri_Met/workspace"
pdf_dir       <- file.path(workspace_dir, "pdf")
dir.create(pdf_dir, showWarnings = FALSE, recursive = TRUE)

# =============================================================================
# STEP 1: Load integrated object and map sample metadata
# =============================================================================

integrated_obj.periMet <- readRDS(
  file.path(workspace_dir, "PeriMet_scRNAseq_integrated_harmony.rds")
)

# Sample annotation lookup table
sample_map <- data.frame(
  sample_name  = c(
    "Ascites_3GEx",   "Tumour_3GEx",
    "NCCMC267As3GEx", "NCCMC267Tm3GEx",
    "NCCMC270As3GEx", "NCCMC270Tm3GEx",
    "NCCMC283As",     "NCCMC283Tm",
    "AS_349",         "T349",
    "NCCMC360As",     "NCCMC360Tm",
    "NCCMC378As",     "NCCMC378tm",
    "JO_396A",        "JO_396T",
    "NCCMC410As",     "NCCMC410Tm",
    "Asc_428",        "Tm_428"
  ),
  ordered_name = c(
    "PM_253_AS", "PM_253_TM", "PM_267_AS", "PM_267_TM",
    "PM_270_AS", "PM_270_TM", "PM_283_AS", "PM_283_TM",
    "PM_349_AS", "PM_349_TM", "PM_360_AS", "PM_360_TM",
    "PM_378_AS", "PM_378_TM", "PM_396_AS", "PM_396_TM",
    "PM_410_AS", "PM_410_TM", "PM_428_AS", "PM_428_TM"
  ),
  primary_site = c(
    "Peritoneal", "Peritoneal", "Gastric",    "Gastric",
    "Pelvic",     "Pelvic",     "Breast",     "Breast",
    "Cervix",     "Cervix",     "Colorectal", "Colorectal",
    "Colorectal", "Colorectal", "Ovary",      "Ovary",
    "Colorectal", "Colorectal", "Lung",       "Lung"
  ),
  tissue_type  = rep(c("AS", "TM"), 10),
  stringsAsFactors = FALSE
)

cell_samples <- integrated_obj.periMet$sample
integrated_obj.periMet$ordered_name  <- sample_map$ordered_name[match(cell_samples, sample_map$sample_name)]
integrated_obj.periMet$primary_site  <- sample_map$primary_site[match(cell_samples, sample_map$sample_name)]
integrated_obj.periMet$tissue_type   <- sample_map$tissue_type[match(cell_samples, sample_map$sample_name)]

# Set working resolution
Idents(integrated_obj.periMet) <- "harmony_res.0.2"

# =============================================================================
# STEP 2: QC violin plots per ordered sample name
# =============================================================================

sample_order <- c(
  "PM_253_AS", "PM_253_TM", "PM_267_AS", "PM_267_TM",
  "PM_270_AS", "PM_270_TM", "PM_283_AS", "PM_283_TM",
  "PM_349_AS", "PM_349_TM", "PM_360_AS", "PM_360_TM",
  "PM_378_AS", "PM_378_TM", "PM_396_AS", "PM_396_TM",
  "PM_410_AS", "PM_410_TM", "PM_428_AS", "PM_428_TM"
)

site_colours <- ifelse(grepl("_AS$", sample_order), "#4393C3", "#D6604D")
names(site_colours) <- sample_order

integrated_obj.periMet$ordered_name <- factor(
  integrated_obj.periMet$ordered_name, levels = sample_order
)

make_violin <- function(obj, feature, y_label, threshold = NULL, log_scale = FALSE) {
  meta <- obj@meta.data
  meta$ordered_name <- factor(meta$ordered_name, levels = sample_order)
  p <- ggplot(meta, aes(x = ordered_name, y = .data[[feature]], fill = ordered_name)) +
    geom_violin(scale = "width", trim = TRUE, linewidth = 0.3) +
    geom_boxplot(width = 0.12, outlier.shape = NA,
                 fill = "white", colour = "grey30", linewidth = 0.3) +
    scale_fill_manual(values = site_colours, guide = "none") +
    labs(x = NULL, y = y_label) +
    theme_classic(base_size = 11) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8))
  if (!is.null(threshold))
    p <- p + geom_hline(yintercept = threshold, linetype = "dashed",
                        colour = "red", linewidth = 0.6)
  if (log_scale)
    p <- p + scale_y_log10(labels = scales::label_number(big.mark = ","))
  else
    p <- p + scale_y_continuous(labels = scales::label_number(big.mark = ","))
  p
}

qc_dir <- file.path(workspace_dir, "QC_plots")
dir.create(qc_dir, showWarnings = FALSE, recursive = TRUE)

p_grid <- (make_violin(integrated_obj.periMet, "nFeature_RNA", "Genes detected", threshold = 200) |
           make_violin(integrated_obj.periMet, "nCount_RNA",   "UMI count",       threshold = 1000, log_scale = TRUE)) /
          (make_violin(integrated_obj.periMet, "percent.mt",   "Mitochondrial %", threshold = 20) |
           make_violin(integrated_obj.periMet, "percent.ribo", "Ribosomal %",     threshold = 50)) +
  plot_annotation(
    title    = "QC metrics by sample — Peri_Met scRNA-seq",
    subtitle = "Red dashed line = QC threshold  |  Blue = Ascites, Red = Tumour"
  )

ggsave(file.path(qc_dir, "QC_violin_by_ordered_name.pdf"),
       p_grid, width = 22, height = 14, dpi = 300)

# =============================================================================
# STEP 3: Marker gene sets (3CA-curated panel)
# =============================================================================

anno_list <- list(
  Epithelial      = c("EPCAM", "KRT8", "KRT18", "KRT19", "CDH1", "MUC1"),
  Macrophage      = c("CD68", "CD163", "MRC1", "MSR1", "C1QA", "C1QB"),
  Monocyte        = c("CD14", "FCGR3A", "S100A8", "S100A9", "LYZ"),
  cDC1            = c("CLEC9A", "XCR1", "CADM1"),
  Dendritic_cell  = c("CD1C", "FCER1A", "CLEC10A"),
  Mast_cell       = c("KIT", "TPSAB1", "CPA3", "HPGDS"),
  Neutrophil      = c("S100A8", "S100A9", "FCGR3B", "CXCR2"),
  T_cell          = c("CD3D", "CD3E", "CD3G"),
  CD8_T           = c("CD8A", "CD8B", "GZMB", "PRF1", "IFNG"),
  CD4_T           = c("CD4", "IL7R", "TCF7"),
  Treg            = c("FOXP3", "IL2RA", "CTLA4", "TIGIT"),
  NK              = c("NCAM1", "GNLY", "NKG7", "KLRD1", "FCGR3A"),
  B_cell          = c("CD79A", "CD79B", "MS4A1", "CD19"),
  Plasma_cell     = c("MZB1", "IGHG1", "JCHAIN", "SDC1"),
  Fibroblast_CAF  = c("FAP", "ACTA2", "COL1A1", "COL1A2", "PDGFRA", "S100A4"),
  Endothelial     = c("PECAM1", "CDH5", "VWF", "CLDN5", "RAMP2"),
  Pericyte        = c("RGS5", "ACTA2", "PDGFRB", "NOTCH3"),
  Mesothelial     = c("MSLN", "WT1", "UPK3B", "CALB2", "KRT19")
)

# =============================================================================
# STEP 4: AddModuleScore for each cell type marker set
# =============================================================================

DefaultAssay(integrated_obj.periMet) <- "RNA"

for (i in seq_along(anno_list)) {
  if (sum(anno_list[[i]] %in% rownames(integrated_obj.periMet)) <= 1) next
  integrated_obj.periMet <- AddModuleScore(
    object   = integrated_obj.periMet,
    features = list(anno_list[[i]]),
    name     = paste0("Average_", names(anno_list)[i], "_"),
    ctrl     = length(anno_list[[i]])
  )
}

# =============================================================================
# STEP 5: DotPlot of marker genes for manual annotation review
# =============================================================================

limited_type_gene <- unique(unlist(anno_list[c(
  "B_cell", "Dendritic_cell", "Endothelial", "Epithelial",
  "Fibroblast_CAF", "Macrophage", "Mast_cell", "Neutrophil",
  "NK", "Pericyte", "Plasma_cell", "T_cell"
)]))

p_dot <- DotPlot(integrated_obj.periMet,
                 features = limited_type_gene,
                 group.by = "harmony_res.0.2") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) &
  scale_color_gradient2(low = muted("blue"), mid = "whitesmoke",
                        high = muted("red"), midpoint = 0)

ggsave(file.path(pdf_dir, "Dotplot_celltype_diagnal.pdf"),
       p_dot, width = 12, height = 5, dpi = 600)

# =============================================================================
# STEP 6: Assign CellType labels (based on cluster-marker inspection)
# =============================================================================
# Cell type assignments correspond to harmony_res.0.2 clusters (16 clusters).
# Update if a different resolution is used.

cell_type <- c(
  "T_cell", "Macrophage", "Fibroblast_CAF", "Epithelial",
  "NK", "Neutrophil", "Mast_cell", "Dendritic_cell",
  "B_cell", "Epithelial", "Plasma_cell", "Endothelial",
  "Plasma_cell", "Pericyte", "Fibroblast_CAF", "Neutrophil"
)

names(cell_type) <- levels(integrated_obj.periMet)

# Map cluster labels → CellType for each cell
CellType      <- integrated_obj.periMet$harmony_res.0.2
tmp           <- as.integer(as.character(CellType))
cell_type_vec <- cell_type[tmp + 1]
integrated_obj.periMet@meta.data$CellType <- cell_type_vec

# =============================================================================
# STEP 7: UMAP with CellType annotation
# =============================================================================

celltype_color <- c(
  NK             = "#6A3D9A",
  T_cell         = "#CAB2D6",
  Plasma_cell    = "#A6CEE3",
  B_cell         = "#1F78B4",
  Fibroblast_CAF = "#FB9A99",
  Endothelial    = "#E31A1C",
  Pericyte       = "#8A1111",
  Epithelial     = "#FF7F00",
  Macrophage     = "#B2DF8A",
  Dendritic_cell = "#33A02C",
  Mast_cell      = "#AFC429",
  Neutrophil     = "#E8EB34"
)

p_umap <- DimPlot(integrated_obj.periMet, label = FALSE,
                  reduction = "umap.harmony", group.by = "CellType",
                  raster = FALSE) +
  scale_color_manual(values = celltype_color)

ggsave(file.path(pdf_dir, "PeriMet_UMAP_celltype.pdf"),
       p_umap, width = 10, height = 5, dpi = 600)

# =============================================================================
# STEP 8: Stacked barplots — cell type composition
# =============================================================================

plot_composition_barplot <- function(obj, group_var, title_text, width = 10, height = 5,
                                     filename) {
  df <- as.data.frame(table(obj$CellType, obj[[group_var, drop = TRUE]]))
  colnames(df) <- c("CellType", "Group", "Count")
  df <- df %>%
    group_by(Group) %>%
    mutate(Proportion = Count / sum(Count) * 100) %>%
    ungroup()

  p <- ggplot(df, aes(x = Group, y = Proportion, fill = CellType)) +
    geom_bar(stat = "identity", position = "stack", width = 0.8) +
    scale_fill_manual(values = celltype_color) +
    labs(title = title_text, x = NULL, y = "Proportion (%)", fill = "Cell Type") +
    theme_minimal() +
    theme(
      axis.text.x  = element_text(angle = 45, hjust = 1, size = 10),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5)
    )

  ggsave(filename, p, width = width, height = height, dpi = 500)
}

plot_composition_barplot(integrated_obj.periMet, "ordered_name",
  "Cell Type Composition by Sample",
  filename = file.path(workspace_dir, "stackbarplot_Celltype_composition_bySample.jpg"))

plot_composition_barplot(integrated_obj.periMet, "tissue_type",
  "Cell Type Composition by Tissue Type",
  width = 6,
  filename = file.path(workspace_dir, "stackbarplot_celltype_composition_byTissue.jpg"))

plot_composition_barplot(integrated_obj.periMet, "primary_site",
  "Cell Type Composition by Primary Site",
  width = 10,
  filename = file.path(workspace_dir, "stackbarplot_celltype_composition_byPrimarySite.jpg"))

# =============================================================================
# STEP 9: Save annotated object
# =============================================================================

saveRDS(integrated_obj.periMet,
        file.path(workspace_dir, "PeriMet_scRNAseq_integrated_harmony_celltyped.rds"))

cat("=== Cell type annotation complete ===\n")
print(table(integrated_obj.periMet$CellType))
