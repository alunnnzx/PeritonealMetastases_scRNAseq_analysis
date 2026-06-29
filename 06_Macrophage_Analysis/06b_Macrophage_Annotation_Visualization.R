# =============================================================================
# 06b_Macrophage_Annotation_Visualization.R
# Peri_Met scRNA-seq — Macrophage subtype annotation and visualization
#
# Macrophage subtype assignments (integrated_snn_res.0.4, contamination removed):
#   C2  → CL_Mono    (classical monocyte;    CCR2+ S100A12+ VCAN+)
#   C8  → NC_Mono    (non-classical monocyte; CX3CR1+ FCGR3A+ IRF7+)
#   C1  → ECM_Mac    (ECM-remodeling;         FN1+ THBS1+ BMP2+)
#   C5  → Res_Mac    (tissue-resident;        TIMD4+ LYVE1+ MARCO+)
#   C3  → TREM2_TAM  (lipid-associated TAM;   TREM2+ APOE+ GPNMB+ CCL18+)
#   C4  → Tol_TAM    (tolerogenic/efferocytic; SELENOP+ C1Q+ AXL+)
#   C9  → Inflam_Mac (M1-like inflammatory;   IL1B+ TNF+ IL6+)
#   C10 → IFN_Mac    (IFN-stimulated;         IFIT1+ MX1+ STAT1+)
#
# Input  : PeriMet_scRNAseq_zoominMacrophage_SCT_RPCA.rds
# Output : PeriMet_scRNAseq_zoominMacrophage_SCT_RPCA_celltyped.rds
#          Macrophage_UMAP_CellType.Macrophage.jpg
#          stackbarplot_CellType.Macrophage_composition_by*.jpg
# =============================================================================

library(Seurat)
library(ggplot2)
library(dplyr)
library(scales)

# ── USER PATHS — update before running ───────────────────────────────────────
workspace_dir <- "/data/scratch/e1404421/Peri_Met/workspace"
mac_dir       <- file.path(workspace_dir, "zoomin_Macrophage")

# Sample metadata (needed to remap ordered_name / tissue_type after subsetting)
sample_map <- data.frame(
  sample_name  = c(
    "Ascites_3GEx",   "Tumour_3GEx",   "NCCMC267As3GEx", "NCCMC267Tm3GEx",
    "NCCMC270As3GEx", "NCCMC270Tm3GEx","NCCMC283As",     "NCCMC283Tm",
    "AS_349",         "T349",          "NCCMC360As",     "NCCMC360Tm",
    "NCCMC378As",     "NCCMC378tm",    "JO_396A",        "JO_396T",
    "NCCMC410As",     "NCCMC410Tm",    "Asc_428",        "Tm_428"
  ),
  ordered_name = c(
    "PM_253_AS", "PM_253_TM", "PM_267_AS", "PM_267_TM",
    "PM_270_AS", "PM_270_TM", "PM_283_AS", "PM_283_TM",
    "PM_349_AS", "PM_349_TM", "PM_360_AS", "PM_360_TM",
    "PM_378_AS", "PM_378_TM", "PM_396_AS", "PM_396_TM",
    "PM_410_AS", "PM_410_TM", "PM_428_AS", "PM_428_TM"
  ),
  tissue_type = rep(c("AS", "TM"), 10),
  stringsAsFactors = FALSE
)

# =============================================================================
# STEP 1: Load and annotate subtype labels
# =============================================================================

integrated_obj.sub <- readRDS(
  file.path(mac_dir, "PeriMet_scRNAseq_zoominMacrophage_SCT_RPCA.rds")
)

# Cluster → subtype mapping (0-indexed)
cell_type <- c(
  "", "ECM_Mac", "CL_Mono", "TREM2_TAM", "Tol_TAM",
  "Res_Mac", "", "", "NC_Mono", "Inflam_Mac", "IFN_Mac", ""
)
names(cell_type) <- levels(integrated_obj.sub)
tmp <- as.integer(as.character(integrated_obj.sub$integrated_snn_res.0.4))
integrated_obj.sub@meta.data$CellType.Macrophage <- cell_type[tmp + 1]

CellType.Macrophage_color <- c(
  CL_Mono    = "#E6550D",
  NC_Mono    = "#FDAE6B",
  ECM_Mac    = "#74C476",
  Res_Mac    = "#006D2C",
  TREM2_TAM  = "#67001F",
  Tol_TAM    = "#756BB1",
  Inflam_Mac = "#E31A1C",
  IFN_Mac    = "#2171B5"
)

# Re-map sample metadata
cell_samples <- integrated_obj.sub$sample
integrated_obj.sub$ordered_name <- sample_map$ordered_name[match(cell_samples, sample_map$sample_name)]
integrated_obj.sub$tissue_type  <- sample_map$tissue_type[match(cell_samples,  sample_map$sample_name)]

# =============================================================================
# STEP 2: UMAP
# =============================================================================

p_umap <- DimPlot(integrated_obj.sub, label = FALSE, reduction = "umap.sub",
                  group.by = "CellType.Macrophage", raster = FALSE) +
  scale_color_manual(values = CellType.Macrophage_color)

jpeg(file.path(mac_dir, "Macrophage_UMAP_CellType.Macrophage.jpg"),
     width = 10, height = 5, units = "in", res = 500)
print(p_umap)
dev.off()

# =============================================================================
# STEP 3: Stacked barplots — macrophage subtype composition
# =============================================================================

plot_mac_composition <- function(obj, group_var, title_text, width = 10, filename) {
  df <- as.data.frame(table(obj$CellType.Macrophage, obj[[group_var, drop = TRUE]]))
  colnames(df) <- c("CellType.Macrophage", "Group", "Count")
  df <- df %>%
    group_by(Group) %>%
    mutate(Proportion = Count / sum(Count) * 100) %>%
    ungroup()

  p <- ggplot(df, aes(x = Group, y = Proportion, fill = CellType.Macrophage)) +
    geom_bar(stat = "identity", position = "stack", width = 0.8) +
    scale_fill_manual(values = CellType.Macrophage_color) +
    labs(title = title_text, x = NULL, y = "Proportion (%)", fill = "Macrophage subtype") +
    theme_minimal() +
    theme(
      axis.text.x  = element_text(angle = 45, hjust = 1, size = 10),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5)
    )

  jpeg(filename, width = width, height = 5, units = "in", res = 500)
  print(p)
  dev.off()
}

plot_mac_composition(integrated_obj.sub, "ordered_name",
  "Macrophage Subtype Composition by Sample", width = 10,
  filename = file.path(mac_dir, "stackbarplot_CellType.Macrophage_composition_bySample.jpg"))

plot_mac_composition(integrated_obj.sub, "tissue_type",
  "Macrophage Subtype Composition by Tissue Type", width = 6,
  filename = file.path(mac_dir, "stackbarplot_CellType.Macrophage_composition_byTissue.jpg"))

# =============================================================================
# STEP 4: Save annotated object
# =============================================================================

saveRDS(integrated_obj.sub,
        file.path(mac_dir, "PeriMet_scRNAseq_zoominMacrophage_SCT_RPCA_celltyped.rds"))

cat("=== Macrophage annotation complete ===\n")
print(table(integrated_obj.sub$CellType.Macrophage))
