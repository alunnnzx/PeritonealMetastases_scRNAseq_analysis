# =============================================================================
# 05a_S100A10_SERPINE1_Correlation.R
# Peri_Met scRNA-seq — S100A10 vs SERPINE1 correlation in Fibroblast_CAF cells
#
# Strategy:
#   1. Subset Fibroblast_CAF cells expressing both genes (> 0)
#   2. Classify cells into S100A10-enriched / SERPINE1-enriched / Other
#      using the ratio S100A10/SERPINE1 (25th / 75th percentile cutoffs)
#   3. Scatter plot with group coloring
#   4. DEG and pathway enrichment comparing the two groups
#
# Group definitions:
#   S100A10 enriched : S100A10/SERPINE1 ratio > 75th percentile
#   SERPINE1 enriched: S100A10/SERPINE1 ratio < 25th percentile
#   Other            : between the 25th and 75th percentiles
#
# Input  : PeriMet_scRNAseq_integrated_harmony_celltyped.rds
# Output : correlationPlot_annotated_Fibroblasts.pdf
#          deg.fibro.SERPINE1.csv / deg.fibro.s100a10.csv
#          deg.fibro.SERPINE1vsS100A10.csv
#          gsea_S100A10_GO_BP.csv / gsea_SERPINE1_GO_BP.csv
#          S100A10_SERPINE1_GSEA_Barplot.pdf/png
# =============================================================================

library(Seurat)
library(ggplot2)
library(dplyr)
library(fgsea)
library(msigdbr)
library(patchwork)
library(scales)
library(stringr)

# ── USER PATHS — update before running ───────────────────────────────────────
workspace_dir <- "/data/scratch/e1404421/Peri_Met/workspace"
out_dir       <- workspace_dir

# =============================================================================
# STEP 1: Subset and extract expression data
# =============================================================================

integrated_obj.periMet <- readRDS(
  file.path(workspace_dir, "PeriMet_scRNAseq_integrated_harmony_celltyped.rds")
)

sample.subset <- subset(
  integrated_obj.periMet,
  subset = CellType == "Fibroblast_CAF" & S100A10 > 0 & SERPINE1 > 0
)

plot_data <- as.data.frame(
  t(sample.subset@assays$RNA$data[c("S100A10", "SERPINE1"), ])
)
colnames(plot_data) <- c("S100A10", "SERPINE1")

# Correlation test
cor_test <- cor.test(plot_data$S100A10, plot_data$SERPINE1)
cat(sprintf("Pearson r = %.3f  (p = %s)\n",
            cor_test$estimate,
            format.pval(cor_test$p.value, digits = 3)))

# =============================================================================
# STEP 2: Group classification by S100A10/SERPINE1 ratio
# =============================================================================

plot_data$ratio <- plot_data$S100A10 / plot_data$SERPINE1

ratio_cutoffs <- list(
  lower = quantile(plot_data$ratio, 0.25, na.rm = TRUE),
  upper = quantile(plot_data$ratio, 0.75, na.rm = TRUE)
)

plot_data$group <- case_when(
  plot_data$ratio > ratio_cutoffs$upper ~ "S100A10 enriched",
  plot_data$ratio < ratio_cutoffs$lower ~ "SERPINE1 enriched",
  TRUE                                  ~ "Other"
)

cat("Group counts:\n"); print(table(plot_data$group))

# =============================================================================
# STEP 3: Scatter plot
# =============================================================================

p_scatter <- ggplot(plot_data, aes(x = S100A10, y = SERPINE1)) +
  geom_point(aes(color = group), alpha = 0.7) +
  geom_smooth(method = "lm", color = "black", se = FALSE, linetype = "dashed") +
  scale_color_manual(values = c(
    "S100A10 enriched"  = "blue",
    "SERPINE1 enriched" = "red",
    "Other"             = "gray"
  )) +
  theme_minimal() +
  labs(title = "S100A10 vs SERPINE1 Expression (Fibroblast_CAF)",
       x = "S100A10 Expression", y = "SERPINE1 Expression", color = "Group") +
  theme(plot.title = element_text(hjust = 0.5), legend.position = "bottom")

ggsave(file.path(out_dir, "correlationPlot_annotated_Fibroblasts.pdf"),
       p_scatter, width = 8, height = 6, dpi = 1000)

# =============================================================================
# STEP 4: Assign subgroup labels to Seurat object and run DEG
# =============================================================================

s100_cells <- rownames(plot_data[plot_data$group == "S100A10 enriched", ])
ser_cells  <- rownames(plot_data[plot_data$group == "SERPINE1 enriched", ])

sample.subset$subgroup <- "Other"
sample.subset$subgroup[colnames(sample.subset) %in% s100_cells] <- "S100A10_enriched"
sample.subset$subgroup[colnames(sample.subset) %in% ser_cells]  <- "SERPINE1_enriched"

# DEG: each group vs rest
deg.s100a10 <- FindMarkers(sample.subset, group.by = "subgroup", ident.1 = "S100A10_enriched")
deg.pai1    <- FindMarkers(sample.subset, group.by = "subgroup", ident.1 = "SERPINE1_enriched")

write.csv(deg.s100a10, file.path(out_dir, "deg.fibro.s100a10.csv"))
write.csv(deg.pai1,    file.path(out_dir, "deg.fibro.SERPINE1.csv"))

# DEG: direct comparison
deg.direct <- FindMarkers(sample.subset, group.by = "subgroup",
                           ident.1 = "SERPINE1_enriched", ident.2 = "S100A10_enriched")
write.csv(deg.direct, file.path(out_dir, "deg.fibro.SERPINE1vsS100A10.csv"))

# =============================================================================
# STEP 5: GSEA (MSigDB C5 GO:BP)
# =============================================================================

go_bp_sets <- msigdbr(species = "Homo sapiens", category = "C5", subcategory = "GO:BP") |>
  select(gs_name, gene_symbol) |>
  (\(df) split(df$gene_symbol, df$gs_name))()

make_rank_vec <- function(deg_df) {
  if (!"gene" %in% colnames(deg_df)) deg_df$gene <- rownames(deg_df)
  deg_df <- deg_df[!is.na(deg_df$avg_log2FC) & !is.na(deg_df$p_val_adj), ]
  deg_df$p_val_adj_safe <- pmax(deg_df$p_val_adj, 1e-300)
  sort(setNames(sign(deg_df$avg_log2FC) * -log10(deg_df$p_val_adj_safe), deg_df$gene),
       decreasing = TRUE)
}

flatten_gsea <- function(df) df |> mutate(leadingEdge = sapply(leadingEdge, paste, collapse = ";"))

gsea_s100 <- fgsea(pathways = go_bp_sets, stats = make_rank_vec(deg.s100a10),
                   minSize = 10, maxSize = 500, nPermSimple = 1000) |>
  as_tibble() |> arrange(padj)

gsea_ser <- fgsea(pathways = go_bp_sets, stats = make_rank_vec(deg.pai1),
                  minSize = 10, maxSize = 500, nPermSimple = 1000) |>
  as_tibble() |> arrange(padj)

write.csv(flatten_gsea(gsea_s100), file.path(out_dir, "gsea_S100A10_GO_BP.csv"),  row.names = FALSE)
write.csv(flatten_gsea(gsea_ser),  file.path(out_dir, "gsea_SERPINE1_GO_BP.csv"), row.names = FALSE)

# =============================================================================
# STEP 6: GSEA barplot (panels G and H)
# =============================================================================

pathways_s100 <- c(
  "GOBP_CYTOPLASMIC_TRANSLATION", "GOBP_PEPTIDE_BIOSYNTHETIC_PROCESS",
  "GOBP_RIBOSOME_BIOGENESIS", "GOBP_RIBOSOMAL_LARGE_SUBUNIT_BIOGENESIS",
  "GOBP_OXIDATIVE_PHOSPHORYLATION", "GOBP_AEROBIC_RESPIRATION",
  "GOBP_RESPIRATORY_ELECTRON_TRANSPORT_CHAIN", "GOBP_ATP_METABOLIC_PROCESS",
  "GOBP_GENERATION_OF_PRECURSOR_METABOLITES_AND_ENERGY",
  "GOBP_MITOCHONDRIAL_TRANSPORT", "GOBP_FATTY_ACID_BIOSYNTHETIC_PROCESS",
  "GOBP_NCRNA_PROCESSING"
)

pathways_ser <- c(
  "GOBP_COLLAGEN_FIBRIL_ORGANIZATION", "GOBP_COLLAGEN_ACTIVATED_SIGNALING_PATHWAY",
  "GOBP_PROTEOGLYCAN_METABOLIC_PROCESS", "GOBP_INTEGRIN_ACTIVATION",
  "GOBP_SKELETAL_SYSTEM_MORPHOGENESIS", "GOBP_BONE_MORPHOGENESIS",
  "GOBP_STEM_CELL_PROLIFERATION",
  "GOBP_NEGATIVE_REGULATION_OF_VASCULATURE_DEVELOPMENT",
  "GOBP_ARTERY_DEVELOPMENT", "GOBP_ARTERY_MORPHOGENESIS",
  "GOBP_REGULATION_OF_SMALL_GTPASE_MEDIATED_SIGNAL_TRANSDUCTION",
  "GOBP_NEGATIVE_REGULATION_OF_CELL_MATRIX_ADHESION"
)

clean_name <- function(x) x |> sub("^GOBP_", "", x = _) |> gsub("_", " ", x = _) |> str_to_title()

build_barplot <- function(gsea_df, pathway_ids, group_label, fill_light, fill_dark) {
  hits <- gsea_df |>
    filter(pathway %in% pathway_ids) |>
    mutate(label     = clean_name(pathway),
           log10pval = -log10(pval),
           label     = factor(label, levels = label[order(log10pval)]))

  ggplot(hits, aes(x = label, y = log10pval, fill = pval)) +
    geom_col(width = 0.72, color = NA) +
    coord_flip() +
    scale_fill_gradient(low = fill_dark, high = fill_light,
                        name = "P-value", labels = label_scientific(digits = 1),
                        guide = guide_colorbar(barheight = 4, barwidth = 0.5,
                                              reverse = TRUE)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.04))) +
    labs(title = paste0("Top Enriched Pathways — ", group_label, " cluster"),
         x = NULL, y = expression(-log[10](P~value))) +
    theme_classic(base_size = 11) +
    theme(plot.title = element_text(size = 11, face = "bold", hjust = 0.5),
          axis.text.y = element_text(size = 9))
}

p_combined <- (
  build_barplot(gsea_s100, pathways_s100, "S100A10",  "#C6DBEF", "#08306B") /
  build_barplot(gsea_ser,  pathways_ser,  "SERPINE1", "#FCBBA1", "#67000D")
) + plot_annotation(tag_levels = list(c("G", "H"))) &
  theme(plot.tag = element_text(size = 14, face = "bold"))

ggsave(file.path(out_dir, "S100A10_SERPINE1_GSEA_Barplot.pdf"),
       p_combined, width = 8, height = 10)
ggsave(file.path(out_dir, "S100A10_SERPINE1_GSEA_Barplot.png"),
       p_combined, width = 8, height = 10, dpi = 600)

cat("=== S100A10/SERPINE1 analysis complete ===\n")
