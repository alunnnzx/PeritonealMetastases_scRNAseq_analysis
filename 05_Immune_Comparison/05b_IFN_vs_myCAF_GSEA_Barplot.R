# =============================================================================
# 05b_IFN_vs_myCAF_GSEA_Barplot.R
# Peri_Met scRNA-seq — Direct DEG + GSEA: IFN_CAF vs myCAF
#
# One FindMarkers run (ident.1 = IFN_CAF, ident.2 = myCAF) → one ranked
# gene list → one fgsea run. Positive NES = enriched in IFN_CAF;
# negative NES = enriched in myCAF.
#
# Barplot G = IFN_CAF-enriched pathways (blue)
# Barplot H = myCAF-enriched pathways   (red)
#
# Key biology:
#   IFN_CAF: S100A10/ANXA2 (fibrinolytic platform) + IFN-stimulated genes
#            → metabolic (OXPHOS, translation) + antigen presentation
#   myCAF  : SERPINE1/ACTA2/LOXL2 → TGF-β, collagen, ECM, Wnt co-signaling
#
# Input  : PeriMet_scRNAseq_zoominCAF_SCT_RPCA_celltyped.rds
# Output : IFN_vs_myCAF_all_DEGs.csv
#          IFN_vs_myCAF_significant_DEGs.csv
#          IFN_vs_myCAF_GO_BP.csv
#          IFN_vs_myCAF_GSEA_Barplot.pdf/png
# =============================================================================

library(Seurat)
library(fgsea)
library(msigdbr)
library(ggplot2)
library(patchwork)
library(tidyverse)
library(scales)

# ── USER PATHS — update before running ───────────────────────────────────────
workspace_dir <- "/data/scratch/e1404421/Peri_Met/workspace"
caf_dir       <- file.path(workspace_dir, "zoomin_CAF")
out_dir       <- caf_dir

# =============================================================================
# STEP 1: Load CAF object and join layers
# =============================================================================

integrated_obj.sub <- readRDS(
  file.path(caf_dir, "PeriMet_scRNAseq_zoominCAF_SCT_RPCA_celltyped.rds")
)

if (inherits(integrated_obj.sub[["RNA"]], "Assay5")) {
  message("Joining RNA layers (Seurat V5)...")
  integrated_obj.sub <- JoinLayers(integrated_obj.sub, assay = "RNA")
}
Idents(integrated_obj.sub) <- "CellType.caf"

# =============================================================================
# STEP 2: FindMarkers — IFN_CAF vs myCAF
# =============================================================================

message("Running FindMarkers: IFN_CAF vs myCAF ...")
deg <- FindMarkers(
  integrated_obj.sub,
  ident.1         = "IFN_CAF",
  ident.2         = "myCAF",
  logfc.threshold = 0,
  min.pct         = 0.01,
  assay           = "RNA",
  test.use        = "wilcox"
)
deg$gene <- rownames(deg)

write.csv(deg, file.path(out_dir, "IFN_vs_myCAF_all_DEGs.csv"), row.names = FALSE)
write.csv(deg[deg$p_val_adj < 0.05, ],
          file.path(out_dir, "IFN_vs_myCAF_significant_DEGs.csv"), row.names = FALSE)

message(sprintf("Tested %d genes | sig (padj<0.05): %d IFN_CAF-enriched, %d myCAF-enriched",
                nrow(deg),
                sum(deg$p_val_adj < 0.05 & deg$avg_log2FC > 0, na.rm = TRUE),
                sum(deg$p_val_adj < 0.05 & deg$avg_log2FC < 0, na.rm = TRUE)))

# =============================================================================
# STEP 3: GSEA
# =============================================================================

go_bp_sets <- msigdbr(species = "Homo sapiens", category = "C5", subcategory = "GO:BP") |>
  select(gs_name, gene_symbol) |>
  (\(df) split(df$gene_symbol, df$gs_name))()

deg$p_val_adj_safe <- pmax(deg$p_val_adj, 1e-300)
rank_vec <- sort(
  setNames(sign(deg$avg_log2FC) * -log10(deg$p_val_adj_safe), deg$gene),
  decreasing = TRUE
)

message("Running fgsea...")
gsea <- fgsea(pathways = go_bp_sets, stats = rank_vec,
              minSize = 10, maxSize = 500, nPermSimple = 1000) |>
  as_tibble() |>
  arrange(padj) |>
  mutate(leadingEdge = sapply(leadingEdge, paste, collapse = ";"))

write.csv(gsea, file.path(out_dir, "IFN_vs_myCAF_GO_BP.csv"), row.names = FALSE)

message(sprintf("IFN_CAF enriched (NES>0, padj<0.05): %d",
                sum(gsea$NES > 0 & gsea$padj < 0.05, na.rm = TRUE)))
message(sprintf("myCAF   enriched (NES<0, padj<0.05): %d",
                sum(gsea$NES < 0 & gsea$padj < 0.05, na.rm = TRUE)))

# =============================================================================
# STEP 4: Barplot (panels G and H)
# =============================================================================

pathways_ifn <- c(
  "GOBP_CYTOPLASMIC_TRANSLATION", "GOBP_RIBOSOME_BIOGENESIS",
  "GOBP_AEROBIC_RESPIRATION", "GOBP_OXIDATIVE_PHOSPHORYLATION",
  "GOBP_PROTON_TRANSMEMBRANE_TRANSPORT", "GOBP_ELECTRON_TRANSPORT_CHAIN",
  "GOBP_ATP_METABOLIC_PROCESS", "GOBP_DETOXIFICATION",
  "GOBP_GLUTATHIONE_METABOLIC_PROCESS",
  "GOBP_ANTIGEN_PROCESSING_AND_PRESENTATION_OF_PEPTIDE_ANTIGEN",
  "GOBP_HUMORAL_IMMUNE_RESPONSE", "GOBP_NEGATIVE_REGULATION_OF_VIRAL_PROCESS"
)

pathways_myo <- c(
  "GOBP_RESPONSE_TO_TRANSFORMING_GROWTH_FACTOR_BETA",
  "GOBP_TRANSFORMING_GROWTH_FACTOR_BETA_RECEPTOR_SIGNALING_PATHWAY",
  "GOBP_COLLAGEN_FIBRIL_ORGANIZATION", "GOBP_EPITHELIAL_TO_MESENCHYMAL_TRANSITION",
  "GOBP_CANONICAL_WNT_SIGNALING_PATHWAY", "GOBP_NON_CANONICAL_WNT_SIGNALING_PATHWAY",
  "GOBP_CELL_CELL_SIGNALING_BY_WNT", "GOBP_SKELETAL_SYSTEM_MORPHOGENESIS",
  "GOBP_SMALL_GTPASE_MEDIATED_SIGNAL_TRANSDUCTION",
  "GOBP_MUSCLE_CONTRACTION", "GOBP_WOUND_HEALING",
  "GOBP_AMEBOIDAL_TYPE_CELL_MIGRATION"
)

clean_name <- function(x) {
  x |> sub("^GOBP_", "", x = _) |> gsub("_", " ", x = _) |> stringr::str_to_title()
}

build_barplot <- function(gsea_df, pathway_ids, nes_dir, group_label, fill_light, fill_dark) {
  hits <- gsea_df |>
    filter(pathway %in% pathway_ids,
           if (nes_dir == "pos") NES > 0 else NES < 0) |>
    mutate(label     = clean_name(pathway),
           log10pval = -log10(pval),
           label     = factor(label, levels = label[order(log10pval)]))

  ggplot(hits, aes(x = label, y = log10pval, fill = pval)) +
    geom_col(width = 0.72, color = NA) +
    coord_flip() +
    scale_fill_gradient(low = fill_dark, high = fill_light,
                        name = "P-value", labels = label_scientific(digits = 1),
                        guide = guide_colorbar(barheight = 4, barwidth = 0.5, reverse = TRUE)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.04))) +
    labs(title = paste0("Top Enriched Pathways — ", group_label, " cluster"),
         x = NULL, y = expression(-log[10](P~value))) +
    theme_classic(base_size = 11) +
    theme(plot.title = element_text(size = 11, face = "bold", hjust = 0.5),
          axis.text.y = element_text(size = 9))
}

p_combined <- (
  build_barplot(gsea, pathways_ifn, "pos", "IFN_CAF", "#C6DBEF", "#08306B") /
  build_barplot(gsea, pathways_myo, "neg", "myCAF",   "#FCBBA1", "#67000D")
) + plot_annotation(tag_levels = list(c("G", "H"))) &
  theme(plot.tag = element_text(size = 14, face = "bold"))

ggsave(file.path(out_dir, "IFN_vs_myCAF_GSEA_Barplot.pdf"),
       p_combined, width = 8, height = 10)
ggsave(file.path(out_dir, "IFN_vs_myCAF_GSEA_Barplot.png"),
       p_combined, width = 8, height = 10, dpi = 600)

message("Done: IFN_vs_myCAF_GSEA_Barplot.pdf / .png")
