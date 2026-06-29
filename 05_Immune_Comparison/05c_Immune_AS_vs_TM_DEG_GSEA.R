# =============================================================================
# 05c_Immune_AS_vs_TM_DEG_GSEA.R
# Peri_Met scRNA-seq — Immune cell AS vs TM: DEG + GSEA + visualization
#
# Comparison : Ascites (AS) vs Tumor (TM) within each immune cell type
# Method     : Single-cell Wilcoxon (FindMarkers) → preranked fgsea GO:BP
#
# NOTE: FindMarkers is run on single cells (not pseudobulk). This does not
#   account for within-patient correlation across 10 paired donors. For a
#   publication-grade analysis, use pseudobulk (DESeq2/limma-voom on
#   per-sample aggregated counts) — see the commented block at the end.
#
# NES sign convention: positive = enriched in AS; negative = enriched in TM
#
# Key findings:
#   Shared TM signature  : translational suppression (ribosome/proteostasis)
#   Macrophage AS        : IFN-γ response, epigenetic remodelling
#   Macrophage TM        : TREM2+ lipid-associated TAM (immunosuppressive)
#   Pan-immune TM genes  : NR4A3, NR4A1, FOSB, GEM (dysfunction markers)
#
# Input  : PeriMet_scRNAseq_integrated_harmony_celltyped.rds
# Output : Immune_comparison/DEG_results/{CellType}_AS_vs_TM_*.csv
#          Immune_comparison/GSEA_results/{CellType}_AS_vs_TM_*.csv / *.xlsx
#          Immune_TM_Suppression_GSEA_Heatmap_v1.pdf/png
#          Immune_Bidirectional_GSEA_Heatmap_v2.pdf/png
#          Immune_Exhaustion_Gene_Bubble_Plot.pdf/png
#          Macrophage_AS_vs_TM_GSEA_Heatmap.pdf/png
#          Macrophage_AS_vs_TM_Gene_Bubble.pdf/png
# =============================================================================

library(Seurat)
library(tidyverse)
library(fgsea)
library(msigdbr)
library(openxlsx)

# ── USER PATHS — update before running ───────────────────────────────────────
workspace_dir <- "/data/scratch/e1404421/Peri_Met/workspace"
output_dir    <- file.path(workspace_dir, "Immune_comparison")

deg_dir  <- file.path(output_dir, "DEG_results")
gsea_dir <- file.path(output_dir, "GSEA_results")
dir.create(deg_dir,  recursive = TRUE, showWarnings = FALSE)
dir.create(gsea_dir, recursive = TRUE, showWarnings = FALSE)

# ── Cell types to analyze ────────────────────────────────────────────────────
immune_celltypes    <- c("T_cell", "NK", "Macrophage", "B_cell",
                         "Plasma_cell", "Dendritic_cell", "Mast_cell", "Neutrophil")
min_cells_per_group <- 20

# =============================================================================
# PART A: DEG + GSEA per immune cell type (AS vs TM)
# =============================================================================

integrated_obj.periMet <- readRDS(
  file.path(workspace_dir, "PeriMet_scRNAseq_integrated_harmony_celltyped.rds")
)

integrated_obj.periMet$condition <- case_when(
  grepl("_AS$", integrated_obj.periMet$ordered_name) ~ "AS",
  grepl("_TM$", integrated_obj.periMet$ordered_name) ~ "TM",
  TRUE ~ NA_character_
)

if (inherits(integrated_obj.periMet[["RNA"]], "Assay5"))
  integrated_obj.periMet <- JoinLayers(integrated_obj.periMet, assay = "RNA")

go_bp_sets <- msigdbr(species = "Homo sapiens", category = "C5", subcategory = "GO:BP") |>
  select(gs_name, gene_symbol) |> distinct() |>
  (\(df) split(df$gene_symbol, df$gs_name))()

make_rank_metric <- function(avg_log2FC, p_val_adj) {
  sign(avg_log2FC) * (-log10(pmax(p_val_adj, 1e-300)))
}

run_summary <- list()

for (ct in immune_celltypes) {

  cat(sprintf("\n=== %s ===\n", ct))

  cells_ct <- WhichCells(integrated_obj.periMet, expression = CellType == ct)
  obj_ct   <- subset(integrated_obj.periMet, cells = cells_ct)
  n_AS     <- sum(obj_ct$condition == "AS", na.rm = TRUE)
  n_TM     <- sum(obj_ct$condition == "TM", na.rm = TRUE)
  cat(sprintf("  AS: %d  |  TM: %d\n", n_AS, n_TM))

  if (n_AS < min_cells_per_group || n_TM < min_cells_per_group) {
    cat("  Skipped — insufficient cells\n"); next
  }

  Idents(obj_ct)       <- "condition"
  DefaultAssay(obj_ct) <- "RNA"

  deg_raw <- tryCatch(
    FindMarkers(obj_ct, ident.1 = "AS", ident.2 = "TM",
                test.use = "wilcox", logfc.threshold = 0, min.pct = 0.01, verbose = FALSE),
    error = function(e) { cat("  DEG error:", conditionMessage(e), "\n"); NULL }
  )
  if (is.null(deg_raw)) next

  deg_all <- deg_raw |>
    rownames_to_column("gene") |> as_tibble() |>
    mutate(rank_metric = make_rank_metric(avg_log2FC, p_val_adj)) |>
    arrange(p_val_adj, desc(abs(avg_log2FC)))

  deg_sig <- deg_all |> filter(p_val_adj < 0.05)

  write.csv(deg_all, file.path(deg_dir, paste0(ct, "_AS_vs_TM_all_DEGs.csv")),         row.names = FALSE)
  write.csv(deg_sig, file.path(deg_dir, paste0(ct, "_AS_vs_TM_significant_DEGs.csv")), row.names = FALSE)

  cat(sprintf("  DEGs: %d tested | %d sig (%d up-AS, %d up-TM)\n",
              nrow(deg_all), nrow(deg_sig),
              sum(deg_sig$avg_log2FC > 0), sum(deg_sig$avg_log2FC < 0)))

  ranked_vec <- deg_all |>
    filter(!is.na(rank_metric), !duplicated(gene)) |>
    arrange(desc(rank_metric)) |>
    (\(x) setNames(x$rank_metric, x$gene))()

  set.seed(42)
  gsea_raw <- tryCatch(
    fgsea(pathways = go_bp_sets, stats = ranked_vec,
          minSize = 10, maxSize = 500, nPermSimple = 1000),
    error = function(e) { cat("  GSEA error:", conditionMessage(e), "\n"); NULL }
  )
  if (is.null(gsea_raw)) next

  gsea_tidy <- gsea_raw |> as_tibble() |>
    mutate(leadingEdge = sapply(leadingEdge, paste, collapse = ";")) |>
    arrange(padj, desc(abs(NES)))

  write.csv(gsea_tidy, file.path(gsea_dir, paste0(ct, "_AS_vs_TM_GO_BP.csv")), row.names = FALSE)

  gsea_sig <- gsea_tidy |> filter(padj < 0.05)
  wb_sig <- createWorkbook()
  addWorksheet(wb_sig, "Sig_Pathways"); writeData(wb_sig, "Sig_Pathways", gsea_sig)
  saveWorkbook(wb_sig, file.path(gsea_dir, paste0(ct, "_AS_vs_TM_GSEA.xlsx")), overwrite = TRUE)

  cat(sprintf("  GSEA: %d sig (%d pos, %d neg)\n",
              nrow(gsea_sig),
              sum(gsea_sig$NES > 0), sum(gsea_sig$NES < 0)))

  run_summary[[ct]] <- tibble(
    cell_type = ct, n_AS = n_AS, n_TM = n_TM,
    n_deg_sig = nrow(deg_sig), n_gsea_sig = nrow(gsea_sig)
  )
}

summary_df <- bind_rows(run_summary)
write.csv(summary_df, file.path(output_dir, "Immune_AS_vs_TM_summary.csv"), row.names = FALSE)
cat("\n=== AS vs TM DEG/GSEA complete ===\n"); print(summary_df)

# =============================================================================
# PART B: Visualization — GSEA heatmaps + exhaustion bubble plot
# =============================================================================
# (Run after PART A has completed and all CSV files are written)

library(ggplot2)
library(patchwork)
library(scales)

immune_order <- c("T_cell", "NK", "B_cell", "Plasma_cell",
                  "Macrophage", "Dendritic_cell", "Mast_cell", "Neutrophil")

immune_color <- c(
  T_cell      = "#CAB2D6", NK          = "#6A3D9A",
  B_cell      = "#1F78B4", Plasma_cell = "#A6CEE3",
  Macrophage  = "#B2DF8A", Dendritic_cell = "#33A02C",
  Mast_cell   = "#AFC429", Neutrophil  = "#DADE2B"
)

immune_display <- c(
  T_cell = "T cell", NK = "NK", B_cell = "B cell",
  Plasma_cell = "Plasma\ncell", Macrophage = "Macro-\nphage",
  Dendritic_cell = "DC",        Mast_cell = "Mast\ncell",
  Neutrophil = "Neutro-\nphil"
)

read_gsea_ct <- function(ct) {
  fp <- file.path(gsea_dir, paste0(ct, "_AS_vs_TM_GO_BP.csv"))
  if (!file.exists(fp)) return(NULL)
  read.csv(fp, stringsAsFactors = FALSE) |> as_tibble() |> mutate(cell_type = ct)
}
gsea_immune <- map(immune_order, read_gsea_ct) |> compact() |> bind_rows()

read_deg_ct <- function(ct) {
  fp <- file.path(deg_dir, paste0(ct, "_AS_vs_TM_significant_DEGs.csv"))
  if (!file.exists(fp)) return(NULL)
  read.csv(fp, stringsAsFactors = FALSE) |> as_tibble() |> mutate(cell_type = ct)
}
deg_immune <- map(immune_order, read_deg_ct) |> compact() |> bind_rows()

save_fig <- function(p, name, w, h) {
  ggsave(file.path(output_dir, paste0(name, ".pdf")), p, width = w, height = h, dpi = 600)
  ggsave(file.path(output_dir, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
  cat("Saved:", name, "\n")
}

# ── Shared heatmap builder ────────────────────────────────────────────────────
build_immune_heatmap <- function(pathway_info, title_text) {
  plot_base <- gsea_immune |>
    semi_join(pathway_info, by = "pathway") |>
    select(cell_type, pathway, NES, padj) |>
    distinct(cell_type, pathway, .keep_all = TRUE)

  plot_df <- tidyr::crossing(tibble(cell_type = immune_order),
                              pathway_info |> select(pathway, pathway_label, group)) |>
    left_join(plot_base, by = c("cell_type", "pathway")) |>
    mutate(
      cell_type   = factor(cell_type,     levels = immune_order),
      pathway_ord = factor(pathway_label, levels = rev(pathway_info$pathway_label)),
      group       = factor(group,         levels = rev(unique(pathway_info$group))),
      sig_label   = case_when(
        is.na(padj)   ~ "", padj < 0.0001 ~ "****", padj < 0.001 ~ "***",
        padj < 0.01   ~ "**", padj < 0.05 ~ "*", padj < 0.25 ~ "~", TRUE ~ ""
      ),
      nes_text = if_else(is.na(NES), "", sprintf("%.2f", NES)),
      fill_val = NES
    )

  p_main <- ggplot(plot_df, aes(x = cell_type, y = pathway_ord, fill = fill_val)) +
    geom_tile(color = "white", linewidth = 0.45) +
    geom_text(aes(label = nes_text),  size = 2.0, color = "black",  vjust = -0.15) +
    geom_text(aes(label = sig_label), size = 2.4, fontface = "bold",
              color = "grey15", vjust = 1.15) +
    scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
                         midpoint = 0, limits = c(-2.5, 2.5), oob = scales::squish,
                         na.value = "grey92", name = "NES\n(+AS / -TM)") +
    scale_x_discrete(labels = immune_display) +
    facet_grid(group ~ ., scales = "free_y", space = "free_y", switch = "y") +
    labs(title = title_text,
         subtitle = "**** padj<1e-4  *** padj<0.001  ** padj<0.01  * padj<0.05  ~ padj<0.25",
         x = NULL, y = NULL) +
    theme_minimal(base_size = 10) +
    theme(axis.text.x = element_text(size = 7.5, face = "bold"),
          axis.text.y = element_text(size = 6.5),
          panel.grid  = element_blank(),
          strip.text.y.left = element_text(size = 5.8, face = "bold", angle = 0, hjust = 1),
          strip.placement   = "outside",
          panel.border      = element_rect(color = "grey75", fill = NA, linewidth = 0.35),
          legend.position   = "right",
          plot.background   = element_rect(fill = "white", color = NA))

  header_df <- tibble(cell_type = factor(immune_order, levels = immune_order),
                      label = immune_display[immune_order], y = 1L)
  p_header <- ggplot(header_df, aes(x = cell_type, y = y, fill = cell_type)) +
    geom_tile(color = "white", linewidth = 1) +
    geom_text(aes(label = label), size = 2.3, fontface = "bold",
              color = "white", lineheight = 0.85) +
    scale_fill_manual(values = immune_color, guide = "none") +
    scale_x_discrete(labels = immune_display) + theme_void()

  p_header / p_main + plot_layout(heights = c(1, 15), guides = "collect") &
    theme(legend.position = "right")
}

# TM-suppression heatmap (v1)
pathway_info_v1 <- tibble(
  pathway = c(
    "GOBP_CYTOPLASMIC_TRANSLATION", "GOBP_RIBOSOME_BIOGENESIS",
    "GOBP_RIBOSOMAL_SMALL_SUBUNIT_BIOGENESIS", "GOBP_RIBOSOMAL_LARGE_SUBUNIT_BIOGENESIS",
    "GOBP_PROTEIN_FOLDING",
    "GOBP_RRNA_METABOLIC_PROCESS", "GOBP_RIBONUCLEOPROTEIN_COMPLEX_BIOGENESIS",
    "GOBP_RIBOSOME_ASSEMBLY",
    "GOBP_PROTEASOMAL_PROTEIN_CATABOLIC_PROCESS",
    "GOBP_RESPONSE_TO_ENDOPLASMIC_RETICULUM_STRESS",
    "GOBP_REGULATION_OF_PROTEIN_CATABOLIC_PROCESS",
    "GOBP_OXIDATIVE_PHOSPHORYLATION", "GOBP_MITOCHONDRION_ORGANIZATION",
    "GOBP_CELLULAR_RESPIRATION", "GOBP_ATP_METABOLIC_PROCESS"
  ),
  pathway_label = c(
    "Cytoplasmic Translation", "Ribosome Biogenesis",
    "Ribosomal Small Subunit Biogenesis", "Ribosomal Large Subunit Biogenesis",
    "Protein Folding", "rRNA Metabolic Process",
    "Ribonucleoprotein Complex Biogenesis", "Ribosome Assembly",
    "Proteasomal Protein Catabolism", "ER Stress Response",
    "Reg. Protein Catabolism", "Oxidative Phosphorylation",
    "Mitochondrion Organization", "Cellular Respiration", "ATP Metabolic Process"
  ),
  group = c(
    rep("Shared: Translation & Ribosome",  5),
    rep("Shared: RNA Biogenesis",           3),
    rep("Proteostasis (Mast + Lymphocyte)", 3),
    rep("Mast Cell: Mitochondrial Metab.",  4)
  )
)

save_fig(build_immune_heatmap(pathway_info_v1,
                               "Immune Cell Suppression in TM — TM-enriched Pathways (GO:BP)"),
         "Immune_TM_Suppression_GSEA_Heatmap_v1", w = 8, h = 9)

# Pan-immune exhaustion gene bubble plot
exhaustion_genes <- c("NR4A3", "NR4A1", "FOSB", "GEM")

bubble_df <- tidyr::crossing(tibble(cell_type = immune_order),
                              tibble(gene = exhaustion_genes)) |>
  left_join(
    deg_immune |>
      filter(gene %in% exhaustion_genes) |>
      select(cell_type, gene, avg_log2FC, p_val_adj) |>
      distinct(cell_type, gene, .keep_all = TRUE),
    by = c("cell_type", "gene")
  ) |>
  mutate(
    cell_type  = factor(cell_type, levels = immune_order),
    gene       = factor(gene,      levels = rev(exhaustion_genes)),
    is_sig     = !is.na(p_val_adj),
    neg_log10p = case_when(!is_sig ~ NA_real_, p_val_adj == 0 ~ 300,
                           TRUE ~ -log10(p_val_adj))
  )

p_bubble <- ggplot(bubble_df, aes(x = cell_type, y = gene)) +
  geom_point(data = filter(bubble_df, !is_sig), size = 1.5,
             shape = 21, fill = "grey88", color = "grey72", stroke = 0.3) +
  geom_point(data = filter(bubble_df, is_sig),
             aes(size = neg_log10p, fill = avg_log2FC),
             shape = 21, color = "grey20", stroke = 0.45) +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
                       midpoint = 0, limits = c(-7, 7), oob = scales::squish,
                       name = "avg log2FC\n(+AS / -TM)") +
  scale_size_continuous(range = c(1.5, 9), name = "-log10(padj)",
                        breaks = c(50, 100, 200, 300), labels = c("50", "100", "200", "≥300")) +
  scale_x_discrete(labels = immune_display) +
  labs(title    = "Pan-immune TM Dysfunction Gene Signature: AS vs TM",
       subtitle = "Blue = higher in TM (dysfunction marker) | Grey = not significant",
       x = NULL, y = NULL) +
  theme_minimal(base_size = 10) +
  theme(axis.text.x = element_text(size = 8, face = "bold"),
        axis.text.y = element_text(size = 10, face = "italic"),
        panel.border = element_rect(color = "grey75", fill = NA, linewidth = 0.35),
        legend.position = "right",
        plot.background = element_rect(fill = "white", color = NA))

save_fig(p_bubble, "Immune_Exhaustion_Gene_Bubble_Plot", w = 7, h = 5)

cat("\n=== Immune comparison visualization complete ===\n")
