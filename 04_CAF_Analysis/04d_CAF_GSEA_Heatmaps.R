# =============================================================================
# 04d_CAF_GSEA_Heatmaps.R
# Peri_Met scRNA-seq — CAF subtype GSEA heatmaps and gene bubble plots
#
# Generates three figures:
#   Fig 1: GO:BP GSEA heatmap — all 7 CAF subtypes (7 clusters × 28 pathways)
#   Fig 2: S100A10 vs SERPINE1 focused GSEA heatmap (pathway context)
#   Fig 3: Gene bubble plot — S100A10+ vs SERPINE1+ axis markers
#
# NES sign convention: positive NES = enriched in that cluster vs other CAF cells
#
# Input  : {gsea_dir}/{cluster}_GO_BP.csv   (7 files: clusters 0,1,2,3,4,5,7)
#          {deg_dir}/{cluster}_significant_DEGs.csv
# Output : Peri_Met_CAF_Subcluster_GSEA_GO_BP_Heatmap.pdf/png
#          CAF_S100A10_SERPINE1_GSEA_Heatmap.pdf/png
#          CAF_S100A10_SERPINE1_Gene_Bubble.pdf/png
# =============================================================================

library(tidyverse)
library(ggplot2)
library(patchwork)
library(scales)

# ── USER PATHS — update before running ───────────────────────────────────────
workspace_dir <- "/data/scratch/e1404421/Peri_Met/workspace"
caf_dir       <- file.path(workspace_dir, "zoomin_CAF")
gsea_dir      <- file.path(caf_dir, "Unbiased_cluster", "Cluster_GSEA_results")
deg_dir       <- file.path(caf_dir, "Unbiased_cluster", "Cluster_DEG_results")
output_dir    <- file.path(caf_dir, "Unbiased_cluster")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# ── CAF subtype mapping and display order ─────────────────────────────────────
caf_subtype_vec <- c(
  "0" = "iCAF", "1" = "myCAF",  "2" = "IFN_CAF",
  "3" = "YAP_CAF", "4" = "BM_CAF", "5" = "imCAF", "7" = "dCAF"
)

caf_display_order <- c("dCAF", "myCAF", "BM_CAF", "iCAF", "YAP_CAF", "IFN_CAF", "imCAF")

file_keys <- names(caf_subtype_vec)[
  order(match(unname(caf_subtype_vec), caf_display_order), as.integer(names(caf_subtype_vec)))
]

caf_color <- c(
  dCAF    = "#E6550D", myCAF   = "#B10026", BM_CAF  = "#FD8D3C",
  iCAF    = "#74C476", YAP_CAF = "#9E9AC8", IFN_CAF = "#2171B5", imCAF = "#016C59"
)

# ── Load GSEA and DEG data ────────────────────────────────────────────────────
read_gsea <- function(key) {
  fp <- file.path(gsea_dir, paste0(key, "_GO_BP.csv"))
  if (!file.exists(fp)) { warning("Missing: ", fp); return(NULL) }
  read.csv(fp, stringsAsFactors = FALSE) |> as_tibble() |> mutate(file_key = key)
}
gsea_all <- map(file_keys, read_gsea) |> compact() |> bind_rows()

read_deg <- function(key) {
  fp <- file.path(deg_dir, paste0(key, "_significant_DEGs.csv"))
  if (!file.exists(fp)) { warning("Missing: ", fp); return(NULL) }
  read.csv(fp, stringsAsFactors = FALSE) |> as_tibble() |> mutate(file_key = key)
}
deg_all <- map(file_keys, read_deg) |> compact() |> bind_rows() |>
  mutate(caf_type = caf_subtype_vec[file_key])

save_fig <- function(p, base_name, w, h) {
  ggsave(file.path(output_dir, paste0(base_name, ".pdf")), p, width = w, height = h, dpi = 600)
  ggsave(file.path(output_dir, paste0(base_name, ".png")), p, width = w, height = h, dpi = 300)
  cat("Saved:", base_name, "\n")
}

# =============================================================================
# FIG 1: Full CAF subtype GO:BP heatmap (28 pathways)
# =============================================================================

pathway_info_full <- tibble(
  pathway = c(
    "GOBP_COLLAGEN_METABOLIC_PROCESS", "GOBP_COLLAGEN_BIOSYNTHETIC_PROCESS",
    "GOBP_REGULATION_OF_COLLAGEN_METABOLIC_PROCESS", "GOBP_EXTERNAL_ENCAPSULATING_STRUCTURE_ORGANIZATION",
    "GOBP_COLLAGEN_FIBRIL_ORGANIZATION", "GOBP_WOUND_HEALING",
    "GOBP_SUPRAMOLECULAR_FIBER_ORGANIZATION", "GOBP_RESPONSE_TO_WOUNDING",
    "GOBP_REGULATION_OF_EXTRACELLULAR_MATRIX_ORGANIZATION", "GOBP_CELL_MATRIX_ADHESION",
    "GOBP_BIOLOGICAL_ADHESION", "GOBP_MEMBRANE_LIPID_METABOLIC_PROCESS",
    "GOBP_AMINOGLYCAN_BIOSYNTHETIC_PROCESS", "GOBP_SPHINGOLIPID_METABOLIC_PROCESS",
    "GOBP_STEROL_HOMEOSTASIS", "GOBP_REGULATION_OF_EXOCYTOSIS",
    "GOBP_MRNA_PROCESSING", "GOBP_RNA_SPLICING",
    "GOBP_HISTONE_METHYLATION", "GOBP_PEPTIDYL_LYSINE_MODIFICATION",
    "GOBP_PROTON_TRANSMEMBRANE_TRANSPORT", "GOBP_CELLULAR_TRANSITION_METAL_ION_HOMEOSTASIS",
    "GOBP_ATP_METABOLIC_PROCESS", "GOBP_DETOXIFICATION",
    "GOBP_REGULATION_OF_IMMUNE_RESPONSE", "GOBP_TOLL_LIKE_RECEPTOR_SIGNALING_PATHWAY",
    "GOBP_PHAGOCYTOSIS", "GOBP_PATTERN_RECOGNITION_RECEPTOR_SIGNALING_PATHWAY"
  ),
  pathway_label = c(
    "Collagen Metabolic Process", "Collagen Biosynthetic Process",
    "Reg. Collagen Metabolic Process", "Encapsulating Structure Org.",
    "Collagen Fibril Organization", "Wound Healing",
    "Supramolecular Fiber Org.", "Response to Wounding",
    "Reg. ECM Organization", "Cell-Matrix Adhesion",
    "Biological Adhesion", "Membrane Lipid Metabolism",
    "Aminoglycan Biosynthesis", "Sphingolipid Metabolism",
    "Sterol Homeostasis", "Regulation of Exocytosis",
    "mRNA Processing", "RNA Splicing",
    "Histone Methylation", "Peptidyl-lysine Modification",
    "Proton Transmembrane Transport", "Transition Metal Ion Homeostasis",
    "ATP Metabolic Process", "Detoxification",
    "Regulation of Immune Response", "TLR Signaling Pathway",
    "Phagocytosis", "Pattern Recognition Receptor Signaling"
  ),
  category = c(
    rep("dCAF",    4), rep("myCAF",   4), rep("BM_CAF",  4),
    rep("iCAF",    4), rep("YAP_CAF", 4), rep("IFN_CAF", 4), rep("imCAF",   4)
  ),
  target_subtype = c(
    rep("dCAF",    4), rep("myCAF",   4), rep("BM_CAF",  4),
    rep("iCAF",    4), rep("YAP_CAF", 4), rep("IFN_CAF", 4), rep("imCAF",   4)
  )
)

build_heatmap <- function(pathway_info, gsea_data, file_key_vec,
                           subtype_vec, color_vec, display_order,
                           title_text, fig_w = 9, fig_h = 14, out_name) {

  plot_base <- gsea_data |>
    semi_join(pathway_info, by = "pathway") |>
    select(file_key, pathway, NES, padj) |>
    distinct(file_key, pathway, .keep_all = TRUE)

  full_grid <- tidyr::crossing(
    tibble(file_key = file_key_vec),
    pathway_info |> select(pathway, pathway_label, category, target_subtype)
  )

  plot_df <- full_grid |>
    left_join(plot_base, by = c("file_key", "pathway")) |>
    mutate(
      file_key    = factor(file_key,      levels = file_key_vec),
      pathway_ord = factor(pathway_label, levels = rev(pathway_info$pathway_label)),
      category    = factor(category,      levels = rev(unique(pathway_info$category)))
    ) |>
    mutate(
      sig_label = case_when(
        is.na(padj)   ~ "", padj < 0.0001 ~ "****", padj < 0.001 ~ "***",
        padj < 0.01   ~ "**", padj < 0.05 ~ "*", padj < 0.25 ~ "~", TRUE ~ ""
      ),
      nes_text = if_else(is.na(NES), "", sprintf("%.2f", NES)),
      fill_val = NES
    )

  subtype_short <- c(dCAF = "dCAF", myCAF = "myCAF", BM_CAF = "BM",
                     iCAF = "iCAF", YAP_CAF = "YAP", IFN_CAF = "IFN", imCAF = "imCAF")
  cluster_labels <- setNames(
    paste0("C", file_key_vec, "\n", subtype_short[subtype_vec[file_key_vec]]),
    file_key_vec
  )

  p_main <- ggplot(plot_df, aes(x = file_key, y = pathway_ord, fill = fill_val)) +
    geom_tile(color = "white", linewidth = 0.5) +
    geom_text(aes(label = nes_text),  size = 2.1, color = "black",  vjust = -0.15) +
    geom_text(aes(label = sig_label), size = 2.5, fontface = "bold",
              color = "grey15", vjust = 1.15) +
    scale_fill_gradient2(
      low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
      midpoint = 0, limits = c(-3, 3), oob = scales::squish, na.value = "grey92",
      name = "NES",
      guide = guide_colorbar(barwidth = 1, barheight = 10,
                             title.position = "top", title.hjust = 0.5)
    ) +
    scale_x_discrete(labels = cluster_labels[levels(plot_df$file_key)]) +
    facet_grid(category ~ ., scales = "free_y", space = "free_y", switch = "y") +
    labs(title = title_text, x = NULL, y = NULL,
         subtitle = "**** padj<1e-4  *** padj<0.001  ** padj<0.01  * padj<0.05  ~ padj<0.25") +
    theme_minimal(base_size = 10) +
    theme(
      plot.title        = element_text(hjust = 0.5, face = "bold", size = 11),
      plot.subtitle     = element_text(hjust = 0.5, size = 7, color = "grey35"),
      axis.text.x       = element_text(size = 8, face = "bold", lineheight = 0.85),
      axis.text.y       = element_text(size = 7, hjust = 1),
      panel.grid        = element_blank(),
      strip.text.y.left = element_text(size = 7, face = "bold", angle = 0, hjust = 1),
      strip.placement   = "outside",
      panel.border      = element_rect(color = "grey75", fill = NA, linewidth = 0.35),
      legend.position   = "right",
      plot.background   = element_rect(fill = "white", color = NA)
    )

  header_df <- tibble(
    file_key = factor(file_key_vec, levels = file_key_vec),
    sub_type = subtype_vec[file_key_vec],
    label    = cluster_labels[file_key_vec],
    y        = 1L
  )
  p_header <- ggplot(header_df, aes(x = file_key, y = y, fill = sub_type)) +
    geom_tile(color = "white", linewidth = 1) +
    geom_text(aes(label = label), size = 2.6, fontface = "bold",
              color = "white", lineheight = 0.85) +
    scale_fill_manual(values = color_vec, guide = "none") +
    theme_void()

  p_combined <- p_header / p_main +
    plot_layout(heights = c(1, 28), guides = "collect") &
    theme(legend.position = "right")

  save_fig(p_combined, out_name, w = fig_w, h = fig_h + 1)
}

build_heatmap(
  pathway_info  = pathway_info_full,
  gsea_data     = gsea_all,
  file_key_vec  = file_keys,
  subtype_vec   = caf_subtype_vec,
  color_vec     = caf_color,
  display_order = caf_display_order,
  title_text    = "Peri_Met — CAF Subcluster GO-BP GSEA Heatmap",
  out_name      = "Peri_Met_CAF_Subcluster_GSEA_GO_BP_Heatmap"
)

# =============================================================================
# FIG 2 & 3: S100A10 vs SERPINE1 focused heatmap + gene bubble plot
# =============================================================================

caf_order <- c("myCAF", "IFN_CAF", "dCAF", "BM_CAF", "iCAF", "YAP_CAF", "imCAF")
caf_keys  <- names(caf_subtype_vec)[match(caf_order, caf_subtype_vec)]

pathway_info_focus <- tibble(
  pathway = c(
    "GOBP_COLLAGEN_FIBRIL_ORGANIZATION", "GOBP_WOUND_HEALING",
    "GOBP_SUPRAMOLECULAR_FIBER_ORGANIZATION", "GOBP_RESPONSE_TO_WOUNDING",
    "GOBP_PROTON_TRANSMEMBRANE_TRANSPORT", "GOBP_CELLULAR_TRANSITION_METAL_ION_HOMEOSTASIS",
    "GOBP_DETOXIFICATION", "GOBP_ATP_METABOLIC_PROCESS",
    "GOBP_COLLAGEN_METABOLIC_PROCESS", "GOBP_COLLAGEN_BIOSYNTHETIC_PROCESS",
    "GOBP_EXTERNAL_ENCAPSULATING_STRUCTURE_ORGANIZATION",
    "GOBP_IMMUNE_RESPONSE", "GOBP_LYMPHOCYTE_ACTIVATION",
    "GOBP_TOLL_LIKE_RECEPTOR_SIGNALING_PATHWAY", "GOBP_PHAGOCYTOSIS",
    "GOBP_MRNA_PROCESSING", "GOBP_RNA_SPLICING", "GOBP_HISTONE_METHYLATION"
  ),
  pathway_label = c(
    "Collagen Fibril Organization", "Wound Healing",
    "Supramolecular Fiber Organization", "Response to Wounding",
    "Proton Transmembrane Transport", "Transition Metal Ion Homeostasis",
    "Detoxification", "ATP Metabolic Process",
    "Collagen Metabolic Process", "Collagen Biosynthetic Process",
    "Encapsulating Structure Org.",
    "Immune Response", "Lymphocyte Activation",
    "TLR Signaling Pathway", "Phagocytosis",
    "mRNA Processing", "RNA Splicing", "Histone Methylation"
  ),
  group = c(
    rep("myCAF: ECM Deposition",         4),
    rep("IFN_CAF: Metabolic Homeostasis", 4),
    rep("dCAF: Collagen Synthesis",       3),
    rep("imCAF: Immune Response",         4),
    rep("YAP_CAF: Epigenetic Plasticity", 3)
  )
)

# Build focused heatmap (reuse full heatmap function with simpler layout)
plot_base_f <- gsea_all |>
  semi_join(pathway_info_focus, by = "pathway") |>
  select(file_key, pathway, NES, padj) |>
  distinct(file_key, pathway, .keep_all = TRUE)

full_grid_f <- tidyr::crossing(
  tibble(file_key = caf_keys),
  pathway_info_focus |> select(pathway, pathway_label, group)
) |>
  left_join(plot_base_f, by = c("file_key", "pathway")) |>
  mutate(
    caf_type    = caf_subtype_vec[file_key],
    caf_type    = factor(caf_type, levels = caf_order),
    pathway_ord = factor(pathway_label, levels = rev(pathway_info_focus$pathway_label)),
    group       = factor(group, levels = rev(unique(pathway_info_focus$group)))
  ) |>
  mutate(
    sig_label = case_when(
      is.na(padj)  ~ "", padj < 0.0001 ~ "****", padj < 0.001 ~ "***",
      padj < 0.01  ~ "**", padj < 0.05 ~ "*", padj < 0.25 ~ "~", TRUE ~ ""
    ),
    nes_text = if_else(is.na(NES), "", sprintf("%.2f", NES)),
    fill_val = NES
  )

p_focus_heatmap <- ggplot(full_grid_f, aes(x = caf_type, y = pathway_ord, fill = fill_val)) +
  geom_tile(color = "white", linewidth = 0.45) +
  geom_text(aes(label = nes_text),  size = 2.0, color = "black",  vjust = -0.15) +
  geom_text(aes(label = sig_label), size = 2.4, fontface = "bold",
            color = "grey15", vjust = 1.15) +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
                       midpoint = 0, limits = c(-3, 3), oob = scales::squish,
                       na.value = "grey92", name = "NES") +
  facet_grid(group ~ ., scales = "free_y", space = "free_y", switch = "y") +
  labs(title = "CAF Subtype Pathway Landscape — S100A10 vs SERPINE1 Context (GO:BP)",
       subtitle = "SERPINE1+ group: myCAF  |  S100A10+ group: IFN_CAF",
       x = NULL, y = NULL) +
  theme_minimal(base_size = 10) +
  theme(axis.text.x = element_text(size = 7.5, face = "bold"),
        panel.grid  = element_blank(),
        strip.text.y.left = element_text(size = 6, face = "bold", angle = 0, hjust = 1),
        strip.placement   = "outside",
        panel.border      = element_rect(color = "grey75", fill = NA, linewidth = 0.35),
        legend.position   = "right",
        plot.background   = element_rect(fill = "white", color = NA))

save_fig(p_focus_heatmap, "CAF_S100A10_SERPINE1_GSEA_Heatmap", w = 8, h = 11)

# Gene bubble plot
bubble_genes <- c(
  "S100A10", "ANXA2", "S100A6", "MX1", "HLA-DRA", "CD74",
  "SERPINE1", "ACTA2", "SPARC", "POSTN", "COL1A1",
  "S100A4", "FN1", "PLAU",
  "MERTK", "PDGFRA", "MMP2", "CXCL12", "PLAUR"
)

bubble_df <- tidyr::crossing(
  tibble(caf_type = caf_order),
  tibble(gene = bubble_genes)
) |>
  left_join(
    deg_all |>
      filter(gene %in% bubble_genes) |>
      select(caf_type, gene, avg_log2FC, p_val_adj) |>
      distinct(caf_type, gene, .keep_all = TRUE),
    by = c("caf_type", "gene")
  ) |>
  mutate(
    caf_type   = factor(caf_type, levels = caf_order),
    gene       = factor(gene,     levels = rev(bubble_genes)),
    is_sig     = !is.na(p_val_adj),
    neg_log10p = if_else(is_sig & p_val_adj > 0, -log10(p_val_adj),
                         if_else(is_sig, 300, NA_real_))
  )

p_bubble <- ggplot(bubble_df, aes(x = caf_type, y = gene)) +
  geom_point(data = filter(bubble_df, !is_sig), size = 1.5,
             shape = 21, fill = "grey88", color = "grey72", stroke = 0.3) +
  geom_point(data = filter(bubble_df, is_sig),
             aes(size = neg_log10p, fill = avg_log2FC),
             shape = 21, color = "grey20", stroke = 0.45) +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
                       midpoint = 0, limits = c(-8, 8), oob = scales::squish,
                       name = "avg log2FC") +
  scale_size_continuous(range = c(1.5, 9), name = "-log10(padj)") +
  labs(title = "CAF Subtype Gene Markers: S100A10 vs SERPINE1 Axis",
       subtitle = "Significant DEGs (padj < 0.05) | Red = enriched, Blue = depleted",
       x = NULL, y = NULL) +
  theme_minimal(base_size = 10) +
  theme(axis.text.x = element_text(size = 8, face = "bold"),
        axis.text.y = element_text(size = 8.5, face = "italic"),
        panel.border = element_rect(color = "grey75", fill = NA, linewidth = 0.35),
        legend.position = "right",
        plot.background = element_rect(fill = "white", color = NA))

save_fig(p_bubble, "CAF_S100A10_SERPINE1_Gene_Bubble", w = 7, h = 9)
cat("=== CAF GSEA heatmaps complete ===\n")
