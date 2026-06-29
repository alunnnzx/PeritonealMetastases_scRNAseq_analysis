# =============================================================================
# 06c_Macrophage_GSEA_Heatmap.R
# Peri_Met scRNA-seq — Macrophage subtype GO:BP GSEA heatmap
#
# DEG + GSEA per macrophage cluster uses the same pipeline as
# 04c_CAF_DEG_GSEA.R — run that script first with the macrophage object.
#
# This script builds the GSEA heatmap from the output CSV files.
# 8 clean clusters (C2, C8, C1, C5, C3, C4, C9, C10) — 24 curated pathways.
#
# Input  : {gsea_dir}/{cluster}_GO_BP.csv  (8 files)
# Output : Macrophage_Subtype_GSEA_GO_BP_Heatmap.pdf/png
#          Macrophage_AS_vs_TM_GSEA_Heatmap.pdf/png
#          Macrophage_AS_vs_TM_Gene_Bubble.pdf/png
# =============================================================================

library(tidyverse)
library(ggplot2)
library(patchwork)
library(scales)

# ── USER PATHS — update before running ───────────────────────────────────────
workspace_dir <- "/data/scratch/e1404421/Peri_Met/workspace"
mac_dir       <- file.path(workspace_dir, "zoomin_Macrophage")
gsea_dir      <- file.path(mac_dir, "Unbiased_cluster", "Cluster_GSEA_results")
output_dir    <- file.path(mac_dir, "Unbiased_cluster")
imm_gsea_dir  <- file.path(workspace_dir, "Immune_comparison", "GSEA_results")
imm_deg_dir   <- file.path(workspace_dir, "Immune_comparison", "DEG_results")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# ── Macrophage subtype mapping ────────────────────────────────────────────────
mac_subtype_vec <- c(
  "1"  = "ECM_Mac",   "2"  = "CL_Mono",   "3"  = "TREM2_TAM",
  "4"  = "Tol_TAM",   "5"  = "Res_Mac",   "8"  = "NC_Mono",
  "9"  = "Inflam_Mac","10" = "IFN_Mac"
)
mac_display_order <- c("CL_Mono", "NC_Mono", "ECM_Mac", "Res_Mac",
                       "TREM2_TAM", "Tol_TAM", "Inflam_Mac", "IFN_Mac")

file_keys <- names(mac_subtype_vec)[
  order(match(unname(mac_subtype_vec), mac_display_order))
]

mac_color <- c(
  CL_Mono    = "#E6550D", NC_Mono    = "#FDAE6B",
  ECM_Mac    = "#74C476", Res_Mac    = "#006D2C",
  TREM2_TAM  = "#67001F", Tol_TAM    = "#756BB1",
  Inflam_Mac = "#E31A1C", IFN_Mac    = "#2171B5"
)

subtype_short <- c(CL_Mono = "CL\nMono", NC_Mono = "NC\nMono",
                   ECM_Mac = "ECM\nMac", Res_Mac = "Res\nMac",
                   TREM2_TAM = "TREM2\nTAM", Tol_TAM = "Tol\nTAM",
                   Inflam_Mac = "Inflam\nMac", IFN_Mac = "IFN\nMac")

# ── Load GSEA data ────────────────────────────────────────────────────────────
read_one <- function(key) {
  fp <- file.path(gsea_dir, paste0(key, "_GO_BP.csv"))
  if (!file.exists(fp)) { warning("Missing: ", fp); return(NULL) }
  read.csv(fp) |> as_tibble() |> mutate(file_key = key)
}
gsea_all <- map(file_keys, read_one) |> compact() |> bind_rows()
cat(sprintf("Loaded %d GSEA rows from %d cluster files.\n",
            nrow(gsea_all), n_distinct(gsea_all$file_key)))

save_fig <- function(p, name, w, h) {
  ggsave(file.path(output_dir, paste0(name, ".pdf")), p, width = w, height = h, dpi = 600)
  ggsave(file.path(output_dir, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
  cat("Saved:", name, "\n")
}

# ── Curated pathway panel (24 pathways × 8 subtypes) ────────────────────────
pathway_info <- tibble(
  pathway = c(
    "GOBP_CYTOPLASMIC_TRANSLATION",
    "GOBP_PYRIMIDINE_CONTAINING_COMPOUND_METABOLIC_PROCESS",
    "GOBP_POSITIVE_REGULATION_OF_REACTIVE_OXYGEN_SPECIES_METABOLIC_PROCESS",
    "GOBP_CELL_SUBSTRATE_JUNCTION_ORGANIZATION",
    "GOBP_COLLAGEN_METABOLIC_PROCESS",
    "GOBP_CELL_MATRIX_ADHESION",
    "GOBP_STEROL_METABOLIC_PROCESS",
    "GOBP_RECEPTOR_MEDIATED_ENDOCYTOSIS",
    "GOBP_LIPID_LOCALIZATION",
    "GOBP_SMALL_MOLECULE_BIOSYNTHETIC_PROCESS",
    "GOBP_AEROBIC_RESPIRATION",
    "GOBP_ANTIGEN_PROCESSING_AND_PRESENTATION_OF_PEPTIDE_ANTIGEN",
    "GOBP_REGULATION_OF_LIPID_LOCALIZATION",
    "GOBP_B_CELL_MEDIATED_IMMUNITY",
    "GOBP_COMPLEMENT_ACTIVATION",
    "GOBP_LIPOPROTEIN_METABOLIC_PROCESS",
    "GOBP_CELLULAR_RESPONSE_TO_MOLECULE_OF_BACTERIAL_ORIGIN",
    "GOBP_RESPONSE_TO_INTERLEUKIN_1",
    "GOBP_NEUTROPHIL_CHEMOTAXIS",
    "GOBP_RESPONSE_TO_INTERFERON_GAMMA",
    "GOBP_DEFENSE_RESPONSE_TO_SYMBIONT",
    "GOBP_RESPONSE_TO_VIRUS",
    "GOBP_RESPONSE_TO_TYPE_I_INTERFERON",
    "GOBP_RESPONSE_TO_CYTOKINE"
  ),
  pathway_label = c(
    "Cytoplasmic Translation", "Pyrimidine Metabolism", "Reg. ROS Metabolic Process",
    "Cell-Substrate Junction Org.", "Collagen Metabolic Process", "Cell-Matrix Adhesion",
    "Sterol Metabolic Process", "Receptor-Mediated Endocytosis", "Lipid Localization",
    "Small Molecule Biosynthesis", "Aerobic Respiration", "Antigen Processing (peptide)",
    "Reg. Lipid Localization",
    "B Cell Mediated Immunity", "Complement Activation", "Lipoprotein Metabolism",
    "Resp. to Bacterial Molecules", "Resp. to Interleukin-1",
    "Neutrophil Chemotaxis", "Resp. to IFN-γ",
    "Defense Resp. to Symbiont", "Response to Virus",
    "Resp. to Type I Interferon", "Response to Cytokine"
  ),
  category = c(
    rep("CL_Mono: Monocyte Activation",       3),
    rep("ECM_Mac: Adhesion & ECM",             3),
    rep("Res_Mac: Lipid Homeostasis",          3),
    rep("TREM2_TAM: Lipid & Antigen Handling", 4),
    rep("Tol_TAM: Immunomodulation",           3),
    rep("Inflam_Mac: Inflammatory Response",   4),
    rep("IFN_Mac & NC_Mono: IFN Defense",      4)
  )
)

# ── Build heatmap ─────────────────────────────────────────────────────────────
plot_base <- gsea_all |>
  semi_join(pathway_info, by = "pathway") |>
  select(file_key, pathway, NES, padj) |>
  distinct(file_key, pathway, .keep_all = TRUE)

cluster_labels <- setNames(
  paste0("C", file_keys, "\n", subtype_short[mac_subtype_vec[file_keys]]),
  file_keys
)

plot_df <- tidyr::crossing(tibble(file_key = file_keys),
                            pathway_info |> select(pathway, pathway_label, category)) |>
  left_join(plot_base, by = c("file_key", "pathway")) |>
  mutate(
    subtype     = mac_subtype_vec[file_key],
    file_key    = factor(file_key,      levels = file_keys),
    pathway_ord = factor(pathway_label, levels = rev(pathway_info$pathway_label)),
    category    = factor(category,      levels = rev(unique(pathway_info$category)))
  ) |>
  mutate(
    sig_label = case_when(
      is.na(padj)  ~ "", padj < 0.0001 ~ "****", padj < 0.001 ~ "***",
      padj < 0.01  ~ "**", padj < 0.05 ~ "*", padj < 0.25 ~ "~", TRUE ~ ""
    ),
    nes_text = if_else(is.na(NES), "", sprintf("%.2f", NES)),
    fill_val = NES
  )

p_main <- ggplot(plot_df, aes(x = file_key, y = pathway_ord, fill = fill_val)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = nes_text),  size = 2.1, color = "black",  vjust = -0.15) +
  geom_text(aes(label = sig_label), size = 2.5, fontface = "bold",
            color = "grey15", vjust = 1.15) +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
                       midpoint = 0, limits = c(-3, 3), oob = scales::squish,
                       na.value = "grey92", name = "NES") +
  scale_x_discrete(labels = cluster_labels[levels(plot_df$file_key)]) +
  facet_grid(category ~ ., scales = "free_y", space = "free_y", switch = "y") +
  labs(title    = "Peri_Met — Macrophage Subtype GO-BP GSEA Heatmap",
       subtitle = "**** padj<1e-4  *** padj<0.001  ** padj<0.01  * padj<0.05  ~ padj<0.25\nExcluded: C0 (T cell), C6 (Mast), C7 (B cell), C11 (doublet)",
       x = NULL, y = NULL) +
  theme_minimal(base_size = 10) +
  theme(
    plot.title        = element_text(hjust = 0.5, face = "bold", size = 11),
    plot.subtitle     = element_text(hjust = 0.5, size = 6.5, color = "grey35"),
    axis.text.x       = element_text(size = 8, face = "bold", lineheight = 0.85),
    axis.text.y       = element_text(size = 7.5),
    panel.grid        = element_blank(),
    strip.text.y.left = element_text(size = 7, face = "bold", angle = 0, hjust = 1),
    strip.placement   = "outside",
    panel.border      = element_rect(color = "grey75", fill = NA, linewidth = 0.35),
    legend.position   = "right",
    plot.background   = element_rect(fill = "white", color = NA)
  )

header_df <- tibble(
  file_key = factor(file_keys, levels = file_keys),
  sub_type = mac_subtype_vec[file_keys],
  label    = cluster_labels[file_keys], y = 1L
)
p_header <- ggplot(header_df, aes(x = file_key, y = y, fill = sub_type)) +
  geom_tile(color = "white", linewidth = 1) +
  geom_text(aes(label = label), size = 2.5, fontface = "bold",
            color = "white", lineheight = 0.85) +
  scale_fill_manual(values = mac_color, guide = "none") +
  theme_void()

p_combined <- p_header / p_main +
  plot_layout(heights = c(1, 30), guides = "collect") &
  theme(legend.position = "right")

save_fig(p_combined, "Macrophage_Subtype_GSEA_GO_BP_Heatmap", w = 10, h = 15)

# ── Macrophage AS vs TM heatmap and gene bubble ───────────────────────────────
# Load Macrophage-specific AS vs TM GSEA results
mac_gsea <- tryCatch(
  read.csv(file.path(imm_gsea_dir, "Macrophage_AS_vs_TM_GO_BP.csv")) |> as_tibble(),
  error = function(e) { warning("Macrophage AS vs TM GSEA file not found"); NULL }
)
mac_deg <- tryCatch(
  read.csv(file.path(imm_deg_dir, "Macrophage_AS_vs_TM_significant_DEGs.csv")) |> as_tibble(),
  error = function(e) { warning("Macrophage AS vs TM DEG file not found"); NULL }
)

if (!is.null(mac_gsea) && !is.null(mac_deg)) {

  # Gene bubble plot: TREM2+ TAM markers (TM) vs IFN markers (AS)
  gene_groups_mac <- list(
    "TREM2+ TAM\n(TM-enriched)"            = c("TREM2", "APOE", "CHI3L1", "LPL", "SELENOP", "GPNMB"),
    "Complement &\nEfferocytosis\n(TM)"    = c("C1QA", "C1QB", "C1QC", "AXL", "MRC1"),
    "M2 / Immunosuppressive\n(TM)"        = c("CCL18", "FOLR2", "TGFB2"),
    "IFN Response\n(AS-enriched)"          = c("IFIT1", "IFIT3", "MX1", "MX2", "STAT1"),
    "Pro-inflammatory\nChemokines\n(AS)"   = c("CCL5", "CCL2", "MARCO")
  )

  all_genes  <- unlist(gene_groups_mac, use.names = FALSE)
  gene_group_df <- tibble(
    gene  = all_genes,
    group = factor(rep(names(gene_groups_mac), times = lengths(gene_groups_mac)),
                   levels = names(gene_groups_mac))
  )

  bubble_df <- gene_group_df |>
    left_join(
      mac_deg |>
        filter(gene %in% all_genes) |>
        select(gene, avg_log2FC, p_val_adj) |>
        distinct(gene, .keep_all = TRUE),
      by = "gene"
    ) |>
    mutate(
      gene       = factor(gene, levels = rev(all_genes)),
      x          = "Macrophage",
      is_sig     = !is.na(p_val_adj),
      neg_log10p = case_when(!is_sig ~ NA_real_, p_val_adj == 0 ~ 300,
                             TRUE ~ -log10(p_val_adj))
    )

  p_mac_bubble <- ggplot(bubble_df, aes(x = x, y = gene)) +
    geom_point(data = filter(bubble_df, !is_sig), size = 3,
               shape = 21, fill = "grey88", color = "grey72", stroke = 0.3) +
    geom_point(data = filter(bubble_df, is_sig),
               aes(size = neg_log10p, fill = avg_log2FC),
               shape = 21, color = "grey20", stroke = 0.45) +
    geom_hline(yintercept = cumsum(rev(lengths(gene_groups_mac)))[-length(gene_groups_mac)] + 0.5,
               color = "grey60", linewidth = 0.4, linetype = "dashed") +
    scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
                         midpoint = 0, limits = c(-4.5, 4.5), oob = scales::squish,
                         name = "avg log2FC\n(+AS / -TM)") +
    scale_size_continuous(range = c(2, 11), name = "-log10(padj)",
                          breaks = c(10, 50, 100, 200, 300)) +
    facet_grid(group ~ ., scales = "free_y", space = "free_y", switch = "y") +
    labs(title    = "Macrophage AS vs TM — TREM2+ TAM vs IFN Gene Signature",
         subtitle = "Blue = higher in TM | Red = higher in AS | Grey = not significant",
         x = NULL, y = NULL) +
    theme_minimal(base_size = 10) +
    theme(axis.text.x = element_blank(),
          axis.text.y = element_text(size = 9, face = "italic"),
          strip.text.y.left = element_text(size = 6.5, face = "bold", angle = 0,
                                           hjust = 1, lineheight = 0.85),
          strip.placement   = "outside",
          panel.border      = element_rect(color = "grey75", fill = NA, linewidth = 0.35),
          legend.position   = "right",
          plot.background   = element_rect(fill = "white", color = NA))

  out_mac <- file.path(workspace_dir, "Immune_comparison")
  ggsave(file.path(out_mac, "Macrophage_AS_vs_TM_Gene_Bubble.pdf"),
         p_mac_bubble, width = 5, height = 12, dpi = 600)
  ggsave(file.path(out_mac, "Macrophage_AS_vs_TM_Gene_Bubble.png"),
         p_mac_bubble, width = 5, height = 12, dpi = 300)
  cat("Saved: Macrophage_AS_vs_TM_Gene_Bubble\n")
}

cat("=== Macrophage GSEA heatmap complete ===\n")
