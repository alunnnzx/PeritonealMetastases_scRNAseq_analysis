# =============================================================================
# 03_DEG_GSEA_All_CellTypes.R
# Peri_Met scRNA-seq — Differential expression and GSEA for all cell types
#
# Strategy : FindAllMarkers (each cell type vs all others) → preranked fgsea
# Gene sets : MSigDB C2 (WikiPathways, KEGG), C5 GO:BP, C8 Cell Markers
# Rank metric: sign(log2FC) * -log10(p_val)
#
# Input  : PeriMet_scRNAseq_integrated_harmony_celltyped.rds
# Output : {output_dir}/
#            Cluster_DEG_results/{CellType}_significant_DEGs.csv
#            Cluster_GSEA_results/{CellType}_GSEA.xlsx
#            Cluster_GSEA_results/{CellType}_all_pathways.xlsx
#            Cluster_GSEA_results/{CellType}_GO_BP.csv
# =============================================================================

library(Seurat)
library(dplyr)
library(fgsea)
library(msigdbr)
library(openxlsx)
library(tibble)

# ── USER PATHS — update before running ───────────────────────────────────────
workspace_dir <- "/data/scratch/e1404421/Peri_Met/workspace"
output_dir    <- file.path(workspace_dir, "Unbiased_celltype")

deg_out  <- file.path(output_dir, "Cluster_DEG_results")
gsea_out <- file.path(output_dir, "Cluster_GSEA_results")
dir.create(deg_out,  showWarnings = FALSE, recursive = TRUE)
dir.create(gsea_out, showWarnings = FALSE, recursive = TRUE)

# =============================================================================
# STEP 1: Load object and set identity
# =============================================================================

integrated_obj.periMet <- readRDS(
  file.path(workspace_dir, "PeriMet_scRNAseq_integrated_harmony_celltyped.rds")
)
Idents(integrated_obj.periMet) <- integrated_obj.periMet$CellType

# =============================================================================
# STEP 2: FindAllMarkers
# =============================================================================

CellType.deg <- FindAllMarkers(integrated_obj.periMet)

# Save raw per-cell-type CSV files
for (ct in unique(CellType.deg$cluster)) {
  write.csv(
    CellType.deg[CellType.deg$cluster == ct, ],
    file.path(output_dir, paste0("finalAll_", ct, "_DEG.csv"))
  )
}

# =============================================================================
# STEP 3: Load MSigDB gene sets
# =============================================================================

message("Loading gene sets from MSigDB...")

all_gene_sets <- list(
  WikiPathways = msigdbr(species = "Homo sapiens",
                         category = "C2", subcategory = "CP:WIKIPATHWAYS") %>%
                   split(x = .$gene_symbol, f = .$gs_name),
  KEGG         = msigdbr(species = "Homo sapiens",
                         category = "C2", subcategory = "CP:KEGG") %>%
                   split(x = .$gene_symbol, f = .$gs_name),
  GO_BP        = msigdbr(species = "Homo sapiens",
                         category = "C5", subcategory = "GO:BP") %>%
                   split(x = .$gene_symbol, f = .$gs_name),
  CellMarkers  = msigdbr(species = "Homo sapiens", category = "C8") %>%
                   split(x = .$gene_symbol, f = .$gs_name)
)

# =============================================================================
# STEP 4: DEG + GSEA loop
# =============================================================================

all_deg_results  <- list()
all_gsea_results <- list()

for (celltype in unique(CellType.deg$cluster)) {

  ct_safe <- gsub("[^A-Za-z0-9_]", "_", celltype)
  message("\n========== ", celltype, " ==========")

  # Extract DEGs and build rank metric
  deg_results <- CellType.deg %>%
    filter(cluster == !!celltype)

  if (!"gene" %in% colnames(deg_results)) deg_results$gene <- rownames(deg_results)

  min_pval <- min(deg_results$p_val[deg_results$p_val > 0], na.rm = TRUE)
  deg_results <- deg_results %>%
    mutate(
      p_val_adj_safe = ifelse(p_val == 0, min_pval, p_val),
      rank_metric    = avg_log2FC * (-log10(p_val_adj_safe))
    )

  all_deg_results[[ct_safe]] <- deg_results

  sig_degs <- deg_results %>% filter(p_val_adj < 0.05) %>% arrange(desc(avg_log2FC))
  write.csv(sig_degs,
            file.path(deg_out, paste0(ct_safe, "_significant_DEGs.csv")),
            row.names = FALSE)
  message("  Significant DEGs: ", nrow(sig_degs))

  # Build ranked gene vector
  ranked_genes <- deg_results %>%
    arrange(desc(rank_metric)) %>%
    select(gene, rank_metric) %>%
    deframe()
  ranked_genes <- ranked_genes[!is.na(ranked_genes)]

  # Run fgsea for each database
  ct_gsea <- list()
  for (db_name in names(all_gene_sets)) {
    gsea_result <- fgsea(
      pathways    = all_gene_sets[[db_name]],
      stats       = ranked_genes,
      minSize     = 15, maxSize = 500, nPermSimple = 10000
    ) %>%
      as.data.frame() %>%
      arrange(desc(NES)) %>%
      mutate(leadingEdge = sapply(leadingEdge, paste, collapse = ";"))

    ct_gsea[[db_name]] <- gsea_result
    message("    ", db_name, ": ",
            sum(gsea_result$padj < 0.05 & gsea_result$NES > 0, na.rm = TRUE), " up, ",
            sum(gsea_result$padj < 0.05 & gsea_result$NES < 0, na.rm = TRUE), " down")
  }
  all_gsea_results[[ct_safe]] <- ct_gsea

  # Save significant pathways (padj < 0.5) workbook
  wb_sig <- createWorkbook()
  for (db_name in names(ct_gsea)) {
    sig_paths <- ct_gsea[[db_name]] %>% filter(padj < 0.5) %>% arrange(desc(NES))
    addWorksheet(wb_sig, db_name)
    writeData(wb_sig, db_name, sig_paths)
  }
  saveWorkbook(wb_sig,
               file.path(gsea_out, paste0(ct_safe, "_GSEA.xlsx")),
               overwrite = TRUE)

  # Save GO:BP CSV (used as input for heatmap scripts)
  write.csv(ct_gsea[["GO_BP"]],
            file.path(gsea_out, paste0(ct_safe, "_GO_BP.csv")),
            row.names = FALSE)
}

# Save all-pathways workbooks
for (ct_safe in names(all_gsea_results)) {
  wb_all <- createWorkbook()
  for (db_name in names(all_gsea_results[[ct_safe]])) {
    addWorksheet(wb_all, db_name)
    writeData(wb_all, db_name, all_gsea_results[[ct_safe]][[db_name]])
  }
  saveWorkbook(wb_all,
               file.path(gsea_out, paste0(ct_safe, "_all_pathways.xlsx")),
               overwrite = TRUE)
}

message("\n=== DEG + GSEA complete ===")
message("DEG CSVs  : ", deg_out)
message("GSEA files: ", gsea_out)
