# =============================================================================
# 04c_CAF_DEG_GSEA.R
# Peri_Met scRNA-seq — DEG + GSEA per CAF cluster (integrated_snn_res.0.4)
#
# Strategy : FindAllMarkers on CAF sub-object → preranked fgsea
# Gene sets : MSigDB C2 WikiPathways, KEGG, C5 GO:BP, C8 CellMarkers
#
# Input  : PeriMet_scRNAseq_zoominCAF_SCT_RPCA_celltyped.rds
# Output : {output_dir}/
#            Cluster_DEG_results/{cluster}_significant_DEGs.csv
#            Cluster_GSEA_results/{cluster}_GO_BP.csv
#            Cluster_GSEA_results/{cluster}_GSEA.xlsx
#            Cluster_GSEA_results/{cluster}_all_pathways.xlsx
# =============================================================================

library(Seurat)
library(dplyr)
library(fgsea)
library(msigdbr)
library(openxlsx)
library(tibble)

# ── USER PATHS — update before running ───────────────────────────────────────
workspace_dir <- "/data/scratch/e1404421/Peri_Met/workspace"
caf_dir       <- file.path(workspace_dir, "zoomin_CAF")
output_dir    <- file.path(caf_dir, "Unbiased_cluster")

deg_out  <- file.path(output_dir, "Cluster_DEG_results")
gsea_out <- file.path(output_dir, "Cluster_GSEA_results")
dir.create(deg_out,  showWarnings = FALSE, recursive = TRUE)
dir.create(gsea_out, showWarnings = FALSE, recursive = TRUE)

# =============================================================================
# STEP 1: Load object and set identity
# =============================================================================

integrated_obj.sub <- readRDS(
  file.path(caf_dir, "PeriMet_scRNAseq_zoominCAF_SCT_RPCA_celltyped.rds")
)

# Use SCT assay for FindAllMarkers (PrepSCTFindMarkers required after integration)
DefaultAssay(integrated_obj.sub) <- "SCT"
integrated_obj.sub <- PrepSCTFindMarkers(integrated_obj.sub)
Idents(integrated_obj.sub) <- "integrated_snn_res.0.4"

# =============================================================================
# STEP 2: FindAllMarkers
# =============================================================================

CellType.deg <- FindAllMarkers(integrated_obj.sub)

for (ct in unique(CellType.deg$cluster)) {
  write.csv(
    CellType.deg[CellType.deg$cluster == ct, ],
    file.path(output_dir, paste0("finalAll_", ct, "_DEG.csv"))
  )
}

# =============================================================================
# STEP 3: Load MSigDB gene sets
# =============================================================================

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
# STEP 4: DEG + GSEA loop per cluster
# =============================================================================

for (celltype in unique(CellType.deg$cluster)) {

  ct_safe <- gsub("[^A-Za-z0-9_]", "_", celltype)
  message("\n=== Cluster: ", celltype, " ===")

  deg_results <- CellType.deg %>% filter(cluster == !!celltype)
  if (!"gene" %in% colnames(deg_results)) deg_results$gene <- rownames(deg_results)

  min_pval <- min(deg_results$p_val[deg_results$p_val > 0], na.rm = TRUE)
  deg_results <- deg_results %>%
    mutate(
      p_val_adj_safe = ifelse(p_val == 0, min_pval, p_val),
      rank_metric    = avg_log2FC * (-log10(p_val_adj_safe))
    )

  sig_degs <- deg_results %>% filter(p_val_adj < 0.05) %>% arrange(desc(avg_log2FC))
  write.csv(sig_degs,
            file.path(deg_out, paste0(ct_safe, "_significant_DEGs.csv")),
            row.names = FALSE)

  ranked_genes <- deg_results %>%
    arrange(desc(rank_metric)) %>%
    select(gene, rank_metric) %>%
    deframe()
  ranked_genes <- ranked_genes[!is.na(ranked_genes)]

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
  }

  # Save GO:BP CSV
  write.csv(ct_gsea[["GO_BP"]],
            file.path(gsea_out, paste0(ct_safe, "_GO_BP.csv")),
            row.names = FALSE)

  # Save significant-pathway workbook
  wb_sig <- createWorkbook()
  for (db_name in names(ct_gsea)) {
    sig_paths <- ct_gsea[[db_name]] %>% filter(padj < 0.5) %>% arrange(desc(NES))
    addWorksheet(wb_sig, db_name)
    writeData(wb_sig, db_name, sig_paths)
  }
  saveWorkbook(wb_sig,
               file.path(gsea_out, paste0(ct_safe, "_GSEA.xlsx")),
               overwrite = TRUE)

  # Save all-pathways workbook
  wb_all <- createWorkbook()
  for (db_name in names(ct_gsea)) {
    addWorksheet(wb_all, db_name)
    writeData(wb_all, db_name, ct_gsea[[db_name]])
  }
  saveWorkbook(wb_all,
               file.path(gsea_out, paste0(ct_safe, "_all_pathways.xlsx")),
               overwrite = TRUE)

  message("  Done: ", ct_safe)
}

message("\n=== CAF DEG + GSEA complete ===")
