# =============================================================================
# 01_QC_Harmony_Integration.R
# Peri_Met scRNA-seq — QC filtering, normalization, and Harmony integration
#
# Input  : SoupX-corrected 10X matrices
#            {soupx_output_dir}/{sample}/filtered_corrected/
# Output : {output_dir}/
#            QC_plots/   (pre/post-filter violin + scatter)
#            PeriMet_scRNAseq_integrated_harmony.rds
#            QC_summary.csv
#            UMAP_integration_comparison.pdf/png
#            UMAP_resolution_sweep.pdf
#
# QC thresholds (scRNA-seq, whole cells):
#   max_mt_pct = 20  — cytoplasm retained; higher than snRNA-seq (5%)
#   max_features = 10000 — cells yield more genes than nuclei
#   min_counts   = 1000  — higher UMI floor for whole cells
# =============================================================================

library(Seurat)
library(ggplot2)
library(patchwork)
library(dplyr)
library(Matrix)
library(reshape2)
library(scales)
library(SeuratWrappers)
library(harmony)

set.seed(2025)

# ── USER PATHS — update before running ───────────────────────────────────────
soupx_output_dir <- "/data/scratch/e1404421/Peri_Met/soupx/output"
output_dir       <- "/data/scratch/e1404421/Peri_Met/workspace"

# ── QC thresholds ─────────────────────────────────────────────────────────────
min_features  <- 200
max_features  <- 10000
min_counts    <- 1000
max_mt_pct    <- 20
max_ribo_pct  <- 50

# ── Clustering resolutions to sweep ──────────────────────────────────────────
resolutions       <- c(0.1, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2)
min_cluster_size  <- 50
harmony_dims      <- 1:30

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(output_dir, "QC_plots"), showWarnings = FALSE, recursive = TRUE)

# =============================================================================
# STEP 0: Discover samples from SoupX output
# =============================================================================

sample_dirs <- list.dirs(soupx_output_dir, full.names = TRUE, recursive = FALSE)

valid_mask <- sapply(sample_dirs, function(d) {
  corr_dir <- file.path(d, "filtered_corrected")
  dir.exists(corr_dir) &&
    (file.exists(file.path(corr_dir, "barcodes.tsv.gz")) ||
     file.exists(file.path(corr_dir, "barcodes.tsv")))
})

valid_dirs   <- sample_dirs[valid_mask]
sample_names <- basename(valid_dirs)

if (length(sample_names) == 0)
  stop("No SoupX-corrected samples found in: ", soupx_output_dir)

cat("Samples found:", length(sample_names), "\n")
for (s in sample_names) cat("  -", s, "\n")

# =============================================================================
# STEP 1: Load SoupX-corrected matrices and compute QC metrics
# =============================================================================

seurat_list <- list()

for (i in seq_along(valid_dirs)) {
  sname    <- sample_names[i]
  corr_dir <- file.path(valid_dirs[i], "filtered_corrected")
  cat(sprintf("Loading %s ...\n", sname))

  counts <- Read10X(corr_dir)
  if (is.list(counts)) counts <- counts[["Gene Expression"]]

  obj <- CreateSeuratObject(counts = counts, project = sname,
                             min.cells = 3, min.features = 50)
  obj$sample     <- sname
  obj$orig.ident <- sname
  obj[["percent.mt"]]   <- PercentageFeatureSet(obj, pattern = "^MT-")
  obj[["percent.ribo"]] <- PercentageFeatureSet(obj, pattern = "^RP[SL]")

  seurat_list[[sname]] <- obj
  cat(sprintf("  %d cells | MT%% median: %.1f%% | ribo%% median: %.1f%%\n",
              ncol(obj), median(obj$percent.mt), median(obj$percent.ribo)))
}

# =============================================================================
# STEP 2: Pre-filter QC visualizations
# =============================================================================

merged_preQC <- merge(seurat_list[[1]], y = seurat_list[-1],
                      add.cell.ids = sample_names)

p_vln_pre <- VlnPlot(
  merged_preQC,
  features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.ribo"),
  group.by = "sample", ncol = 2, pt.size = 0
) & theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7))

ggsave(file.path(output_dir, "QC_plots", "QC_violin_preFilter.pdf"),
       p_vln_pre, width = 16, height = 10, dpi = 300)

p_scatter_list <- lapply(names(seurat_list), function(s) {
  df <- seurat_list[[s]]@meta.data
  ggplot(df, aes(x = nCount_RNA, y = nFeature_RNA, colour = percent.mt)) +
    geom_point(size = 0.3, alpha = 0.6) +
    scale_colour_gradient(low = "grey80", high = "red", name = "MT%") +
    geom_hline(yintercept = c(min_features, max_features),
               linetype = "dashed", colour = "blue", linewidth = 0.5) +
    geom_vline(xintercept = min_counts,
               linetype = "dashed", colour = "blue", linewidth = 0.5) +
    labs(title = s, x = "nCount_RNA (UMIs)", y = "nFeature_RNA (genes)") +
    theme_classic(base_size = 9)
})

n_cols         <- ceiling(sqrt(length(p_scatter_list)))
p_scatter_grid <- wrap_plots(p_scatter_list, ncol = n_cols)
ggsave(file.path(output_dir, "QC_plots", "QC_scatter_preFilter.pdf"),
       p_scatter_grid,
       width  = min(4 * n_cols, 24),
       height = min(4 * ceiling(length(p_scatter_list) / n_cols), 24),
       dpi    = 300)

rm(merged_preQC); gc()

# =============================================================================
# STEP 3: Per-sample filtering
# =============================================================================

qc_summary    <- list()
filtered_list <- list()

for (sname in names(seurat_list)) {
  obj   <- seurat_list[[sname]]
  n_pre <- ncol(obj)

  obj <- subset(obj,
    subset = nFeature_RNA > min_features & nFeature_RNA < max_features &
             nCount_RNA   > min_counts   &
             percent.mt   < max_mt_pct   &
             percent.ribo < max_ribo_pct)

  n_post <- ncol(obj)
  pct    <- round(n_post / n_pre * 100, 1)
  cat(sprintf("  %-20s : %d → %d cells (%.1f%%)\n", sname, n_pre, n_post, pct))

  qc_summary[[sname]] <- data.frame(
    sample        = sname,
    cells_before  = n_pre,
    cells_after   = n_post,
    pct_kept      = pct,
    median_nFeat  = round(median(obj$nFeature_RNA)),
    median_nCount = round(median(obj$nCount_RNA)),
    median_mt     = round(median(obj$percent.mt),  2),
    median_ribo   = round(median(obj$percent.ribo), 2)
  )
  filtered_list[[sname]] <- obj
}

qc_df <- do.call(rbind, qc_summary)
write.csv(qc_df, file.path(output_dir, "QC_summary.csv"), row.names = FALSE)

# =============================================================================
# STEP 4: Post-filter QC visualizations
# =============================================================================

merged_postQC <- merge(filtered_list[[1]], y = filtered_list[-1],
                       add.cell.ids = names(filtered_list))

p_vln_post <- VlnPlot(
  merged_postQC,
  features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.ribo"),
  group.by = "sample", ncol = 2, pt.size = 0
) & theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7))

ggsave(file.path(output_dir, "QC_plots", "QC_violin_postFilter.pdf"),
       p_vln_post, width = 16, height = 10, dpi = 300)

rm(merged_postQC); gc()

# =============================================================================
# STEP 5–6: Merge, normalize, HVG selection, scale, PCA
# =============================================================================

merged <- merge(filtered_list[[1]], y = filtered_list[-1],
                add.cell.ids = names(filtered_list))
cat(sprintf("Total cells after merge: %d\n", ncol(merged)))

merged <- NormalizeData(merged, verbose = FALSE)
merged <- FindVariableFeatures(merged, selection.method = "vst",
                               nfeatures = 2000, verbose = FALSE)
merged <- ScaleData(merged, vars.to.regress = "percent.mt", verbose = FALSE)
merged <- RunPCA(merged, npcs = 50, verbose = FALSE)

p_elbow <- ElbowPlot(merged, ndims = 50) + ggtitle("PCA Elbow Plot")
ggsave(file.path(output_dir, "QC_plots", "PCA_elbow.pdf"),
       p_elbow, width = 7, height = 5, dpi = 300)

# =============================================================================
# STEP 7–8: Unintegrated baseline + Harmony integration
# =============================================================================

merged <- FindNeighbors(merged, dims = harmony_dims, reduction = "pca", verbose = FALSE)
merged <- FindClusters(merged, resolution = 0.5,
                       cluster.name = "unintegrated_clusters",
                       algorithm = 1, verbose = FALSE)
merged <- RunUMAP(merged, dims = harmony_dims, reduction = "pca",
                  reduction.name = "umap.unintegrated", verbose = FALSE)

options(future.globals.maxSize = 50 * 1024^3)

merged <- IntegrateLayers(
  object         = merged,
  method         = HarmonyIntegration,
  orig.reduction = "pca",
  new.reduction  = "harmony",
  group.by.vars  = "sample",
  verbose        = TRUE
)

# =============================================================================
# STEP 9–10: KNN graph, clustering sweep, UMAP on Harmony
# =============================================================================

merged <- FindNeighbors(merged, reduction = "harmony",
                        dims = harmony_dims, verbose = FALSE)
merged <- FindClusters(merged, resolution = 0.1,
                       cluster.name = "harmony_clusters_0.1",
                       random.seed  = 2025, algorithm = 1, verbose = FALSE)
merged <- RunUMAP(merged, reduction = "harmony", dims = harmony_dims,
                  reduction.name = "umap.harmony", verbose = FALSE)
merged <- JoinLayers(merged)

for (res in resolutions) {
  merged <- FindClusters(merged, resolution = res,
                         cluster.name = paste0("harmony_res.", res),
                         random.seed  = 2025, algorithm = 1, verbose = FALSE)
  n_cl <- length(unique(merged[[paste0("harmony_res.", res)]][[1]]))
  cat(sprintf("  res %.1f  → %d clusters\n", res, n_cl))
}

# =============================================================================
# STEP 11: UMAP comparison + resolution sweep plots
# =============================================================================

Idents(merged) <- "harmony_clusters_0.1"

p_umap_combined <- (
  DimPlot(merged, reduction = "umap.unintegrated", group.by = "sample",
          pt.size = 0.2, alpha = 0.5) + ggtitle("Unintegrated") |
  DimPlot(merged, reduction = "umap.harmony", group.by = "sample",
          pt.size = 0.2, alpha = 0.5) + ggtitle("Harmony — by sample") |
  DimPlot(merged, reduction = "umap.harmony", group.by = "harmony_clusters_0.1",
          label = TRUE, repel = TRUE, pt.size = 0.2) + ggtitle("Clusters res 0.1")
) + plot_annotation(title = "Peri_Met scRNA-seq — UMAP integration comparison")

ggsave(file.path(output_dir, "UMAP_integration_comparison.pdf"),
       p_umap_combined, width = 21, height = 7, dpi = 300)

p_res_list <- lapply(resolutions, function(res) {
  col_name <- paste0("harmony_res.", res)
  n_cl     <- length(unique(merged[[col_name]][[1]]))
  DimPlot(merged, reduction = "umap.harmony", group.by = col_name,
          label = TRUE, repel = TRUE, pt.size = 0.15) +
    ggtitle(sprintf("res = %.1f  (%d clusters)", res, n_cl)) +
    theme(legend.position = "none")
})

ggsave(file.path(output_dir, "UMAP_resolution_sweep.pdf"),
       wrap_plots(p_res_list, ncol = 4),
       width  = 24,
       height = ceiling(length(resolutions) / 4) * 6,
       dpi    = 300)

# =============================================================================
# STEP 12–13: Choose working resolution, remove small clusters, save
# =============================================================================
# Inspect UMAP_resolution_sweep.pdf and update working_resolution below.

working_resolution  <- 0.6   # <-- update after inspecting the sweep
active_cluster_col  <- paste0("harmony_res.", working_resolution)
Idents(merged)      <- active_cluster_col

cluster_counts <- table(Idents(merged))
keep_clusters  <- names(cluster_counts)[cluster_counts >= min_cluster_size]

dropped <- setdiff(names(cluster_counts), keep_clusters)
if (length(dropped) > 0) {
  cat("Dropped small clusters:", paste(dropped, collapse = ", "), "\n")
  merged <- subset(merged, idents = keep_clusters)
}

rds_path <- file.path(output_dir, "PeriMet_scRNAseq_integrated_harmony.rds")
saveRDS(merged, rds_path)

cat("\n=== COMPLETE ===\n")
cat(sprintf("Final object : %d cells, %d genes\n", ncol(merged), nrow(merged)))
cat(sprintf("RDS saved to : %s\n", rds_path))
