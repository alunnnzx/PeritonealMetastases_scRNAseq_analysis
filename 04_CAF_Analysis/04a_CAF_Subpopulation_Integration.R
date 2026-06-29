# =============================================================================
# 04a_CAF_Subpopulation_Integration.R
# Peri_Met scRNA-seq — CAF zoom-in: SCTransform v2 + RPCA integration
#
# Approach  : Subset Fibroblast_CAF cells → per-sample SCTransform →
#             RPCA integration → UMAP + multi-resolution clustering
# Rationale : Re-running Harmony on the subset risks over-/under-correction
#             because different patients have different CAF/other-cell ratios.
#             SCTransform + RPCA on the CAF-only subset gives a cleaner
#             embedding that is not dominated by between-patient composition.
#
# Input  : PeriMet_scRNAseq_integrated_harmony_celltyped.rds
# Output : PeriMet_scRNAseq_zoominCAF_SCT_RPCA.rds
#          ElbowPlot_CAF_SCT_rpca.pdf
#          UMAP_sample_rpca.pdf / UMAP_clusters_res04_rpca.pdf
# =============================================================================

library(Seurat)
library(ggplot2)
library(dplyr)
library(glmGamPoi)

# ── USER PATHS — update before running ───────────────────────────────────────
workspace_dir <- "/data/scratch/e1404421/Peri_Met/workspace"
output_dir    <- file.path(workspace_dir, "zoomin_CAF")
output_rds    <- file.path(output_dir, "PeriMet_scRNAseq_zoominCAF_SCT_RPCA.rds")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# ── Integration settings ──────────────────────────────────────────────────────
INTEGRATION_METHOD <- "rpca"  # "rpca" (default) or "cca"
OPTIMAL_DIMS       <- 1:20    # adjust after inspecting ElbowPlot

# =============================================================================
# STEP 1: Subset Fibroblast_CAF cells
# =============================================================================

integrated_obj.periMet <- readRDS(
  file.path(workspace_dir, "PeriMet_scRNAseq_integrated_harmony_celltyped.rds")
)

integrated_obj.sub <- subset(integrated_obj.periMet, subset = CellType == "Fibroblast_CAF")
DefaultAssay(integrated_obj.sub) <- "RNA"
cat("CAF subset cells:", ncol(integrated_obj.sub), "\n")

# =============================================================================
# STEP 2–4: Split by sample, SCTransform per sample, PrepSCTIntegration
# =============================================================================

obj_list          <- SplitObject(integrated_obj.sub, split.by = "sample")
cells_per_sample  <- sapply(obj_list, ncol)
obj_list          <- obj_list[cells_per_sample >= 100]
cat("Samples retained (>=100 cells):", length(obj_list), "\n")

cat("Running SCTransform on", length(obj_list), "samples...\n")
obj_list <- lapply(obj_list, function(x) {
  SCTransform(x, method = "glmGamPoi", vst.flavor = "v2",
              vars.to.regress = "percent.mt",
              variable.features.n = 3000, verbose = FALSE)
})

features <- SelectIntegrationFeatures(object.list = obj_list, nfeatures = 3000)
obj_list <- PrepSCTIntegration(object.list = obj_list, anchor.features = features)

# =============================================================================
# STEP 5–6: Per-sample PCA (RPCA) + find anchors + integrate
# =============================================================================

if (INTEGRATION_METHOD == "rpca")
  obj_list <- lapply(obj_list, function(x) RunPCA(x, features = features, verbose = FALSE))

anchors <- FindIntegrationAnchors(
  object.list          = obj_list,
  normalization.method = "SCT",
  anchor.features      = features,
  reduction            = INTEGRATION_METHOD,
  dims                 = 1:30,
  k.anchor             = 5,
  verbose              = TRUE
)
integrated_obj.sub <- IntegrateData(
  anchorset            = anchors,
  normalization.method = "SCT",
  dims                 = 1:30,
  k.weight             = 40,
  verbose              = TRUE
)

# =============================================================================
# STEP 7: PCA → UMAP → Clustering
# =============================================================================

integrated_obj.sub <- RunPCA(integrated_obj.sub, npcs = 30, verbose = FALSE)

p_elbow <- ElbowPlot(integrated_obj.sub, ndims = 30) +
  ggtitle(paste0("ElbowPlot — CAF (SCT + ", toupper(INTEGRATION_METHOD), ")")) +
  geom_vline(xintercept = max(OPTIMAL_DIMS), linetype = "dashed",
             colour = "red", alpha = 0.6)
ggsave(file.path(output_dir, paste0("ElbowPlot_CAF_SCT_", INTEGRATION_METHOD, ".pdf")),
       p_elbow, width = 7, height = 4)

integrated_obj.sub <- RunUMAP(integrated_obj.sub, reduction = "pca",
                               dims = OPTIMAL_DIMS,
                               reduction.name = "umap.sub",
                               reduction.key  = "UMAPsub_")
integrated_obj.sub <- FindNeighbors(integrated_obj.sub, reduction = "pca",
                                    dims = OPTIMAL_DIMS)

resolutions <- c(0.3, 0.4, 0.6, 0.8, 1.0, 1.2)
for (res in resolutions) {
  integrated_obj.sub <- FindClusters(integrated_obj.sub, resolution = res)
  cat("res", res, "→",
      length(unique(integrated_obj.sub@meta.data[[paste0("integrated_snn_res.", res)]])),
      "clusters\n")
}

# =============================================================================
# STEP 8: QC UMAPs + save
# =============================================================================

p1 <- DimPlot(integrated_obj.sub, reduction = "umap.sub", group.by = "sample",
              pt.size = 0.3, label = FALSE) + NoLegend() + ggtitle("By sample")
p2 <- DimPlot(integrated_obj.sub, reduction = "umap.sub",
              group.by = "integrated_snn_res.0.4",
              pt.size = 0.3, label = TRUE, repel = TRUE) + ggtitle("Clusters res 0.4")

ggsave(file.path(output_dir, paste0("UMAP_sample_",       INTEGRATION_METHOD, ".pdf")), p1, width = 9, height = 7)
ggsave(file.path(output_dir, paste0("UMAP_clusters_res04_", INTEGRATION_METHOD, ".pdf")), p2, width = 8, height = 7)

# Remove confirmed epithelial contamination cluster (cluster 6)
Idents(integrated_obj.sub) <- "integrated_snn_res.0.4"
integrated_obj.sub <- subset(integrated_obj.sub, idents = "6", invert = TRUE)

saveRDS(integrated_obj.sub, output_rds)
cat("\nSaved to:", output_rds, "\n")
