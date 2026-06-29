# =============================================================================
# 06a_Macrophage_Subpopulation_Integration.R
# Peri_Met scRNA-seq — Macrophage zoom-in: SCTransform v2 + RPCA integration
#
# Motivated by the divergent AS vs TM macrophage result:
#   TM macrophages → TREM2+ lipid-associated TAM phenotype (immunosuppressive)
#   AS macrophages → IFN-stimulated (pro-inflammatory)
#
# Input  : PeriMet_scRNAseq_integrated_harmony_celltyped.rds
# Output : PeriMet_scRNAseq_zoominMacrophage_SCT_RPCA.rds
#          ElbowPlot_Macrophage_SCT_rpca.pdf
#          UMAP_sample_rpca.pdf / UMAP_clusters_res04_rpca.pdf
#
# Clusters excluded downstream (contamination):
#   C0, C6, C7, C11 — T cell, Mast cell, B cell, tumor doublet
# =============================================================================

library(Seurat)
library(ggplot2)
library(dplyr)
library(glmGamPoi)

# ── USER PATHS — update before running ───────────────────────────────────────
workspace_dir <- "/data/scratch/e1404421/Peri_Met/workspace"
output_dir    <- file.path(workspace_dir, "zoomin_Macrophage")
output_rds    <- file.path(output_dir, "PeriMet_scRNAseq_zoominMacrophage_SCT_RPCA.rds")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

INTEGRATION_METHOD <- "rpca"
OPTIMAL_DIMS       <- 1:20

# =============================================================================
# STEP 1: Subset Macrophage cells
# =============================================================================

integrated_obj.periMet <- readRDS(
  file.path(workspace_dir, "PeriMet_scRNAseq_integrated_harmony_celltyped.rds")
)

integrated_obj.sub <- subset(integrated_obj.periMet, subset = CellType == "Macrophage")
DefaultAssay(integrated_obj.sub) <- "RNA"
cat("Macrophage subset cells:", ncol(integrated_obj.sub), "\n")

# =============================================================================
# STEP 2–6: Split → SCTransform → PrepSCT → RPCA → FindAnchors → Integrate
# =============================================================================

obj_list <- SplitObject(integrated_obj.sub, split.by = "sample")
obj_list <- obj_list[sapply(obj_list, ncol) >= 100]
cat("Samples retained (>=100 cells):", length(obj_list), "\n")

obj_list <- lapply(obj_list, function(x) {
  SCTransform(x, method = "glmGamPoi", vst.flavor = "v2",
              vars.to.regress = "percent.mt",
              variable.features.n = 3000, verbose = FALSE)
})

features <- SelectIntegrationFeatures(object.list = obj_list, nfeatures = 3000)
obj_list <- PrepSCTIntegration(object.list = obj_list, anchor.features = features)

if (INTEGRATION_METHOD == "rpca")
  obj_list <- lapply(obj_list, function(x) RunPCA(x, features = features, verbose = FALSE))

anchors <- FindIntegrationAnchors(
  object.list = obj_list, normalization.method = "SCT",
  anchor.features = features, reduction = INTEGRATION_METHOD,
  dims = 1:30, k.anchor = 5, verbose = TRUE
)
integrated_obj.sub <- IntegrateData(
  anchorset = anchors, normalization.method = "SCT",
  dims = 1:30, k.weight = 40, verbose = TRUE
)

# =============================================================================
# STEP 7: PCA → UMAP → Clustering
# =============================================================================

integrated_obj.sub <- RunPCA(integrated_obj.sub, npcs = 30, verbose = FALSE)

p_elbow <- ElbowPlot(integrated_obj.sub, ndims = 30) +
  ggtitle(paste0("ElbowPlot — Macrophage (SCT + ", toupper(INTEGRATION_METHOD), ")")) +
  geom_vline(xintercept = max(OPTIMAL_DIMS), linetype = "dashed", colour = "red", alpha = 0.6)
ggsave(file.path(output_dir, paste0("ElbowPlot_Macrophage_SCT_", INTEGRATION_METHOD, ".pdf")),
       p_elbow, width = 7, height = 4)

integrated_obj.sub <- RunUMAP(integrated_obj.sub, reduction = "pca", dims = OPTIMAL_DIMS,
                               reduction.name = "umap.sub", reduction.key = "UMAPsub_")
integrated_obj.sub <- FindNeighbors(integrated_obj.sub, reduction = "pca", dims = OPTIMAL_DIMS)

resolutions <- c(0.3, 0.4, 0.6, 0.8, 1.0, 1.2)
for (res in resolutions) {
  integrated_obj.sub <- FindClusters(integrated_obj.sub, resolution = res)
  cat("res", res, "→",
      length(unique(integrated_obj.sub@meta.data[[paste0("integrated_snn_res.", res)]])),
      "clusters\n")
}

# =============================================================================
# STEP 8: QC UMAPs + remove contamination clusters + save
# =============================================================================

p1 <- DimPlot(integrated_obj.sub, reduction = "umap.sub", group.by = "sample",
              pt.size = 0.3) + NoLegend() + ggtitle("By sample")
p2 <- DimPlot(integrated_obj.sub, reduction = "umap.sub",
              group.by = "integrated_snn_res.0.4",
              label = TRUE, repel = TRUE, pt.size = 0.3) + ggtitle("Clusters res 0.4")

ggsave(file.path(output_dir, paste0("UMAP_sample_",         INTEGRATION_METHOD, ".pdf")), p1, width = 9, height = 7)
ggsave(file.path(output_dir, paste0("UMAP_clusters_res04_", INTEGRATION_METHOD, ".pdf")), p2, width = 8, height = 7)

# Remove contamination clusters confirmed by marker gene inspection
# C0 = T cell, C6 = Mast cell, C7 = B cell, C11 = tumor doublet
Idents(integrated_obj.sub) <- "integrated_snn_res.0.4"
integrated_obj.sub <- subset(integrated_obj.sub,
                              idents = c("0", "6", "7", "11"), invert = TRUE)
cat("Cells after contamination removal:", ncol(integrated_obj.sub), "\n")

saveRDS(integrated_obj.sub, output_rds)
cat("Saved to:", output_rds, "\n")
