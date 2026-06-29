# =============================================================================
# session_info.R
# Peri_Met scRNA-seq — R session and package version information
#
# Run this script to:
#   (1) Print the exact R/package environment used in this study
#   (2) Install missing packages if needed
# =============================================================================

# ── Required CRAN packages ────────────────────────────────────────────────────
cran_packages <- c(
  "Seurat",        # >= 5.0.0
  "SeuratWrappers",
  "harmony",
  "ggplot2",
  "patchwork",
  "dplyr",
  "tidyverse",
  "reshape2",
  "scales",
  "RColorBrewer",
  "cowplot",
  "grid",
  "Matrix",
  "rjson",
  "hdf5r",
  "stringr",
  "writexl",
  "openxlsx",
  "enrichR",
  "glmGamPoi"
)

# ── Required Bioconductor packages ────────────────────────────────────────────
bioc_packages <- c(
  "fgsea",
  "msigdbr",
  "ComplexHeatmap",
  "ggpubr",
  "Banksy",
  "Azimuth"
)

# ── Install missing CRAN packages ─────────────────────────────────────────────
missing_cran <- cran_packages[!cran_packages %in% installed.packages()[, "Package"]]
if (length(missing_cran) > 0) {
  message("Installing missing CRAN packages: ", paste(missing_cran, collapse = ", "))
  install.packages(missing_cran)
}

# ── Install missing Bioconductor packages ─────────────────────────────────────
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
missing_bioc <- bioc_packages[!bioc_packages %in% installed.packages()[, "Package"]]
if (length(missing_bioc) > 0) {
  message("Installing missing Bioconductor packages: ", paste(missing_bioc, collapse = ", "))
  BiocManager::install(missing_bioc)
}

# ── Print session information ──────────────────────────────────────────────────
message("\n===== Session Information =====\n")
sessionInfo()
