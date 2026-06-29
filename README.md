# Peri_Met scRNA-seq Analysis Code

**Study:** Single-cell RNA sequencing of peritoneal metastasis — paired ascites and tumor samples  
**Platform:** 10x Chromium (whole cells, scRNA-seq)  
**Cohort:** 19 samples from 10 patients (10 ascites + 10 tumor; one patient ascites only)  
**Pre-processing:** SoupX ambient RNA correction → this pipeline

---

## Repository Structure

```
.
├── README.md
├── utils/
│   └── session_info.R              # R package versions used in this study
├── 01_QC_Integration/
│   └── 01_QC_Harmony_Integration.R # QC filtering, normalization, Harmony batch correction
├── 02_CellType_Annotation/
│   └── 02_CellType_Annotation.R    # Marker-based annotation, UMAP, DotPlot
├── 03_DEG_GSEA/
│   └── 03_DEG_GSEA_All_CellTypes.R # DEG + GSEA per cell type (FindAllMarkers + fgsea)
├── 04_CAF_Analysis/
│   ├── 04a_CAF_Subpopulation_Integration.R  # Zoom-in: CAF re-clustering (SCT + RPCA)
│   ├── 04b_CAF_Annotation_Visualization.R   # CAF subtype annotation, UMAP, DotPlot
│   ├── 04c_CAF_DEG_GSEA.R                   # DEG + GSEA per CAF subtype
│   └── 04d_CAF_GSEA_Heatmaps.R              # GSEA heatmaps for CAF subtypes
├── 05_Immune_Comparison/
│   ├── 05a_S100A10_SERPINE1_Correlation.R   # Correlation analysis in Fibroblast_CAF
│   ├── 05b_IFN_vs_myCAF_GSEA_Barplot.R      # Direct IFN_CAF vs myCAF DEG + GSEA
│   └── 05c_Immune_AS_vs_TM_DEG_GSEA.R       # Immune cell comparison: Ascites vs Tumor
├── 06_Macrophage_Analysis/
│   ├── 06a_Macrophage_Subpopulation_Integration.R  # Zoom-in: Macrophage re-clustering
│   ├── 06b_Macrophage_Annotation_Visualization.R   # Macrophage subtype annotation
│   └── 06c_Macrophage_GSEA_Heatmap.R               # Macrophage subtype GSEA heatmap
```

---

## Data Availability

Raw sequencing data (FASTQ) and processed count matrices are deposited at:  
**GEO accession:** [To be updated upon acceptance]

SoupX-corrected matrices (input to this pipeline) are available via the same accession.

---

## Software Requirements

All analyses were performed in R (≥ 4.3). Key packages:

| Package | Version | Purpose |
|---------|---------|---------|
| Seurat | ≥ 5.0 | Single-cell analysis framework |
| harmony | ≥ 1.2 | Batch correction |
| fgsea | ≥ 1.28 | Gene set enrichment analysis |
| msigdbr | ≥ 7.5 | MSigDB gene sets |
| ggplot2 | ≥ 3.5 | Visualization |
| patchwork | ≥ 1.2 | Plot composition |
| ComplexHeatmap | ≥ 2.18 | Heatmap visualization |
| SeuratWrappers | ≥ 0.3 | Seurat utility wrappers |
| glmGamPoi | ≥ 1.14 | SCTransform backend |

Run `utils/session_info.R` to install and capture the exact package environment.

---

## How to Run

Scripts are numbered and should be run sequentially. Each script sources its input
from the output of the preceding step.

### Step 1 — QC and Integration
```r
source("01_QC_Integration/01_QC_Harmony_Integration.R")
# Output: PeriMet_scRNAseq_integrated_harmony.rds
```

### Step 2 — Cell Type Annotation
```r
source("02_CellType_Annotation/02_CellType_Annotation.R")
# Input:  PeriMet_scRNAseq_integrated_harmony.rds
# Output: PeriMet_scRNAseq_integrated_harmony_celltyped.rds
```

### Step 3 — DEG + GSEA (all cell types)
```r
source("03_DEG_GSEA/03_DEG_GSEA_All_CellTypes.R")
# Input:  PeriMet_scRNAseq_integrated_harmony_celltyped.rds
# Output: Unbiased_celltype/Cluster_DEG_results/ and Cluster_GSEA_results/
```

### Step 4 — CAF Sub-analysis
```r
source("04_CAF_Analysis/04a_CAF_Subpopulation_Integration.R")
source("04_CAF_Analysis/04b_CAF_Annotation_Visualization.R")
source("04_CAF_Analysis/04c_CAF_DEG_GSEA.R")
source("04_CAF_Analysis/04d_CAF_GSEA_Heatmaps.R")
```

### Step 5 — S100A10 / SERPINE1 and Immune Comparison
```r
source("05_Immune_Comparison/05a_S100A10_SERPINE1_Correlation.R")
source("05_Immune_Comparison/05b_IFN_vs_myCAF_GSEA_Barplot.R")
source("05_Immune_Comparison/05c_Immune_AS_vs_TM_DEG_GSEA.R")
```

### Step 6 — Macrophage Sub-analysis
```r
source("06_Macrophage_Analysis/06a_Macrophage_Subpopulation_Integration.R")
source("06_Macrophage_Analysis/06b_Macrophage_Annotation_Visualization.R")
source("06_Macrophage_Analysis/06c_Macrophage_GSEA_Heatmap.R")
```

---

## Path Configuration

All scripts contain a `# ── USER PATHS ──` section near the top where input/output
directories must be updated to match your local or HPC environment before running.

---

## Sample Metadata

| Patient ID | Ascites | Tumor | Primary site |
|------------|---------|-------|--------------|
| PM_253 | PM_253_AS | PM_253_TM | Peritoneal |
| PM_267 | PM_267_AS | PM_267_TM | Gastric |
| PM_270 | PM_270_AS | PM_270_TM | Pelvic |
| PM_283 | PM_283_AS | PM_283_TM | Breast |
| PM_349 | PM_349_AS | PM_349_TM | Cervix |
| PM_360 | PM_360_AS | PM_360_TM | Colorectal |
| PM_378 | PM_378_AS | PM_378_TM | Colorectal |
| PM_396 | PM_396_AS | PM_396_TM | Ovary |
| PM_410 | PM_410_AS | PM_410_TM | Colorectal |
| PM_428 | PM_428_AS | PM_428_TM | Lung |

---

## Contact

For questions regarding the code, please contact the corresponding author or open a GitHub issue.
