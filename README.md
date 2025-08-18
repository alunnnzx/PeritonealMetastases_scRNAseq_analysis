# Peritoneal Metastases scRNA-seq Analysis

This repository contains the analysis pipeline for single-cell RNA sequencing (scRNA-seq) data from peritoneal metastases samples, focusing on carcinoma samples and the analysis of S100A10 and SERPINE1 gene expression patterns. The raw and processed single-cell RNA sequencing data generated in this study have been deposited in the Gene Expression Omnibus (GEO) under accession number GSE305534. 

## Overview

This analysis pipeline performs comprehensive scRNA-seq analysis including:
- Data preprocessing and quality control
- Cell type identification and annotation
- Differential expression analysis
- Gene expression pattern analysis (S100A10, SERPINE1)
- Fibroblast subpopulation analysis

## Repository Structure

```
PeritonealMetastases_scRNAseq_analysis/
├── R/                          # R analysis scripts
│   ├── 01_data_import_and_preprocessing.R
│   ├── 02_differential_expression_analysis.R
│   ├── 03_gene_expression_analysis.R
│   ├── 04_fibroblast_subpopulation_analysis.R
│   └── 05_main_analysis_pipeline.R
├── data/                       # Data directory (not included in repo)
│   ├── raw/                    # Raw h5 files
│   └── example/                # Example data files
├── output/                     # Analysis outputs
│   ├── figures/                # Generated plots
│   └── tables/                 # Results tables
├── docs/                       # Documentation
├── scripts/                    # Utility scripts
├── tests/                      # Test files
├── results/                    # Final results
├── requirements.txt            # R package requirements
└── README.md                   # This file
```

## Installation

### Prerequisites

- R (version 4.0 or higher)
- RStudio (recommended)

### Required R Packages

Install the required R packages using the following command:

```r
# Install required packages
install.packages(c("Seurat", "ggplot2", "dplyr", "openxlsx", "enrichR", 
                   "patchwork", "gridExtra", "writexl", "NMF", "ggalluvial"))

# Install Bioconductor packages
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

BiocManager::install(c("monocle", "rhdf5", "CellChat"))
```

Alternatively, you can install all packages using the requirements file:

```r
# Source the requirements file
source("requirements.txt")
```

## Usage

### Quick Start

1. **Prepare your data**: Place your h5 files in the `data/raw/` directory
2. **Run the complete pipeline**:

```r
# Load the main pipeline
source("R/05_main_analysis_pipeline.R")

# Run the analysis
results <- run_example_analysis(
  data_path = "data/raw/",
  output_path = "output/"
)
```

### Command Line Usage

You can also run the pipeline from the command line:

```bash
Rscript R/05_main_analysis_pipeline.R data/raw/ output/
```

### Step-by-Step Analysis

If you prefer to run individual analysis steps:

```r
# Step 1: Data preprocessing
source("R/01_data_import_and_preprocessing.R")
data.combined <- main_preprocessing("data/raw/", "output/")

# Step 2: Differential expression analysis
source("R/02_differential_expression_analysis.R")
annotated_data <- main_deg_analysis(data.combined, "output/")

# Step 3: Gene expression analysis
source("R/03_gene_expression_analysis.R")
gene_results <- main_gene_expression_analysis(annotated_data, "output/")

# Step 4: Fibroblast subpopulation analysis
source("R/04_fibroblast_subpopulation_analysis.R")
fibroblast_results <- main_fibroblast_analysis(annotated_data, "output/")
```

## Analysis Components

### 1. Data Preprocessing (`01_data_import_and_preprocessing.R`)

- **Input**: h5 files from 10X Genomics
- **Output**: Processed and integrated Seurat object
- **Steps**:
  - Import h5 files
  - Quality control filtering
  - Data normalization
  - Batch correction using CCA
  - Dimensionality reduction (PCA, UMAP)
  - Clustering

### 2. Differential Expression Analysis (`02_differential_expression_analysis.R`)

- **Input**: Processed Seurat object
- **Output**: Cell type annotations and marker genes
- **Steps**:
  - Find cluster markers
  - Enrichment analysis (WikiPathways, KEGG, GO)
  - Cell type annotation using marker genes
  - Generate annotation tables

### 3. Gene Expression Analysis (`03_gene_expression_analysis.R`)

- **Input**: Annotated Seurat object
- **Output**: Gene expression visualizations and statistics
- **Steps**:
  - S100A10 and SERPINE1 expression analysis
  - Cell type distribution analysis
  - Correlation analysis between genes
  - Generate various plots (violin, bubble, feature, dot plots)

### 4. Fibroblast Subpopulation Analysis (`04_fibroblast_subpopulation_analysis.R`)

- **Input**: Annotated Seurat object
- **Output**: Fibroblast subpopulation analysis results
- **Steps**:
  - Extract fibroblast cells
  - Identify subpopulations based on S100A10/SERPINE1 expression
  - CAF gene analysis
  - Trajectory analysis using Monocle
  - Cell-cell communication analysis using CellChat

## Data Requirements
The raw and processed single-cell RNA sequencing data generated in this study have been deposited in the Gene Expression Omnibus (GEO) under accession number GSE305534. 

### Input Data Format

- **File format**: h5 files from 10X Genomics
- **Sample naming**: P_2_A, P_2_T, P_4_A, P_4_T, P_5_A, P_5_T
  - P_2_A: Patient 2 Ascites
  - P_2_T: Patient 2 Tumor
  - etc.

### Expected Data Structure

```
data/raw/
├── P_2_A.h5
├── P_2_T.h5
├── P_4_A.h5
├── P_4_T.h5
├── P_5_A.h5
└── P_5_T.h5
```

## Output Files

### Generated Files

The pipeline generates the following output files:

#### Processed Data
- `carcinoma_processed_data.rds`: Processed Seurat object
- `carcinoma_annotated_data.rds`: Annotated Seurat object
- `fibroblast_analyzed_data.rds`: Fibroblast analysis results

#### Plots
- `umap_sample_carcinoma.jpg`: UMAP colored by sample
- `umap_cluster_carcinoma.jpg`: UMAP colored by cluster
- `cell_type_umap_carcinoma.pdf`: UMAP colored by cell type
- `S100A10_expression_violin_box_plot.pdf`: S100A10 expression violin plot
- `SERPINE1_expression_violin_box_plot.pdf`: SERPINE1 expression violin plot
- `correlation_S100A10_SERPINE1_annotated.pdf`: Correlation plot

#### Results Tables
- `cluster_markers.xlsx`: Cluster marker genes
- `enrichment_results.csv`: Enrichment analysis results
- `celltype_annotation.csv`: Cell type annotation table
- `deg.fibro.SERPINE1vsS100A10.csv`: Fibroblast DEG results

#### Reports
- `analysis_summary.txt`: Summary report of the analysis

## Key Findings

### Cell Types Identified

The analysis identified the following cell types:
- Macrophages
- T cells
- NK cells
- B cells
- Plasma cells
- Dendritic cells
- Mast cells
- Fibroblasts
- Endothelial cells
- Epithelial cells
- Neutrophils

### Fibroblast Subpopulations

Four fibroblast subpopulations were identified based on S100A10 and SERPINE1 expression:
- SERPINE1_enriched
- S100A10_enriched
- Both_positive
- Both_negative

## Configuration

You can modify analysis parameters in the configuration section of `05_main_analysis_pipeline.R`:

```r
config <- list(
  min_cells = 3,
  min_features = 200,
  n_features = 2000,
  n_pcs = 20,
  resolution = 0.4,
  min_nFeature_RNA = 500,
  max_nFeature_RNA = 5000,
  max_percent_mt = 20
)
```

## Troubleshooting

### Common Issues

1. **Package installation errors**:
   - Ensure you have the latest version of R
   - Install Bioconductor packages using BiocManager
   - Check package dependencies

2. **Memory issues**:
   - Reduce the number of features (`n_features`)
   - Use fewer PCs (`n_pcs`)
   - Process samples in batches

3. **File path errors**:
   - Ensure data files are in the correct directory
   - Check file permissions
   - Use absolute paths if needed


```

## License

This project is licensed under the MIT License - see the LICENSE file for details.
