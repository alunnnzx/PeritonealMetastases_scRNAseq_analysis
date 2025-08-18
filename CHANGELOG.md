# Changelog

All notable changes to the Peritoneal Metastases scRNA-seq Analysis pipeline will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [1.0.0] - 2024-01-15

### Added
- Initial release of the complete scRNA-seq analysis pipeline
- **01_data_import_and_preprocessing.R**: Data import, QC, integration, and clustering
- **02_differential_expression_analysis.R**: DEG analysis, enrichment, and cell type annotation
- **03_gene_expression_analysis.R**: S100A10 and SERPINE1 expression analysis
- **04_fibroblast_subpopulation_analysis.R**: Enhanced CAF subpopulation analysis
- **05_main_analysis_pipeline.R**: Main orchestration script
- **requirements.txt**: Package installation and dependency management
- **README.md**: Comprehensive documentation
- **example_usage.R**: Usage examples and demonstrations

### Features
- Complete scRNA-seq analysis workflow from raw data to publication-ready results
- Comprehensive quality control and data preprocessing
- Advanced differential expression analysis with multiple statistical tests
- Sophisticated cell type annotation using marker gene scoring
- Enhanced fibroblast subpopulation analysis with CAF subtype identification
- Publication-quality visualizations (UMAP, violin plots, dot plots, correlation plots)
- Correlation analysis between S100A10 and SERPINE1 expression
- Ratio-based analysis for gene expression patterns
- Multiple enrichment analysis databases (WikiPathways, KEGG, GO, PanglaoDB)
- Flexible configuration system for analysis parameters
- Comprehensive error handling and progress reporting
- Command-line interface support
- Automated summary report generation

### Technical Details
- Modular function-based architecture
- Reproducible analysis with fixed random seeds
- Comprehensive documentation and comments
- Professional error handling with tryCatch
- Multiple output formats (RDS, CSV, Excel, PDF, JPEG)
- Optimized for publication-quality figures
- Cross-platform compatibility

### Analysis Components
- **Data Preprocessing**: Import, QC, integration, dimensionality reduction, clustering
- **DEG Analysis**: Cluster markers, enrichment analysis, cell type annotation
- **Gene Expression**: S100A10/SERPINE1 analysis, cell type distribution, correlation
- **Fibroblast Analysis**: CAF subpopulations, enhanced scoring, ratio analysis
- **Visualization**: UMAP, violin plots, dot plots, feature plots, correlation plots

### Output Files
- Processed Seurat objects (.rds)
- Analysis plots (.pdf, .jpg)
- Results tables (.csv, .xlsx)
- Summary reports (.txt)
- Session information and parameters

### Dependencies
- R 4.2.0+
- Seurat 4.2.0
- ggplot2 3.3.6
- dplyr 1.0.10
- enrichR 3.1
- writexl 1.4.1
- openxlsx 4.2.5
- patchwork 1.1.2
- gridExtra 2.3
- RColorBrewer 1.1-3
- ggrepel 0.9.1
- scales 1.2.1
- rhdf5 2.40.0
- monocle 2.24.0
- NMF 0.24.0
- ggalluvial 0.12.3

### Known Issues
- None in current version

### Future Enhancements
- Integration with additional analysis tools
- Support for additional data formats
- Enhanced visualization options
- Additional statistical tests
- Performance optimizations
