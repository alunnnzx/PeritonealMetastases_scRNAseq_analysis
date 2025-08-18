# Data Availability Statement

## Raw Data
The raw single-cell RNA sequencing data analyzed in this study are available from the corresponding author upon reasonable request. Data sharing is subject to institutional review board approval and data use agreements.

## Processed Data
Processed Seurat objects and analysis results are available in the following formats:
- **Processed Seurat objects**: `.rds` files containing integrated and annotated data
- **Analysis results**: `.csv` and `.xlsx` files with differential expression results
- **Visualization files**: `.pdf` and `.jpg` files of all generated plots
- **Summary reports**: `.txt` files with analysis summaries

## Code Availability
All analysis code is available in this GitHub repository:
- **Repository**: [GitHub URL to be added]
- **DOI**: [Zenodo DOI to be added upon publication]
- **License**: MIT License

## Analysis Pipeline
The complete analysis pipeline consists of five main R scripts:
1. `01_data_import_and_preprocessing.R` - Data import, QC, and integration
2. `02_differential_expression_analysis.R` - DEG analysis and cell type annotation
3. `03_gene_expression_analysis.R` - S100A10 and SERPINE1 expression analysis
4. `04_fibroblast_subpopulation_analysis.R` - CAF subpopulation analysis
5. `05_main_analysis_pipeline.R` - Main orchestration script

## Software Requirements
- R version 4.2.0 or higher
- Seurat version 4.2.0 or higher
- Additional R packages as specified in `requirements.txt`

## Reproducibility
All analyses are fully reproducible with the provided code and parameters documented in `analysis_parameters.txt`. Random seeds are set to ensure reproducibility.

## Contact Information
For data access requests or technical questions regarding the analysis:
- **Corresponding Author**: [Your Name]
- **Email**: [Your Email]
- **Institution**: [Your Institution]

## Citation
If you use this code in your research, please cite:
[Citation information to be added upon publication]

## License
This code is released under the MIT License. See LICENSE file for details.
