# Script to result mapping

| Script | Main output(s) | Used for |
|---|---|---|
| `00_check_rds.R` | `00_RDS_Verification/rds_check_report.txt` | Methods: RDS structure check |
| `01_verify_rds_content.R` | `00_RDS_Verification/rds_detailed_check.txt` | Methods: RNA assay, counts, barcode, metadata verification |
| `02_sample_structure_analysis.R` | `02_Sample_Structure/02_sample_group.csv`, `02_sample_counts.csv`, `02_subcluster_counts.csv`, `02_subcluster_proportions.csv`, `02_group_proportions.csv` | Sample structure; Supplementary Table S1 |
| `03_check_matrix_archive.R` | `03_Matrix_Archive/03_matrix_file_list.txt` | Methods: COG matrix archive inventory |
| `04_inspect_matrix_metadata.R`, `04b_barcode_crosscheck.R` | `04_Barcode_Crosscheck/04_inspect_console.txt`, `04b_barcode_crosscheck.txt` | Methods: barcode/feature extraction and cross-check |
| `05_species_metadata_extract.R` | `05_Species_Metadata/05_species_cell_metadata.csv`, `05_species_sample_counts_wide.csv`, `05_species_object_summary.csv` | Five-species cell distribution; Fig. 1 / Table S2 |
| `06_barcode_crosscheck_all_species.R` | `06_Barcode_Matching/06_barcode_match_summary.csv`, `06_species_match_summary.csv` | Methods: 100% barcode matching |
| `07_species_subcluster_analysis.R` | `07_Subcluster_Analysis/07_subcluster_counts_proportions.csv`, `07_group_subcluster_summary.csv` | Subcluster proportions; Fig. 2 |
| `08_subcluster_statistical_test.R` | `08_Statistical_Test/08_subcluster_test_results.csv`, `08_sample_level_proportions.csv` | Wilcoxon + BH; Table 1 / Fig. 2 |
| `09_Nelongata_Barcode_Matching.R` | `09_Nelongata_Barcode/09_Nelongata_Cell_Annotation.csv`, `09_Nelongata_Barcode_Summary.csv` | N. elongata barcode matching |
| `10_Nelongata_COG_Pseudobulk.R` | `10_Pseudobulk/10_Nelongata_COG_Pseudobulk.mtx`, `10_COG_ID.txt`, `10_Pseudobulk_Metadata.csv`, `10_COG_Annotation.csv` | Methods: pseudobulk construction |
| `11_cog_annotation_check.R` | `10_Pseudobulk/11_COG_Annotation/10_COG_Annotation_Conflicts.csv` | Methods: COG annotation consistency |
| `12_Nelongata_Pseudobulk_QC.R` | `10_Pseudobulk/12_QC/12_Pseudobulk_QC.csv`, `12_Subcluster_Sample_Summary.csv` | QC; Supplementary Table S3 |
| `13_Nelongata_edgeR_DE.R` | `10_Pseudobulk/13_edgeR/*_DE_full.csv`, `13_Final_DE_Summary.csv`, MA plots | Exploratory DE; Fig. 3 / Table S4 |
| `14_Nelongata_Sensitivity_Analysis.R` | `10_Pseudobulk/14_Sensitivity/14_Nicotinamide_LOSO.csv`, `14_Nicotinamide_Stability.csv`, `14_Translation_Sensitivity.csv` | Sensitivity analysis; Fig. S1 / Table S5 |

All paths above are relative to `03_Results/`.


## Parameter note

For the Translation regulation exploratory edgeR analysis, the script uses
`min_cells = 5`. The sample-QC table shows that Pd2 has exactly 5 cells and is
the smallest sample in that subgroup, so this threshold retains all samples in
the analysis.
