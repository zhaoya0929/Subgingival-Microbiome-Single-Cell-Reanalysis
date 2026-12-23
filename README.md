# Subgingival-Microbiome-Single-Cell-Reanalysis

Reproducible reanalysis of a public single-cell microbiome dataset (the subgingival microbiome). The analysis covers five dominant species (*Neisseria elongata*, *Lautropia mirabilis*, *Prevotella intermedia*, *Porphyromonas gingivalis*, *Treponema denticola*), with a focus on within-species subcluster proportions and COG functional expression in *N. elongata*.

- **Version**: v1.0.0
- **GitHub repository**: [zhaoya0929/Subgingival-Microbiome-Single-Cell-Reanalysis](https://github.com/zhaoya0929/Subgingival-Microbiome-Single-Cell-Reanalysis)
- **Original study DOI**: [10.1016/j.chom.2026.01.017](https://doi.org/10.1016/j.chom.2026.01.017)
- **Processed data source**: [Figshare share page](https://figshare.com/s/867dbfdd7997e78d6e71) (see `01_Data/DATA_SOURCES.md` for the source file inventory)
- **Original authors' code**: [WangycLab/SGM_code](https://github.com/WangycLab/SGM_code)
- **GSA accessions listed by the original authors**: CRA023798 (single-cell RNA-seq), CRA026826 (*N. elongata* genome), CRA030816 (16S rRNA)

---

## 1. Software environment

| Item | Version / note |
|---|---|
| Operating system | Windows 11 x64 (build 26300) |
| R | 4.6.2 (2026-10-29 ucrt), x86_64 |
| RStudio | 2026.12.0-298 (optional; scripts also run with `Rscript`) |
| CRAN mirror | TUNA `https://mirrors.tuna.tsinghua.edu.cn/CRAN/` |
| Bioconductor | 3.24, TUNA mirror |

Key R packages (full package inventory is in `01_Data/package_versions.csv` and `renv.lock`; the reference R/platform record is in `sessionInfo.txt`):

| Package | Version | Purpose |
|---|---|---|
| Seurat / SeuratObject | 6.0.1 / 5.4.0 | Read single-species objects and metadata |
| Matrix | 1.7-8 | Sparse matrices |
| dplyr / tidyr / stringr / readr | 1.2.1 / 1.3.2 / 1.6.0 / 2.2.0 | Data wrangling |
| ggplot2 / patchwork | 4.0.5 / 1.3.2 | Plotting |
| data.table / openxlsx | 1.18.6.1 / 4.2.9 | Large table I/O |
| edgeR / limma / statmod | 5.0.0 / 4.0.1 / 1.5.3 | Differential expression (quasi-likelihood) |

Install dependencies:

```r
install.packages(c("Seurat", "SeuratObject", "Matrix", "dplyr", "ggplot2",
                   "patchwork", "data.table", "readr", "tidyr", "stringr", "openxlsx"))
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
options(BioC_mirror = "https://mirrors.tuna.tsinghua.edu.cn/bioconductor")
BiocManager::install(c("edgeR", "limma", "statmod"))
```

> `renv.lock` was generated with `renv::snapshot()` from the reference environment and records 132 packages; the Bioconductor version is 3.24. This repository does not include an auto-activating `.Rprofile`, so the shared R library is not overridden. To use an isolated environment, run `install.packages("renv"); renv::activate(); renv::restore()`. `sessionInfo.txt` records the reference R/platform details; `01_Data/package_versions.csv` records the package inventory, and `renv.lock` records the dependency snapshot.

---

## 2. Repository structure

```text
Subgingival-Microbiome-Single-Cell-Reanalysis/
├── README.md                    # This file
├── LICENSE                      # MIT license
├── CITATION.cff                 # GitHub "Cite this repository" metadata
├── FILE_MANIFEST.csv            # File inventory with size, SHA256 and role
├── checksums.sha256             # Repository-wide checksums
├── .Renviron.example            # Environment variable template
├── .gitignore
├── .gitattributes
├── run_all.R                    # Run all modular scripts in the correct order
├── sessionInfo.txt              # Reference R/platform record
├── renv.lock                    # renv::snapshot() lockfile (132 packages)
├── 01_Data/
│   ├── DATA_SOURCES.md          # Raw data sources, download list, checks
│   ├── DATA_DICTIONARY.md       # Field and object-structure dictionary
│   ├── SAMPLE_ANNOTATION.md     # 16-sample grouping and cell distribution
│   ├── key_packages.csv         # Key package versions
│   └── package_versions.csv     # All installed package versions
├── 02_Scripts/
│   ├── config.R                 # Environment variables and path resolution
│   └── 00_check_rds.R ... 14_Nelongata_Sensitivity_Analysis.R
│                                # 16 repository-ready analysis scripts
├── 03_Results/                  # 65 archived result files, organised by stage
│   ├── 00_RDS_Verification/
│   ├── 02_Sample_Structure/
│   ├── 03_Matrix_Archive/
│   ├── 04_Barcode_Crosscheck/
│   ├── 05_Species_Metadata/
│   ├── 06_Barcode_Matching/
│   ├── 07_Subcluster_Analysis/
│   ├── 08_Statistical_Test/
│   ├── 09_Nelongata_Barcode/
│   └── 10_Pseudobulk/
│       ├── 10_*                 # COG pseudobulk matrix, IDs, metadata, annotation
│       ├── 11_COG_Annotation/
│       ├── 12_QC/
│       ├── 13_edgeR/
│       └── 14_Sensitivity/
└── docs/
    ├── 01_reproduction.md       # Reproduction guide
    ├── 02_script_result_map.md  # Script-to-result-to-figure mapping
    ├── 03_data_availability.md  # Data availability notes
    └── 04_software_environment.md
```

**Raw source data are not redistributed.** See `01_Data/DATA_SOURCES.md` for the Figshare source, file inventory, and licence.

All 16 analysis scripts in `02_Scripts/` use shared path configuration via `02_Scripts/config.R`. The MIT licence applies only to original code and documentation for which the repository authors hold the relevant rights; it does not relicense source data or third-party materials.

---

## 3. Requested analysis items and script mapping

| Item | Analysis | Scripts in `02_Scripts/` | Result directory |
|---|---|---|---|
| 01 | Raw data reading and sample annotation | `00_check_rds.R`, `01_verify_rds_content.R`, `02_sample_structure_analysis.R` | `00_RDS_Verification/`, `02_Sample_Structure/` |
| 02 | Barcode and cell-annotation checks | `04b_barcode_crosscheck.R`, `06_barcode_crosscheck_all_species.R`, `09_Nelongata_Barcode_Matching.R` | `04_Barcode_Crosscheck/`, `06_Barcode_Matching/`, `09_Nelongata_Barcode/` |
| 03 | COG annotation conflict check | `11_cog_annotation_check.R` | `10_Pseudobulk/11_COG_Annotation/` |
| 04 | Pseudobulk matrix construction | `03_check_matrix_archive.R`, `04_inspect_matrix_metadata.R`, `05_species_metadata_extract.R`, `10_Nelongata_COG_Pseudobulk.R` | `03_Matrix_Archive/`, `04_Barcode_Crosscheck/`, `05_Species_Metadata/`, `10_Pseudobulk/` |
| 05 | Pseudobulk QC | `12_Nelongata_Pseudobulk_QC.R` | `10_Pseudobulk/12_QC/` |
| 06 | Subcluster sample support | `12_Nelongata_Pseudobulk_QC.R` (`12_Subcluster_Sample_Summary.csv`) | `10_Pseudobulk/12_QC/` |
| 07 | Cell-proportion differences | `07_species_subcluster_analysis.R`, `08_subcluster_statistical_test.R` | `07_Subcluster_Analysis/`, `08_Statistical_Test/` |
| 08 | edgeR differential expression | `13_Nelongata_edgeR_DE.R` | `10_Pseudobulk/13_edgeR/` |
| 09 | Nicotinamide LOSO analysis | `14_Nelongata_Sensitivity_Analysis.R` (section 2) | `10_Pseudobulk/14_Sensitivity/` |
| 10 | Translation sensitivity analysis | `14_Nelongata_Sensitivity_Analysis.R` (section 3) | `10_Pseudobulk/14_Sensitivity/` |
| 11 | Result summary | `13_Nelongata_edgeR_DE.R` (`13_Final_DE_Summary.csv`), `14_Nelongata_Sensitivity_Analysis.R` (`14_Sensitivity_Summary.txt`) | `10_Pseudobulk/13_edgeR/`, `10_Pseudobulk/14_Sensitivity/` |

> Items 09 and 10 are produced by the same script (`14_Nelongata_Sensitivity_Analysis.R`, two sections). `04b` is a supplementary cross-check of `04`.

---

## 4. Analysis flow and run order

All scripts run in numeric order. Paths are read from environment variables by `02_Scripts/config.R`; see `docs/01_reproduction.md`. Place raw data in a common workspace as described in `01_Data/DATA_SOURCES.md` and set `SUBGINGIVAL_PROJECT_DIR`.

| Stage | Script | Input | Output | Reads expression matrix? |
|---|---|---|---|---|
| 00 | `00_check_rds.R` | N.elongata.rds | Object structure report | No |
| 01 | `01_verify_rds_content.R` | five species RDS | counts/barcode/annotation checks | No |
| 02 | `02_sample_structure_analysis.R` | species metadata | sample/subcluster proportion CSVs | No |
| 03 | `03_check_matrix_archive.R` | matrices.tar.gz | archive inventory | No |
| 04 | `04_inspect_matrix_metadata.R` | archive | three-sample features/barcodes | No (annotation files only) |
| 04b | `04b_barcode_crosscheck.R` | RDS + matrix barcodes | cross-check report | No |
| 05 | `05_species_metadata_extract.R` | five species RDS | 30,605-cell metadata | No (metadata only) |
| 06 | `06_barcode_crosscheck_all_species.R` | metadata + archive | five-species match rates | No |
| 07 | `07_species_subcluster_analysis.R` | species metadata | subcluster statistics and proportions | No |
| 08 | `08_subcluster_statistical_test.R` | subcluster proportions | Wilcoxon + BH results | No |
| 09 | `09_Nelongata_Barcode_Matching.R` | N.elongata.rds + archive | barcode matching and cell annotation | No |
| 10 | `10_Nelongata_COG_Pseudobulk.R` | annotation + archive | 42,371 x 79 pseudobulk matrix | **Yes** (per sample) |
| 11 | `11_cog_annotation_check.R` | COG annotation table | conflict check | No |
| 12 | `12_Nelongata_Pseudobulk_QC.R` | matrix + metadata | QC and sample support | No |
| 13 | `13_Nelongata_edgeR_DE.R` | matrix + metadata | edgeR QL results + MA plots | No (reads built matrix) |
| 14 | `14_Nelongata_Sensitivity_Analysis.R` | matrix + metadata | LOSO and Pd2 sensitivity | No |

Memory note: the main object `N.elongata.rds` is about 378 MB uncompressed; 16 GB RAM is sufficient. The 13.78 GB all-species object was not used and should not be loaded on this machine.

`run_all.R` is the sole recommended full-pipeline entry point. It launches each numbered script in a separate R process, preventing workspace-clearing commands in one script from affecting the next. Run individual scripts when reproducing a specific stage.

---

## 5. Key parameters

| Parameter | Value | Source |
|---|---|---|
| Species | five (primary: *N. elongata*) | all scripts |
| Groups | HC vs Pd | metadata `group` |
| Unit of analysis | independent biological samples (not cells) | scripts 07/08/13/14 |
| Proportion test | Wilcoxon rank-sum + BH (within each species) | `08_subcluster_statistical_test.R` |
| Cell-count filter | primary analyses >= 10 cells; Translation exploratory analysis >= 5 cells (Pd2 has exactly 5 cells) | `13_Nelongata_edgeR_DE.R` |
| Differential expression | edgeR quasi-likelihood (`glmQLFit`/`glmQLFTest`), contrast Pd vs HC (coef = 2) | `13_Nelongata_edgeR_DE.R` |
| Normalisation | TMM (`calcNormFactors`) | scripts 10/13/14 |
| Low-expression filter | `filterByExpr` | scripts 13/14 |
| Multiple testing | Benjamini-Hochberg, FDR < 0.05 | scripts 08/13 |
| MA plot | `plotMD`, `status = decideTests()` | `13_Nelongata_edgeR_DE.R` |

**edgeR 5.0.0 compatibility**: the scripts use `decideTests()` (the S3 generic that replaced `decideTestsDGE()` in edgeR 5.0.0) and explicitly load `library(limma)` so that the method is available.

---

## 6. Main results summary

- Five species: 30,605 cells; *N. elongata*: 5,204 cells detected in 11 samples, with 100% barcode matching.
- Subcluster proportions: in *N. elongata*, Translation regulation decreased in Pd (raw p = 0.0298) and Binding-effector decreased (raw p = 0.0334); Nicotinamide metabolism (raw p = 0.219) and Twitching motility (raw p = 0.395) showed only directional mean differences. None of the 23 tests remained significant after BH correction (FDR < 0.05: 0).
- COG pseudobulk: 42,371 COGs x 79 sample-subcluster combinations; total counts 1,412,259.
- edgeR: no COG reached FDR < 0.05 in Nicotinamide metabolism, Twitching motility, or Translation regulation. Minimum FDR for Nicotinamide was 0.0687; the small Pd sample size (n = 3) is the main limitation.
- Sensitivity: 20 candidate Nicotinamide COGs had consistent direction across the 6-11 evaluable leave-one-out models; removing Pd8 reduced mean |logFC| from about 1.35 to about 0.71. After excluding Pd2, 98.9% of Translation COGs kept their direction. Candidates were selected from the full data, so this is a stability description, not independent validation.
- Interpretation boundary: exploratory, directionally consistent, and statistically underpowered. These results must not be described as "significant".

**Important manuscript-use notes**:

- Differential expression and proportion tests are exploratory; no COG or subcluster proportion reached FDR < 0.05. Do not write "significantly up-regulated" or "significantly down-regulated".
- Report sample sizes per analysis: proportion tests used HC 7 / Pd 4 for *N. elongata*; edgeR used HC 6 / Pd 3 for Nicotinamide and HC 7 / Pd 3 for Twitching and Translation.
- Script 14 did not apply the ">= 10 cells" filter used in script 13, and candidate COGs came from the full data. It tests directional stability of that candidate set, not independent validation.
- The authors' original `figure5.R` performed a sample-level Wilcoxon test on the same `celltype_sub` with Bonferroni correction; the methods section should state the differences in sample inclusion and multiple-testing correction.

Key result files:
- `03_Results/08_Statistical_Test/08_subcluster_test_results.csv`
- `03_Results/10_Pseudobulk/13_edgeR/13_Final_DE_Summary.csv`
- `03_Results/10_Pseudobulk/14_Sensitivity/14_Nicotinamide_Stability.csv`

---

## 7. Reproduction

1. Obtain raw data as described in `01_Data/DATA_SOURCES.md` and place it in a common workspace (for example `<PROJECT_DIR>/`).
2. Copy `.Renviron.example` to `.Renviron` and set `SUBGINGIVAL_PROJECT_DIR` and `SUBGINGIVAL_REPO_DIR`, or export these variables in your shell.
3. Restore the recorded package environment with `renv::restore()`; see `docs/04_software_environment.md`.
4. From the repository root, run:
   ```bash
   Rscript run_all.R
   ```
   A single script can be run as `Rscript 02_Scripts/13_Nelongata_edgeR_DE.R`.
5. Results are written to `SUBGINGIVAL_RESULT_DIR` (default `<PROJECT_DIR>/07_Results/`); `03_Results/` in this repository is an archived copy.
6. Verify against `FILE_MANIFEST.csv` / `checksums.sha256` and the matching files in `03_Results/`.

---

## 8. Citation and licence

- Original study: Ding et al. (2026), *Cell Host & Microbe*, DOI: [10.1016/j.chom.2026.01.017](https://doi.org/10.1016/j.chom.2026.01.017).
- Processed data: [Figshare share page](https://figshare.com/s/867dbfdd7997e78d6e71). The page displays CC BY 4.0.
- Original authors' code: [WangycLab/SGM_code](https://github.com/WangycLab/SGM_code).
- GSA accessions listed by the original authors: CRA023798 (single-cell RNA-seq), CRA026826 (*N. elongata* whole-genome sequencing), CRA030816 (16S rRNA sequencing).
- Code licence: MIT (see `LICENSE`)
- Software citation metadata: `CITATION.cff`; GitHub shows a "Cite this repository" button.

This repository contains an independent secondary analysis. Original source files are not redistributed. Access to the source Figshare files may require permission from the data provider; see `01_Data/DATA_SOURCES.md`.
