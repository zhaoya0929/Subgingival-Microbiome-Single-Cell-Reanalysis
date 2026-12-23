# Subgingival microbiome data sources and download notes

## 1. Original publication

Ding et al. (2026), *Single-cell profiling of the subgingival bacteria reveals transcriptional heterogeneity and niche-specific programs*. **Cell Host & Microbe**.

- DOI: https://doi.org/10.1016/j.chom.2026.01.017

## 2. Processed data used in this reanalysis

The processed data were obtained from the original authors' Figshare dataset:

- Dataset title: *Microbial single-cell transcriptomics of subgingival microbiome in health control and periodontitis*
- Figshare share URL: https://figshare.com/s/867dbfdd7997e78d6e71
- Licence displayed on the page: Creative Commons Attribution 4.0 International (CC BY 4.0).

The Figshare page lists nine files. The files directly used in this reanalysis are:

| File | Role in this reanalysis |
|---|---|
| `N.elongata.rds` | Species-specific Seurat object; used for the *N. elongata* analyses |
| `L.mirabilis.rds` | Species-specific Seurat object; used for species-level metadata/subcluster analyses |
| `P.gingivalis.rds` | Species-specific Seurat object; used for species-level metadata/subcluster analyses |
| `P.intermedia.rds` | Species-specific Seurat object; used for species-level metadata/subcluster analyses |
| `T.denticola.rds` | Species-specific Seurat object; used for species-level metadata/subcluster analyses |
| `matrices.tar.gz` | Per-sample expression matrices and per-sample `features.tsv.gz` files (`COG_ID`, `Gene`, `Feature_type`), which are the source of the COG annotation used in this reanalysis |

The same Figshare page also lists `COG_annotation.tsv.gz`, `seurat_object_celltype.rds`, and `seurat_object_all_species.rds`. These three files are **not required inputs** for the analysis pipeline documented here:
- `COG_annotation.tsv.gz`: genome-level gene-to-COG annotation including `product`, `COG_Category`, and `COG_Function`. The current pipeline does not read this file; COG identifiers and gene names are taken directly from the `features.tsv.gz` files inside `matrices.tar.gz`. It may be useful as an optional resource for functional-category annotation of candidate COGs.
- `seurat_object_celltype.rds` and `seurat_object_all_species.rds`: large combined objects listed for provenance only; the five species-specific RDS objects are used instead.

The original raw/processed data files are not redistributed in this repository. Download the required files from the Figshare source link above. The local directory names expected by the scripts are documented in `docs/01_reproduction.md` and `.Renviron.example`.

## 3. Original authors' analysis code

- Repository: https://github.com/WangycLab/SGM_code
- Purpose: original authors' scripts and supporting metadata for the published study.
- This repository contains an independent secondary analysis. The original authors' scripts are cited as provenance and are not presented as our own code.

## 4. Sequencing-data accessions listed by the original authors

The original authors' GitHub README lists the following Genome Sequence Archive (GSA) accessions:

| Data type | Archive | Accession |
|---|---|---|
| Single-cell RNA sequencing | GSA | `CRA023798` |
| *N. elongata* whole-genome sequencing | GSA | `CRA026826` |
| 16S rRNA sequencing | GSA | `CRA030816` |

These sequencing accessions are distinct from the Figshare processed-data share link. They should not be treated as substitutes for the processed RDS objects and expression matrices used in this reanalysis.

## 5. File sizes and local inputs

The original Figshare page lists nine files with a combined download size of approximately 19.03 GB. The six files listed in Section 2 are the required inputs for this project. File sizes can change if the data provider updates the record; use the live Figshare page as the authoritative source.

## 6. Data-use and attribution

The Figshare record identifies the source dataset and displays the CC BY 4.0 licence. Users reusing the source data should attribute the original authors and cite the original publication and Figshare record.

This repository's MIT licence applies only to original code and documentation for which the repository contributors hold the relevant rights. It does not relicense the source dataset or third-party code.
