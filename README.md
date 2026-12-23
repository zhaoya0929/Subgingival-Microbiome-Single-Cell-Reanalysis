# Subgingival Microbiome Single-Cell Reanalysis

## Overview

This repository contains the scripts and results for an independent
reanalysis of publicly available single-cell transcriptomic data from
the subgingival microbiome.

The reanalysis focuses on microbial cell-state composition, sample-level
statistical inference, pseudobulk differential expression, and
sensitivity analyses.

## Original Study and Data

The original study was published in *Cell Host & Microbe* (2026).

-   **Original publication:**
    [10.1016/j.chom.2026.01.017](https://doi.org/10.1016/j.chom.2026.01.017)
-   **Processed data:**
    [Figshare](https://figshare.com/s/867dbfdd7997e78d6e71)
-   **Original authors' code:**
    [WangycLab/SGM_code](https://github.com/WangycLab/SGM_code)

Sequencing data accessions:

-   Single-cell RNA sequencing: CRA023798
-   *N. elongata* whole-genome sequencing: CRA026826
-   16S rRNA sequencing: CRA030816

## Analyses

This repository includes:

1.  Data quality control and sample annotation.
2.  Barcode matching and cell-level metadata verification.
3.  Microbial subcluster composition and proportion analysis.
4.  Pseudobulk matrix construction and quality control.
5.  edgeR differential expression analysis.
6.  Leave-one-sample-out and sensitivity analyses.

## Repository Structure

-   `01_Data/`: Data sources, sample annotations, and data
    documentation.
-   `02_Scripts/`: R scripts for the complete analysis workflow.
-   `03_Results/`: Processed results, statistical summaries, and
    figures.
-   `docs/`: Reproducibility instructions and supplementary
    documentation.

## Reproducibility

The analysis was implemented in R. Package versions are documented in
`renv.lock`.

To reproduce the analysis, configure the input data paths and run:

``` r
source("run_all.R")
```

Detailed instructions are provided in `docs/`.

## Citation

If you use this repository, please cite the original study and this
independent reanalysis repository.

-   **Original study:** https://doi.org/10.1016/j.chom.2026.01.017
-   **Repository:**
    https://github.com/zhaoya0929/Subgingival-Microbiome-Single-Cell-Reanalysis
-   **Archived release (v1.0.0):**
    https://doi.org/10.5281/zenodo.25553812
