# Reproduction guide

## 1. Obtain the source data

Raw RDS objects and the original expression-matrix archive are not included.
Follow `01_Data/DATA_SOURCES.md` to obtain the species-specific RDS objects, expression-matrix archive, and COG annotation from the original authors’ Figshare record. Access to the supplied Figshare files may require permission from the data provider. Place the files in a local workspace with this structure:

```text
<PROJECT_DIR>/
├── 01_RDS/
├── 03_Expression_Matrix/
├── 05_Metadata/
└── 07_Results/
```

Do not upload source data to this repository unless the original provider's
licence explicitly permits redistribution.

## 2. Configure paths

Copy `.Renviron.example` to `.Renviron` in the repository root and set
`SUBGINGIVAL_PROJECT_DIR` to the local workspace. `SUBGINGIVAL_REPO_DIR` may also be set
to the repository root. Alternatively, export the variables in the shell.

## 3. Restore the software environment

Use R 4.6.2 and Bioconductor 3.24 as the reference environment. To restore the
recorded package environment:

```r
install.packages("renv")
renv::restore()
```

The lockfile records package versions; system-level dependencies and platform
differences may still require attention.

## 4. Run the pipeline

From the repository root, run:

```bash
Rscript run_all.R
```

`run_all.R` is the only recommended full-pipeline entry point. It launches
each numbered script in a separate R process and stops when a stage fails.
This avoids shared-workspace side effects from scripts that clear objects.

To reproduce a single stage, run for example:

```bash
Rscript 02_Scripts/13_Nelongata_edgeR_DE.R
```

Run individual scripts from the repository root so that `config.R` can be
located correctly.

## 5. Verify outputs

Generated results are written to `SUBGINGIVAL_RESULT_DIR` (default:
`<SUBGINGIVAL_PROJECT_DIR>/07_Results/`). The archived results under `03_Results/`
are the reference outputs supplied with this repository.

Compare regenerated outputs with the archived results. Differences should be
investigated and documented; do not overwrite the archived reference outputs
without recording a new version.

## 6. Entry point

The 16 scripts in `02_Scripts/` share path configuration via `02_Scripts/config.R`.
`run_all.R` is the recommended full-pipeline entry point.
