# Software environment

## Reference environment

- Operating system: Windows 11 x64 (build 26300)
- R: 4.6.2 (ucrt, x86_64)
- Bioconductor: 3.24
- RStudio: 2026.12.0-298 (optional; scripts can be run with `Rscript`)

## Package records

`renv.lock` is the package dependency snapshot used to restore the project
library. `01_Data/package_versions.csv` is the recorded package inventory.
`01_Data/key_packages.csv` lists packages most relevant to the analysis.

The root `sessionInfo.txt` records the reference R/platform information and
points to the package inventory and lockfile. It is intentionally not
represented as a full record of all namespaces loaded by every script.
The edgeR-stage session record is available at
`03_Results/10_Pseudobulk/13_edgeR/13_sessionInfo.txt`.

## Restore

```r
install.packages("renv")
renv::restore()
```

Restoration may require platform-specific system libraries or compilers.
The lockfile's configured repositories are recorded in `renv.lock`.

## Reproducibility scope

A matching lockfile improves software-environment reproducibility but does
not by itself guarantee identical outputs across operating systems or
different source-data versions. Use the source-data accessions, input
descriptions, script order, archived outputs, and checksums together.
