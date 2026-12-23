# ============================================================
# Shared path configuration for the subgingival microbiome reanalysis
# ------------------------------------------------------------
# Source this file at the top of every analysis script:
#
#   repo_dir <- Sys.getenv("SUBGINGIVAL_REPO_DIR", unset = getwd())
#   source(file.path(repo_dir, "02_Scripts", "config.R"))
#
# Required environment variable:
#   SUBGINGIVAL_PROJECT_DIR   root of the data workspace, containing
#                       01_RDS/, 03_Expression_Matrix/,
#                       05_Metadata/ and 07_Results/
#
# Optional environment variables (defaults shown):
#   SUBGINGIVAL_REPO_DIR      this repository root (default: getwd())
#   SUBGINGIVAL_DATA_DIR      <PROJECT_DIR>/01_RDS
#   SUBGINGIVAL_MATRIX_DIR    <PROJECT_DIR>/03_Expression_Matrix
#   SUBGINGIVAL_METADATA_DIR  <PROJECT_DIR>/05_Metadata
#   SUBGINGIVAL_RESULT_DIR    <PROJECT_DIR>/07_Results
# ============================================================

project_dir <- Sys.getenv("SUBGINGIVAL_PROJECT_DIR")

if (!nzchar(project_dir)) {
  stop(
    "SUBGINGIVAL_PROJECT_DIR is not set. See .Renviron.example or run run_all.R.",
    call. = FALSE
  )
}

project_dir <- normalizePath(project_dir, winslash = "/", mustWork = TRUE)

data_dir <- Sys.getenv(
  "SUBGINGIVAL_DATA_DIR",
  unset = file.path(project_dir, "01_RDS")
)
matrix_dir <- Sys.getenv(
  "SUBGINGIVAL_MATRIX_DIR",
  unset = file.path(project_dir, "03_Expression_Matrix")
)
metadata_dir <- Sys.getenv(
  "SUBGINGIVAL_METADATA_DIR",
  unset = file.path(project_dir, "05_Metadata")
)
result_dir <- Sys.getenv(
  "SUBGINGIVAL_RESULT_DIR",
  unset = file.path(project_dir, "07_Results")
)

pb_dir <- file.path(result_dir, "10_Nelongata_COG_Pseudobulk")

dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(pb_dir, recursive = TRUE, showWarnings = FALSE)
