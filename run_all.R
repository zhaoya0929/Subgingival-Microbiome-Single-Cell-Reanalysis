# ============================================================
# SUBGINGIVAL: run the full analysis in the correct order
# ------------------------------------------------------------
# Usage (from the repository root):
#   Rscript run_all.R
#
# Required environment variables (see .Renviron.example):
#   SUBGINGIVAL_PROJECT_DIR
# Optional:
#   SUBGINGIVAL_DATA_DIR, SUBGINGIVAL_MATRIX_DIR, SUBGINGIVAL_METADATA_DIR, SUBGINGIVAL_RESULT_DIR
# ============================================================

repo_dir <- normalizePath(".", winslash = "/")
Sys.setenv(SUBGINGIVAL_REPO_DIR = repo_dir)

if (!nzchar(Sys.getenv("SUBGINGIVAL_PROJECT_DIR"))) {
  stop(
    "SUBGINGIVAL_PROJECT_DIR is not set. Copy .Renviron.example to .Renviron, ",
    "or export the variable before running run_all.R.",
    call. = FALSE
  )
}

scripts <- c(
  "00_check_rds.R",
  "01_verify_rds_content.R",
  "02_sample_structure_analysis.R",
  "03_check_matrix_archive.R",
  "04_inspect_matrix_metadata.R",
  "04b_barcode_crosscheck.R",
  "05_species_metadata_extract.R",
  "06_barcode_crosscheck_all_species.R",
  "07_species_subcluster_analysis.R",
  "08_subcluster_statistical_test.R",
  "09_Nelongata_Barcode_Matching.R",
  "10_Nelongata_COG_Pseudobulk.R",
  "11_cog_annotation_check.R",
  "12_Nelongata_Pseudobulk_QC.R",
  "13_Nelongata_edgeR_DE.R",
  "14_Nelongata_Sensitivity_Analysis.R"
)

rscript <- file.path(R.home("bin"), "Rscript")

for (s in scripts) {
  cat("\n============================================================\n")
  cat("Running:", s, "\n")
  cat("============================================================\n")
  status <- system2(
    rscript,
    file.path("02_Scripts", s),
    stdout = TRUE,
    stderr = TRUE
  )
  cat(status, sep = "\n")
  if (!is.null(attr(status, "status")) && attr(status, "status") != 0) {
    stop("Script failed: ", s, call. = FALSE)
  }
}

cat("\nAll scripts completed.\n")
