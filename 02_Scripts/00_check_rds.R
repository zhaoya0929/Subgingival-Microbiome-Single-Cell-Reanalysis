# Portable paths -------------------------------------------------
repo_dir <- Sys.getenv("SUBGINGIVAL_REPO_DIR", unset = getwd())
source(file.path(repo_dir, "02_Scripts", "config.R"))
# ----------------------------------------------------------------

# SUBGINGIVAL: Inspect the Seurat object structure and key metadata of N.elongata.rds
# Read-only check; the original object is not modified

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})

file_path <- file.path(data_dir, "N.elongata.rds")
out_file <- file.path(result_dir, "rds_check_report.txt")

sink(out_file, split = TRUE)

cat("========== SUBGINGIVAL N.elongata.rds check report ==========\n")
cat("Check time:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("File path:", file_path, "\n")
cat("File size (GB):", round(file.info(file_path)$size / 1024^3, 3), "\n\n")

cat("--- 1. read object ---\n")
nelongata <- readRDS(file_path)
cat("Object class:", paste(class(nelongata), collapse = ", "), "\n")
cat("Object dimensions (genes x cells):", paste(dim(nelongata), collapse = " x "), "\n\n")

cat("--- 2. meta.data column names ---\n")
cat(paste(colnames(nelongata@meta.data), collapse = "\n"), "\n\n")

cat("--- 3. first 6 rows of meta.data ---\n")
print(utils::head(nelongata@meta.data))
cat("\n")

cat("--- 4. key group summary ---\n")
for (col in c("orig.ident", "group", "celltype_sub")) {
  if (col %in% colnames(nelongata@meta.data)) {
    cat("\n[", col, "] levels:", length(unique(nelongata@meta.data[[col]])), "\n", sep = "")
    print(table(nelongata@meta.data[[col]]))
  } else {
    cat("\n[", col, "] not present\n", sep = "")
  }
}

cat("\n--- 5. assays and dimensionality reductions ---\n")
cat("Assays:", paste(names(nelongata@assays), collapse = ", "), "\n")
cat("Reductions:", paste(names(nelongata@reductions), collapse = ", "), "\n")
cat("Default assay:", DefaultAssay(nelongata), "\n")
cat("Active identities:", paste(unique(Idents(nelongata)), collapse = ", "), "\n")

sink()

cat("\nReport saved to:", out_file, "\n")
