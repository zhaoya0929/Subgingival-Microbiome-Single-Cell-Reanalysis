# Portable paths -------------------------------------------------
repo_dir <- Sys.getenv("SUBGINGIVAL_REPO_DIR", unset = getwd())
source(file.path(repo_dir, "02_Scripts", "config.R"))
# ----------------------------------------------------------------

library(Seurat)

archive_dir <- file.path(metadata_dir, "matrix_inspection")
samples <- c("HC1", "HC4", "Pd4")

# Read the single-species object and extract barcodes only
nelongata <- readRDS(file.path(data_dir, "N.elongata.rds"))
rds_bc <- colnames(nelongata)
rm(nelongata)
gc()

cat("=== N.elongata.rds barcode example ===\n")
print(head(rds_bc, 3))
cat("total cells:", length(rds_bc), "\n\n")

for (s in samples) {
  bc_path <- file.path(archive_dir, "COG", s, "barcodes.tsv.gz")
  mat_bc <- readLines(gzfile(bc_path))

  # Barcodes for this sample in the RDS (remove the "HC1_" prefix and keep the part after the underscore)
  rds_s <- rds_bc[startsWith(rds_bc, paste0(s, "_"))]
  rds_s_stripped <- sub("^[^_]*_", "", rds_s)

  overlap <- intersect(mat_bc, rds_s_stripped)

  cat("==========", s, "==========\n")
  cat("matrix barcode count:", length(mat_bc), "\n")
  cat("RDS cell count for this sample:", length(rds_s), "\n")
  cat("barcodes matched after prefix removal:", length(overlap), "\n")
  cat("fraction of RDS cells matched for this sample:",
      ifelse(length(rds_s) > 0,
             round(length(overlap) / length(rds_s) * 100, 2),
             0), "%\n")
  cat("\n")
}
cat("Cross-check complete (expression matrices were not extracted).\n")
