# Portable paths -------------------------------------------------
repo_dir <- Sys.getenv("SUBGINGIVAL_REPO_DIR", unset = getwd())
source(file.path(repo_dir, "02_Scripts", "config.R"))
# ----------------------------------------------------------------

# ============================================================
# SUBGINGIVAL stage 3, step 1
# complete barcode matching check for N. elongata
# read barcodes and Seurat metadata only
# do not read COG expression matrices
# do not modify original RDS
# ============================================================
library(Seurat)
# project_dir is defined by config.R
rds_file <- file.path(data_dir, "N.elongata.rds")
tar_file <- file.path(matrix_dir, "matrices.tar.gz")
output_dir <- file.path(result_dir, "09_Barcode_Matching")
dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)
# 1. check files
stopifnot(file.exists(rds_file))
stopifnot(file.exists(tar_file))
# 2. read the single-species Seurat object
obj <- readRDS(rds_file)
stopifnot("Seurat" %in% class(obj))
# 3. extract cell metadata
meta <- obj@meta.data
meta$cell_barcode <- sub(
  "^[^_]+_", "",
  rownames(meta)
)
meta$sample <- as.character(meta$orig.ident)
meta$species <- "N. elongata"
# check barcode uniqueness
# Note: full barcodes (with sample prefix) must be unique; stripped barcodes may repeat across samples
stopifnot(!anyDuplicated(rownames(meta)))
dup_stripped <- sum(duplicated(meta$cell_barcode))
cat("stripped barcodes shared across samples:", dup_stripped,
    "(same sequence shared by different samples; does not affect per-sample matching)\n")
# 4. sample list
samples <- unique(meta$sample)
# 5. create temporary directory
temp_dir <- tempfile("barcode_check_")
dir.create(temp_dir)
results <- list()
for (s in samples) {
  cat("\nChecking sample:", s, "\n")
  member <- paste0(
    "COG/", s, "/barcodes.tsv.gz"
  )
  # extract barcode file for the current sample only
  untar(
    tar_file,
    files = member,
    exdir = temp_dir
  )
  barcode_file <- file.path(
    temp_dir, member
  )
  if (!file.exists(barcode_file)) {
    warning("File not found: ", member)
    next
  }
  matrix_bc <- readLines(
    gzfile(barcode_file),
    warn = FALSE
  )
  # N. elongata cells for the current sample
  rds_bc <- meta$cell_barcode[
    meta$sample == s
  ]
  # intersection
  matched <- intersect(
    matrix_bc,
    rds_bc
  )
  results[[s]] <- data.frame(
    sample = s,
    matrix_barcode_n = length(matrix_bc),
    rds_cell_n = length(rds_bc),
    matched_n = length(matched),
    rds_match_rate = ifelse(
      length(rds_bc) > 0,
      length(matched) / length(rds_bc),
      NA
    ),
    matrix_match_rate = ifelse(
      length(matrix_bc) > 0,
      length(matched) / length(matrix_bc),
      NA
    )
  )
  unlink(barcode_file)
  cat(
    "matrix barcodes:", length(matrix_bc),
    "| RDS cells:", length(rds_bc),
    "| matched:", length(matched), "\n"
  )
}
# 6. summarise results
summary_result <- do.call(
  rbind, results
)
write.csv(
  summary_result,
  file.path(
    output_dir,
    "09_Nelongata_Barcode_Summary.csv"
  ),
  row.names = FALSE
)
# 7. export cell annotations
write.csv(
  meta[, c(
    "sample",
    "species",
    "cell_barcode",
    "group",
    "celltype_sub"
  )],
  file.path(
    output_dir,
    "09_Nelongata_Cell_Annotation.csv"
  ),
  row.names = FALSE
)
# 8. print results
print(summary_result)
cat("\ntotal matched cells:",
    sum(summary_result$matched_n), "\n")
cat("\nCheck complete; original files were not modified.\n")
unlink(temp_dir, recursive = TRUE)
