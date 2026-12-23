# Portable paths -------------------------------------------------
repo_dir <- Sys.getenv("SUBGINGIVAL_REPO_DIR", unset = getwd())
source(file.path(repo_dir, "02_Scripts", "config.R"))
# ----------------------------------------------------------------

# =====================================
# Extract features and barcodes for three samples only
# Do not extract expression matrices or load large files
# =====================================
archive <- file.path(matrix_dir, "matrices.tar.gz")
outdir <- file.path(metadata_dir, "matrix_inspection")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
samples <- c("HC1", "HC4", "Pd4")

# Extract only six small files (fixed: an extra space in the original path)
files_to_extract <- unlist(lapply(samples, function(s) {
  c(
    paste0("COG/", s, "/features.tsv.gz"),
    paste0("COG/", s, "/barcodes.tsv.gz")
  )
}))

# Check whether the file exists
archive_files <- untar(archive, list = TRUE)
missing_files <- setdiff(files_to_extract, archive_files)
if (length(missing_files) > 0) {
  stop("The archive is missing the requested files; check the path.")
}

# Extract the requested files
untar(
  archive,
  files = files_to_extract,
  exdir = outdir
)

# Read annotations sample by sample
for (s in samples) {
  cat("\n==========", s, "==========\n")
  feature_path <- file.path(
    outdir, "COG", s, "features.tsv.gz"
  )
  barcode_path <- file.path(
    outdir, "COG", s, "barcodes.tsv.gz"
  )
  features <- read.delim(
    gzfile(feature_path),
    header = FALSE,
    sep = "\t"
  )
  barcodes <- readLines(gzfile(barcode_path))
  cat("number of features:", nrow(features), "\n")
  cat("number of barcodes:", length(barcodes), "\n")
  cat("\nfirst 10 feature rows:\n")
  print(head(features, 10))
  cat("\nfirst 10 barcodes:\n")
  print(head(barcodes, 10))
  cat("\nbarcodes unique:",
      !anyDuplicated(barcodes), "\n")
}
cat("\nCheck complete; expression matrices were not extracted.\n")
