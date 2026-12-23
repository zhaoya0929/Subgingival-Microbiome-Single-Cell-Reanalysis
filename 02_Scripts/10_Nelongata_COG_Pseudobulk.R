# ============================================================
# SUBGINGIVAL stage 3
# N. elongata COG matrix extraction and pseudobulk
#
# Input: 
# 1. matrices.tar.gz
# 2. 09_Nelongata_Cell_Annotation.csv
#
# Output: 
# 1. COG expression matrix (COG x Sample_Subcluster)
# 2. sample-subcluster information
# 3. COG functional annotation
#
# Process sample by sample; do not load the all-species RDS.
# Each 10x matrix is COG x Barcode (e.g., HC1: 10652 x 9151).
# ============================================================

library(Matrix)

rm(list = ls())
gc()

# Portable paths -------------------------------------------------
repo_dir <- Sys.getenv("SUBGINGIVAL_REPO_DIR", unset = getwd())
source(file.path(repo_dir, "02_Scripts", "config.R"))
# ----------------------------------------------------------------


# 1. path settings ---------------------------------

# project_dir is defined by config.R

tar_file <- file.path(matrix_dir, "matrices.tar.gz")

annotation_file <- file.path(
  result_dir,
  "09_Barcode_Matching",
  "09_Nelongata_Cell_Annotation.csv"
)

output_dir <- pb_dir

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

stopifnot(file.exists(tar_file))
stopifnot(file.exists(annotation_file))

# 2. read cell annotations -------------------------------

anno <- read.csv(
  annotation_file,
  stringsAsFactors = FALSE
)

stopifnot(!anyDuplicated(
  paste(anno$sample, anno$cell_barcode)
))

samples <- unique(anno$sample)

# save results
pb_list <- list()
feature_list <- list()
metadata_list <- list()

# 3. read sample by sample --------------------------------

for (s in samples) {

  cat("\n================================\n")
  cat("Processing sample:", s, "\n")

  d <- anno[anno$sample == s, ]

  # internal archive file paths
  members <- c(
    paste0("COG/", s, "/barcodes.tsv.gz"),
    paste0("COG/", s, "/features.tsv.gz"),
    paste0("COG/", s, "/matrix.mtx.gz")
  )

  temp_dir <- tempfile()
  dir.create(temp_dir)

  # extract only three files for the current sample
  untar(
    tar_file,
    files = members,
    exdir = temp_dir
  )

  bc_file <- file.path(temp_dir, members[1])
  ft_file <- file.path(temp_dir, members[2])
  mx_file <- file.path(temp_dir, members[3])

  stopifnot(
    file.exists(bc_file),
    file.exists(ft_file),
    file.exists(mx_file)
  )

  # read barcodes
  bc <- readLines(
    gzfile(bc_file),
    warn = FALSE
  )

  # read COG annotation
  ft <- read.delim(
    gzfile(ft_file),
    header = FALSE,
    stringsAsFactors = FALSE
  )

  colnames(ft) <- c(
    "COG_ID", "Gene", "Feature_type"
  )

  # read sparse expression matrix (10x standard: features x barcodes)
  con <- gzfile(mx_file, open = "rt")
  mat <- Matrix::readMM(con)
  close(con)

  mat <- as(mat, "CsparseMatrix")

  # check matrix dimensions (observed orientation: rows = COG, columns = barcodes)
  stopifnot(
    nrow(mat) == nrow(ft),
    ncol(mat) == length(bc)
  )

  # matrix is already COG x barcodes; no transpose needed

  # unify barcode order
  idx <- match(d$cell_barcode, bc)

  if (anyNA(idx)) {
    stop("unmatched barcodes present: ", s)
  }

  mat <- mat[, idx, drop = FALSE]

  stopifnot(
    ncol(mat) == nrow(d)
  )

  # check COG IDs
  if (anyDuplicated(ft$COG_ID)) {
    stop("duplicate COG IDs found; check before continuing: ", s)
  }

  rownames(mat) <- ft$COG_ID

  # aggregate by subcluster
  subtypes <- unique(d$celltype_sub)

  group_factor <- factor(
    d$celltype_sub,
    levels = subtypes
  )

  grouping <- Matrix::sparseMatrix(
    i = seq_along(group_factor),
    j = as.integer(group_factor),
    x = 1,
    dims = c(length(group_factor), length(subtypes))
  )

  pb <- mat %*% grouping

  colnames(pb) <- paste(
    s, subtypes, sep = "__"
  )

  pb_list[[s]] <- pb
  feature_list[[s]] <- ft

  metadata_list[[s]] <- data.frame(
    sample = s,
    group = unique(d$group),
    subcluster = subtypes,
    cell_number = as.integer(
      table(factor(
        d$celltype_sub,
        levels = subtypes
      ))
    )
  )

  cat("Barcode:", ncol(mat),
      "| COG:", nrow(mat),
      "| subclusters:", length(subtypes), "\n")

  # free memory for the current sample
  rm(mat, pb, con)
  gc()

  unlink(temp_dir, recursive = TRUE)
}

# 4. merge COG features across samples ----------------------

all_cogs <- unique(
  unlist(lapply(pb_list, rownames))
)

cat("\ntotal unified COGs:", length(all_cogs), "\n")

# Align to the unified COG set with a sparse mapping matrix; missing COGs are filled with zeros.
aligned_list <- lapply(pb_list, function(x) {
  idx <- match(rownames(x), all_cogs)
  map <- Matrix::sparseMatrix(
    i = idx,
    j = seq_len(nrow(x)),
    x = 1,
    dims = c(length(all_cogs), nrow(x))
  )
  map %*% x
})
names(aligned_list) <- names(pb_list)

# merge samples
pb_final <- do.call(
  cbind,
  aligned_list
)

# 5. merge functional annotations -------------------------------

features_all <- do.call(
  rbind,
  feature_list
)

features_all <- features_all[
  !duplicated(features_all$COG_ID),
]

features_all <- features_all[
  match(all_cogs, features_all$COG_ID),
]

# 6. merge sample information -------------------------------

metadata_final <- do.call(
  rbind,
  metadata_list
)

rownames(metadata_final) <- NULL

# 7. export --------------------------------------

Matrix::writeMM(
  pb_final,
  file.path(output_dir, "10_Nelongata_COG_Pseudobulk.mtx")
)

write.table(
  all_cogs,
  file.path(output_dir, "10_COG_ID.txt"),
  quote = FALSE,
  row.names = FALSE,
  col.names = FALSE
)

write.csv(
  metadata_final,
  file.path(output_dir, "10_Pseudobulk_Metadata.csv"),
  row.names = FALSE
)

write.csv(
  features_all,
  file.path(output_dir, "10_COG_Annotation.csv"),
  row.names = FALSE
)

cat("\n================================\n")
cat("Pseudobulk aggregation complete!\n")
cat("COGs:", nrow(pb_final), "\n")
cat("sample-subcluster combinations:", ncol(pb_final), "\n")
cat("total cells:", sum(metadata_final$cell_number), "\n")
cat("output directory:", output_dir, "\n")
