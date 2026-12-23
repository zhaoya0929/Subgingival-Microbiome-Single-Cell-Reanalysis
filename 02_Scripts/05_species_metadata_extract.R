# Portable paths -------------------------------------------------
repo_dir <- Sys.getenv("SUBGINGIVAL_REPO_DIR", unset = getwd())
source(file.path(repo_dir, "02_Scripts", "config.R"))
# ----------------------------------------------------------------

# ==========================================
# SUBGINGIVAL: metadata extraction from five single-species RDS objects
# Goal: build a sample-by-species cell distribution table
# Approach: read one object at a time; never load multiple RDS objects simultaneously
# No differential expression; original objects are not modified
# ==========================================

library(Seurat)

# 1. path settings
input_dir <- data_dir
output_dir <- result_dir

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# 2. five species and their files
species_files <- c(
  "L.mirabilis" = "L.mirabilis.rds",
  "N.elongata" = "N.elongata.rds",
  "P.gingivalis" = "P.gingivalis.rds",
  "P.intermedia" = "P.intermedia.rds",
  "T.denticola" = "T.denticola.rds"
)

# 3. expected samples
expected_samples <- c(
  paste0("HC", 1:8),
  paste0("Pd", 1:8)
)

# 4. initialise results
all_counts <- list()
all_metadata <- list()
object_info <- list()

# 5. read one by one
for (sp in names(species_files)) {

  cat("\n================================\n")
  cat("Processing:", sp, "\n")

  file_path <- file.path(
    input_dir,
    species_files[[sp]]
  )

  if (!file.exists(file_path)) {
    warning("File not found:", file_path)
    next
  }

  obj <- readRDS(file_path)

  if (!inherits(obj, "Seurat")) {
    warning(sp, "is not a Seurat object")
    rm(obj)
    gc()
    next
  }

  md <- obj@meta.data

  cat("total cells: ", nrow(md), "\n")
  cat("metadata fields: ", paste(colnames(md), collapse = ", "), "\n")

  # check required fields
  required_cols <- c("orig.ident", "group")

  if (!all(required_cols %in% colnames(md))) {
    warning(sp, "missing required fields; check the metadata")
    rm(obj, md)
    gc()
    next
  }

  # Barcode
  md$Barcode <- rownames(md)

  # sample and species information
  md$species_file <- sp

  # save cell-level metadata
  keep_cols <- intersect(
    c("orig.ident", "group", "species_info",
      "celltype", "celltype_sub", "BC", "Barcode"),
    colnames(md)
  )

  md_export <- md[, keep_cols, drop = FALSE]
  md_export$species_file <- sp

  all_metadata[[sp]] <- md_export

  # cell counts per sample
  tab <- as.data.frame(
    table(md$orig.ident),
    stringsAsFactors = FALSE
  )

  colnames(tab) <- c("sample", "cell_count")

  tab$species <- sp

  all_counts[[sp]] <- tab

  # basic object information
  object_info[[sp]] <- data.frame(
    species = sp,
    cells = nrow(md),
    genes = nrow(obj),
    metadata_columns = ncol(md),
    file_size_MB = file.info(file_path)$size / 1024^2
  )

  cat("number of samples: ", length(unique(md$orig.ident)), "\n")

  # free memory
  rm(obj, md, md_export, tab)
  gc()
}

# 6. merge results
counts_df <- do.call(rbind, all_counts)
metadata_df <- do.call(rbind, all_metadata)
object_info_df <- do.call(rbind, object_info)

# 7. generate the complete 16-sample x 5-species matrix
full_grid <- expand.grid(
  sample = expected_samples,
  species = names(species_files),
  stringsAsFactors = FALSE
)

sample_species <- merge(
  full_grid,
  counts_df,
  by = c("sample", "species"),
  all.x = TRUE
)

sample_species$cell_count[
  is.na(sample_species$cell_count)
] <- 0

# 8. convert to wide table
count_matrix <- reshape(
  sample_species[, c("sample", "species", "cell_count")],
  idvar = "sample",
  timevar = "species",
  direction = "wide"
)

# 9. export
write.csv(
  counts_df,
  file.path(output_dir, "05_species_sample_counts.csv"),
  row.names = FALSE
)

write.csv(
  sample_species,
  file.path(output_dir, "05_species_sample_counts_long.csv"),
  row.names = FALSE
)

write.csv(
  count_matrix,
  file.path(output_dir, "05_species_sample_counts_wide.csv"),
  row.names = FALSE
)

write.csv(
  metadata_df,
  file.path(output_dir, "05_species_cell_metadata.csv"),
  row.names = FALSE
)

write.csv(
  object_info_df,
  file.path(output_dir, "05_species_object_summary.csv"),
  row.names = FALSE
)

cat("\n================================\n")
cat("All done!\n")
cat("results saved to: ", output_dir, "\n")
cat("================================\n")
