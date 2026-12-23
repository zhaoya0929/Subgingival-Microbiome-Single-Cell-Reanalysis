# Portable paths -------------------------------------------------
repo_dir <- Sys.getenv("SUBGINGIVAL_REPO_DIR", unset = getwd())
source(file.path(repo_dir, "02_Scripts", "config.R"))
# ----------------------------------------------------------------

# ==========================================================
# SUBGINGIVAL: cross-matching five species RDS objects with per-sample COG barcodes
# extract only barcodes.tsv.gz
# do not extract matrix.mtx.gz
# do not load large Seurat objects
# no original data are modified
# ==========================================================

# 1. path settings
metadata_file <- file.path(result_dir, "05_species_cell_metadata.csv")

archive_file <- file.path(matrix_dir, "matrices.tar.gz")

output_dir <- file.path(result_dir, "06_Barcode_Matching")

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# 2. read cell-level metadata
metadata <- read.csv(
  metadata_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# check required fields
required <- c("orig.ident", "BC", "species_file")

if (!all(required %in% colnames(metadata))) {
  stop("metadata is missing required fields; check CSV column names.")
}

# check samples and species
samples <- paste0(c("HC", "Pd"), rep(1:8, 2))

# fix sample order
samples <- c(paste0("HC", 1:8), paste0("Pd", 1:8))

species <- unique(metadata$species_file)

cat("total cells: ", nrow(metadata), "\n")
cat("number of species: ", length(species), "\n")
cat("number of samples: ", length(samples), "\n")

# 3. check archive files
archive_list <- untar(
  archive_file,
  list = TRUE
)

barcode_paths <- paste0(
  "COG/",
  samples,
  "/barcodes.tsv.gz"
)

missing <- setdiff(barcode_paths, archive_list)

if (length(missing) > 0) {
  stop(
    paste(
      "the following barcode files are missing: ",
      paste(missing, collapse = "\n")
    )
  )
}

# 4. extract only 16 barcode files
temp_dir <- file.path(output_dir, "temporary_barcodes")

dir.create(
  temp_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

untar(
  archive_file,
  files = barcode_paths,
  exdir = temp_dir
)

cat("\n16 barcode files extracted.\n")

# 5. match sample by sample
summary_list <- list()
unmatched_list <- list()

for (s in samples) {

  cat("\nMatching sample:", s, "\n")

  barcode_file <- file.path(
    temp_dir,
    "COG",
    s,
    "barcodes.tsv.gz"
  )

  if (!file.exists(barcode_file)) {
    warning("File not found:", s)
    next
  }

  matrix_bc <- readLines(
    gzfile(barcode_file),
    warn = FALSE
  )

  matrix_bc <- trimws(matrix_bc)
  matrix_bc <- matrix_bc[nzchar(matrix_bc)]

  # Seurat cells for the current sample
  sample_md <- metadata[
    metadata$orig.ident == s,
    ,
    drop = FALSE
  ]

  # remove the sample prefix from barcodes
  normalized_bc <- sub(
    paste0("^", s, "_"),
    "",
    sample_md$BC
  )

  # check whether prefixes are correct
  prefix_ok <- startsWith(
    sample_md$BC,
    paste0(s, "_")
  )

  if (any(!prefix_ok)) {
    warning(
      s,
      " there are ",
      sum(!prefix_ok),
      " barcodes without the expected sample prefix."
    )
  }

  # determine matches
  matched <- normalized_bc %in% matrix_bc

  total_cells <- nrow(sample_md)
  matched_cells <- sum(matched)

  match_rate <- if (total_cells > 0) {
    matched_cells / total_cells * 100
  } else {
    NA_real_
  }

  # save matching status per species
  for (sp in species) {

    idx <- sample_md$species_file == sp

    n_total <- sum(idx)
    n_matched <- sum(matched[idx])

    summary_list[[length(summary_list) + 1]] <-
      data.frame(
        sample = s,
        species = sp,
        Seurat_cells = n_total,
        COG_barcodes = length(matrix_bc),
        matched_cells = n_matched,
        unmatched_cells = n_total - n_matched,
        match_rate_percent = if (n_total > 0) {
          round(n_matched / n_total * 100, 2)
        } else {
          NA_real_
        }
      )

    # save unmatched cells
    if (n_total > 0 && any(!matched[idx])) {

      temp <- sample_md[idx & !matched, , drop = FALSE]

      unmatched_list[[length(unmatched_list) + 1]] <- data.frame(
        sample = s,
        species = sp,
        BC = temp$BC,
        normalized_Barcode = normalized_bc[idx][!matched[idx]]
      )
    }
  }

  cat(
    "Seurat cells:", total_cells,
    "; matched:", matched_cells,
    "; match rate:", round(match_rate, 2), "%\n"
  )

  rm(matrix_bc, sample_md, normalized_bc, matched)
  gc(verbose = FALSE)
}

# 6. summarise results
summary_df <- do.call(rbind, summary_list)

write.csv(
  summary_df,
  file.path(output_dir, "06_barcode_match_summary.csv"),
  row.names = FALSE
)

# 7. export unmatched cells
if (length(unmatched_list) > 0) {

  unmatched_df <- do.call(rbind, unmatched_list)

} else {

  unmatched_df <- data.frame(
    sample = character(),
    species = character(),
    BC = character(),
    normalized_Barcode = character()
  )
}

write.csv(
  unmatched_df,
  file.path(output_dir, "06_unmatched_barcodes.csv"),
  row.names = FALSE
)

# 8. summarise by species
species_summary <- aggregate(
  cbind(Seurat_cells, matched_cells, unmatched_cells) ~ species,
  data = summary_df,
  FUN = sum
)

species_summary$match_rate_percent <- round(
  species_summary$matched_cells /
    species_summary$Seurat_cells * 100,
  2
)

write.csv(
  species_summary,
  file.path(output_dir, "06_species_match_summary.csv"),
  row.names = FALSE
)

# 9. print console report
cat("\n========================================\n")
cat("Barcode cross-matching complete\n")
cat("========================================\n")

print(species_summary)

cat("\nmatching results saved to: \n", output_dir, "\n")
cat("\nNo matrix.mtx.gz files were read in this run.\n")
cat("Original RDS and archive were not modified.\n")
