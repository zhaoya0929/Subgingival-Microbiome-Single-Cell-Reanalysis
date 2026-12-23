# ============================================================
# SUBGINGIVAL: sample-level subcluster statistics for five species
# Read existing cell-annotation CSVs only; do not load large RDS objects
# No differential expression analysis
# ============================================================

rm(list = ls())
gc()

# Portable paths -------------------------------------------------
repo_dir <- Sys.getenv("SUBGINGIVAL_REPO_DIR", unset = getwd())
source(file.path(repo_dir, "02_Scripts", "config.R"))
# ----------------------------------------------------------------


# 1. set paths
# project_dir is defined by config.R

input_file <- file.path(
  result_dir,
  "05_species_cell_metadata.csv"
)

output_dir <- file.path(
  result_dir,
  "07_Subcluster_Analysis"
)

dir.create(output_dir, recursive = TRUE,
           showWarnings = FALSE)

# 2. read cell annotations
dat <- read.csv(
  input_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# 3. check required fields
required_cols <- c(
  "orig.ident",
  "group",
  "species_info",
  "celltype_sub",
  "BC"
)

stopifnot(all(required_cols %in% colnames(dat)))

# check missing values
cat("total cells: ", nrow(dat), "\n")
cat("number of species: ", length(unique(dat$species_info)), "\n")
cat("number of samples: ", length(unique(dat$orig.ident)), "\n")
cat("duplicated barcodes: ",
    sum(duplicated(dat$BC)), "\n")

stopifnot(!anyDuplicated(dat$BC))

# 4. count total cells per sample and species
sample_counts <- aggregate(
  BC ~ species_info + orig.ident + group,
  data = dat,
  FUN = length
)

colnames(sample_counts)[4] <- "total_cells"

# 5. count subcluster cells per sample and species
sub_counts <- aggregate(
  BC ~ species_info + orig.ident + group + celltype_sub,
  data = dat,
  FUN = length
)

colnames(sub_counts)[5] <- "subcluster_cells"

# 6. add zero-count combinations
species_sub <- unique(
  dat[, c("species_info", "celltype_sub")]
)

sample_info <- unique(
  dat[, c("species_info", "orig.ident", "group")]
)

grid <- merge(
  sample_info,
  species_sub,
  by = "species_info"
)

sub_counts_full <- merge(
  grid,
  sub_counts,
  by = c(
    "species_info",
    "orig.ident",
    "group",
    "celltype_sub"
  ),
  all.x = TRUE
)

sub_counts_full$subcluster_cells[
  is.na(sub_counts_full$subcluster_cells)
] <- 0

# 7. compute within-species subcluster proportions
sub_counts_full <- merge(
  sub_counts_full,
  sample_counts,
  by = c("species_info", "orig.ident", "group")
)

sub_counts_full$within_species_proportion <-
  sub_counts_full$subcluster_cells /
  sub_counts_full$total_cells

# 8. compute descriptive statistics by group
group_summary <- aggregate(
  within_species_proportion ~
    species_info + group + celltype_sub,
  data = sub_counts_full,
  FUN = function(x) {
    c(
      mean = mean(x),
      sd = sd(x),
      n = length(x)
    )
  }
)

# expand summary results (compatible with R 4.6: aggregate may return matrix or list columns)
stat_mat <- group_summary$within_species_proportion
if (is.null(dim(stat_mat))) {
  stat_mat <- do.call(rbind, stat_mat)
}
stat_df <- as.data.frame(stat_mat)
colnames(stat_df) <- c("mean", "sd", "n")
group_summary <- data.frame(
  group_summary[c(
    "species_info", "group", "celltype_sub"
  )],
  stat_df,
  check.names = FALSE
)

# 9. export results
write.csv(
  sample_counts,
  file.path(output_dir, "07_sample_cell_counts.csv"),
  row.names = FALSE
)

write.csv(
  sub_counts_full,
  file.path(output_dir, "07_subcluster_counts_proportions.csv"),
  row.names = FALSE
)

write.csv(
  group_summary,
  file.path(output_dir, "07_group_subcluster_summary.csv"),
  row.names = FALSE
)

cat("\nAnalysis complete!\n")
cat("output directory: ", output_dir, "\n")
