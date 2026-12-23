# Portable paths -------------------------------------------------
repo_dir <- Sys.getenv("SUBGINGIVAL_REPO_DIR", unset = getwd())
source(file.path(repo_dir, "02_Scripts", "config.R"))
# ----------------------------------------------------------------

library(dplyr)
file <- file.path(pb_dir, "10_COG_Annotation.csv")
anno <- read.csv(file, stringsAsFactors = FALSE)
# check duplicated COG IDs
cat("total COG rows: ", nrow(anno), "\n")
cat("unique COG IDs: ", n_distinct(anno$COG_ID), "\n")
# check whether one COG maps to multiple gene names
conflict <- anno %>%
  group_by(COG_ID) %>%
  summarise(
    gene_number = n_distinct(Gene),
    genes = paste(unique(Gene), collapse = ";"),
    .groups = "drop"
  ) %>%
  filter(gene_number > 1)
cat("gene-name conflicts: ", nrow(conflict), "\n")
write.csv(
  conflict,
  file.path(pb_dir, "10_COG_Annotation_Conflicts.csv"),
  row.names = FALSE
)
print(head(conflict, 20))
