# Portable paths -------------------------------------------------
repo_dir <- Sys.getenv("SUBGINGIVAL_REPO_DIR", unset = getwd())
source(file.path(repo_dir, "02_Scripts", "config.R"))
# ----------------------------------------------------------------

library(Seurat)
library(dplyr)
library(tidyr)

# 1. read the already checked object
nelongata <- readRDS(
  file.path(data_dir, "N.elongata.rds")
)

meta <- nelongata@meta.data

# 2. check sample-to-group mapping
sample_group <- meta %>%
  distinct(orig.ident, group) %>%
  arrange(group, orig.ident)

print(sample_group)

# 3. count cells per sample
sample_counts <- meta %>%
  count(orig.ident, group, name = "n_cells") %>%
  arrange(group, orig.ident)

print(sample_counts)

# 4. count cells in 8 subclusters per sample
subcluster_counts <- meta %>%
  count(orig.ident, group, celltype_sub,
        name = "n_cells")

print(subcluster_counts)

# 5. compute within-sample subcluster proportions
subcluster_proportions <- subcluster_counts %>%
  group_by(orig.ident) %>%
  mutate(
    total_cells = sum(n_cells),
    proportion = n_cells / total_cells
  ) %>%
  ungroup()

print(subcluster_proportions)

# 6. compute summary cell composition by group
group_proportions <- meta %>%
  count(group, celltype_sub, name = "n_cells") %>%
  group_by(group) %>%
  mutate(
    total_cells = sum(n_cells),
    proportion = n_cells / total_cells
  ) %>%
  ungroup()

print(group_proportions)

# 7. export results
outdir <- result_dir

write.csv(
  sample_group,
  file.path(outdir, "02_sample_group.csv"),
  row.names = FALSE
)

write.csv(
  sample_counts,
  file.path(outdir, "02_sample_counts.csv"),
  row.names = FALSE
)

write.csv(
  subcluster_counts,
  file.path(outdir, "02_subcluster_counts.csv"),
  row.names = FALSE
)

write.csv(
  subcluster_proportions,
  file.path(outdir, "02_subcluster_proportions.csv"),
  row.names = FALSE
)

write.csv(
  group_proportions,
  file.path(outdir, "02_group_proportions.csv"),
  row.names = FALSE
)

cat("Stage 2 sample-structure check complete!\n")
