# ============================================================
# SUBGINGIVAL stage 2: within-species subcluster proportion tests
# unit of analysis: independent biological samples
# method: Wilcoxon rank-sum + BH correction
# ============================================================

rm(list = ls())
gc()

# Portable paths -------------------------------------------------
repo_dir <- Sys.getenv("SUBGINGIVAL_REPO_DIR", unset = getwd())
source(file.path(repo_dir, "02_Scripts", "config.R"))
# ----------------------------------------------------------------


# project_dir is defined by config.R

input_file <- file.path(
  result_dir,
  "07_Subcluster_Analysis",
  "07_subcluster_counts_proportions.csv"
)

output_dir <- file.path(
  result_dir,
  "08_Statistical_Test"
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dat <- read.csv(input_file, stringsAsFactors = FALSE)

# analyse only the three species with samples in both groups
target_species <- c(
  "Lautropia mirabilis",
  "Prevotella intermedia",
  "Neisseria elongata"
)

dat <- dat[
  dat$species_info %in% target_species,
]

# check that each sample is unique
sample_info <- unique(
  dat[, c("species_info", "orig.ident", "group")]
)

stopifnot(
  !anyDuplicated(sample_info)
)

# test species by species and subcluster by subcluster
results <- list()

for (sp in target_species) {

  d <- dat[dat$species_info == sp, ]

  subtypes <- unique(d$celltype_sub)

  for (ct in subtypes) {

    x <- d[
      d$celltype_sub == ct &
      d$group == "HC",
      "within_species_proportion"
    ]

    y <- d[
      d$celltype_sub == ct &
      d$group == "Pd",
      "within_species_proportion"
    ]

    if (length(x) < 2 || length(y) < 2) {
      next
    }

    test <- wilcox.test(
      x, y,
      alternative = "two.sided",
      exact = FALSE
    )

    results[[length(results) + 1]] <- data.frame(

      species = sp,
      subcluster = ct,

      n_HC = length(x),
      n_Pd = length(y),

      mean_HC = mean(x),
      mean_Pd = mean(y),

      median_HC = median(x),
      median_Pd = median(y),

      mean_difference = mean(y) - mean(x),

      median_difference = median(y) - median(x),

      p_value = test$p.value
    )
  }
}

result <- do.call(rbind, results)

# apply BH correction within each species
result$FDR <- NA_real_

for (sp in target_species) {

  idx <- which(result$species == sp)

  result$FDR[idx] <- p.adjust(
    result$p_value[idx],
    method = "BH"
  )
}

result$significant_FDR_0.05 <- result$FDR < 0.05

# sort by species and FDR
result <- result[
  order(result$species, result$FDR),
]

write.csv(
  result,
  file.path(output_dir, "08_subcluster_test_results.csv"),
  row.names = FALSE
)

# export sample-level raw proportions for verification
write.csv(
  dat,
  file.path(output_dir, "08_sample_level_proportions.csv"),
  row.names = FALSE
)

cat("Statistical tests complete!\n")
cat("subclusters tested: ", nrow(result), "\n")
cat("number with FDR < 0.05: ",
    sum(result$significant_FDR_0.05), "\n")

print(result)
