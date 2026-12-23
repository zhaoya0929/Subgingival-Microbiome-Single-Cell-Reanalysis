# ============================================================
# SUBGINGIVAL - Sensitivity analysis
# 1. Nicotinamide: leave-one-sample-out
# 2. Translation: exclude low-cell Pd2
# ============================================================

rm(list = ls())
gc()

# Portable paths -------------------------------------------------
repo_dir <- Sys.getenv("SUBGINGIVAL_REPO_DIR", unset = getwd())
source(file.path(repo_dir, "02_Scripts", "config.R"))
# ----------------------------------------------------------------


library(Matrix)
library(edgeR)

project_dir <- pb_dir

result_dir <- file.path(project_dir, "14_Sensitivity")

dir.create(result_dir, showWarnings = FALSE, recursive = TRUE)

# ---------------------------
# 1. Read original data
# ---------------------------

counts <- readMM(
  file.path(project_dir, "10_Nelongata_COG_Pseudobulk.mtx")
)

meta <- read.csv(
  file.path(project_dir, "10_Pseudobulk_Metadata.csv"),
  stringsAsFactors = FALSE
)

cog_ids <- readLines(
  file.path(project_dir, "10_COG_ID.txt")
)

rownames(counts) <- cog_ids

stopifnot(
  nrow(counts) == length(cog_ids),
  ncol(counts) == nrow(meta)
)

# ---------------------------
# 2. Nicotinamide leave-one-out
# ---------------------------

cluster_name <- "Nicotinamide metabolism"

idx <- which(meta$subcluster == cluster_name)

sub_meta <- meta[idx, , drop = FALSE]
sub_counts <- counts[, idx, drop = FALSE]

# original full model
original_group <- factor(
  sub_meta$group,
  levels = c("HC", "Pd")
)

original_y <- DGEList(
  counts = as.matrix(sub_counts),
  group = original_group
)

original_design <- model.matrix(~original_group)

original_keep <- filterByExpr(
  original_y,
  design = original_design
)

original_y <- original_y[
  original_keep,
  ,
  keep.lib.sizes = FALSE
]

original_y <- calcNormFactors(original_y)

original_y <- estimateDisp(
  original_y,
  original_design,
  robust = TRUE
)

original_fit <- glmQLFit(
  original_y,
  original_design,
  robust = TRUE
)

original_test <- glmQLFTest(
  original_fit,
  coef = 2
)

original_res <- topTags(
  original_test,
  n = Inf
)$table

original_res$COG_ID <- rownames(original_res)

# select the top 20 COGs with the smallest P values in the original results
candidate_cogs <- head(
  original_res$COG_ID[
    order(original_res$PValue)
  ],
  20
)

# leave one sample out at a time
all_samples <- sub_meta$sample

loo_results <- list()

for (s in all_samples) {

  cat("Removing sample:", s, "\n")

  keep_sample <- sub_meta$sample != s

  m <- sub_meta[keep_sample, , drop = FALSE]
  x <- as.matrix(
    sub_counts[, keep_sample, drop = FALSE]
  )

  g <- factor(
    m$group,
    levels = c("HC", "Pd")
  )

  if (min(table(g)) < 2) next

  y <- DGEList(
    counts = x,
    group = g
  )

  design <- model.matrix(~g)

  keep_gene <- filterByExpr(y, design)

  y <- y[
    keep_gene,
    ,
    keep.lib.sizes = FALSE
  ]

  if (nrow(y) < 2) next

  y <- calcNormFactors(y)

  y <- estimateDisp(
    y,
    design,
    robust = TRUE
  )

  fit <- glmQLFit(
    y,
    design,
    robust = TRUE
  )

  test <- glmQLFTest(
    fit,
    coef = 2
  )

  res <- topTags(
    test,
    n = Inf
  )$table

  res$COG_ID <- rownames(res)
  res$removed_sample <- s

  loo_results[[s]] <- res[
    res$COG_ID %in% candidate_cogs,
  ]
}

loo_df <- do.call(rbind, loo_results)

write.csv(
  loo_df,
  file.path(result_dir, "14_Nicotinamide_LOSO.csv"),
  row.names = FALSE
)

# stability summary
stability <- do.call(
  rbind,
  lapply(candidate_cogs, function(id) {

    d <- loo_df[loo_df$COG_ID == id, ]

    original_fc <- original_res$logFC[
      match(id, original_res$COG_ID)
    ]

    data.frame(
      COG_ID = id,
      original_logFC = original_fc,
      number_of_models = nrow(d),
      same_direction = sum(
        sign(d$logFC) == sign(original_fc),
        na.rm = TRUE
      ),
      direction_consistency = mean(
        sign(d$logFC) == sign(original_fc),
        na.rm = TRUE
      ),
      min_logFC = min(d$logFC, na.rm = TRUE),
      max_logFC = max(d$logFC, na.rm = TRUE)
    )
  })
)

write.csv(
  stability,
  file.path(result_dir, "14_Nicotinamide_Stability.csv"),
  row.names = FALSE
)

# ---------------------------
# 3. Translation sensitivity
# ---------------------------

cluster_name <- "Translation regulation"

idx <- which(meta$subcluster == cluster_name)

m <- meta[idx, , drop = FALSE]
x <- as.matrix(counts[, idx, drop = FALSE])

# compute logCPM after TMM normalisation
get_logCPM <- function(x, m) {

  g <- factor(
    m$group,
    levels = c("HC", "Pd")
  )

  y <- DGEList(
    counts = x,
    group = g
  )

  y <- calcNormFactors(y)

  cpm(y, log = TRUE, prior.count = 2)
}

# full data
logcpm_full <- get_logCPM(x, m)

# exclude Pd2
keep <- m$sample != "Pd2"

m2 <- m[keep, , drop = FALSE]
x2 <- x[, keep, drop = FALSE]

logcpm_excluded <- get_logCPM(x2, m2)

# compute mean logCPM difference between groups
calc_difference <- function(expr, m) {

  hc <- which(m$group == "HC")
  pd <- which(m$group == "Pd")

  rowMeans(expr[, pd, drop = FALSE]) -
    rowMeans(expr[, hc, drop = FALSE])
}

fc_full <- calc_difference(logcpm_full, m)

fc_excluded <- calc_difference(
  logcpm_excluded,
  m2
)

translation_result <- data.frame(
  COG_ID = rownames(x),
  logCPM_difference_full = fc_full,
  logCPM_difference_without_Pd2 = fc_excluded,
  change_in_difference = fc_excluded - fc_full,
  direction_consistent =
    sign(fc_full) == sign(fc_excluded)
)

write.csv(
  translation_result,
  file.path(
    result_dir,
    "14_Translation_Sensitivity.csv"
  ),
  row.names = FALSE
)

# ---------------------------
# 4. Summary
# ---------------------------

sink(
  file.path(result_dir, "14_Sensitivity_Summary.txt")
)

cat("SUBGINGIVAL Sensitivity Analysis\n\n")

cat("Nicotinamide leave-one-out models:",
    length(loo_results), "\n")

cat("Candidate COGs:",
    length(candidate_cogs), "\n")

cat("Translation samples before exclusion:\n")
print(table(m$group))

cat("\nTranslation samples after Pd2 exclusion:\n")
print(table(m2$group))

cat("\nTranslation direction consistency:\n")
print(table(translation_result$direction_consistent))

cat("\nSession information:\n")
print(sessionInfo())

sink()

cat("\nSensitivity analysis completed.\n")
cat("Results:", result_dir, "\n")
