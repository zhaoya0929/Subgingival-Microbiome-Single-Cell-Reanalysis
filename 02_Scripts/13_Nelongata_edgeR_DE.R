# ============================================================
# SUBGINGIVAL: N. elongata pseudobulk differential expression
# Method: edgeR quasi-likelihood
# Contrast: Pd vs HC
# Unit of replication: independent biological sample
# ============================================================

rm(list = ls())
gc()

# Portable paths -------------------------------------------------
repo_dir <- Sys.getenv("SUBGINGIVAL_REPO_DIR", unset = getwd())
source(file.path(repo_dir, "02_Scripts", "config.R"))
# ----------------------------------------------------------------


library(Matrix)
library(edgeR)
library(limma)

# ---------------------------
# 1. path settings
# ---------------------------

project_dir <- pb_dir

result_dir <- file.path(project_dir, "13_edgeR_results")

dir.create(
  result_dir,
  showWarnings = FALSE,
  recursive = TRUE
)

mtx_file <- file.path(
  project_dir,
  "10_Nelongata_COG_Pseudobulk.mtx"
)

meta_file <- file.path(
  project_dir,
  "10_Pseudobulk_Metadata.csv"
)

cog_file <- file.path(
  project_dir,
  "10_COG_ID.txt"
)

# ---------------------------
# 2. read data
# ---------------------------

cat("Reading data...\n")

counts <- readMM(mtx_file)

meta <- read.csv(
  meta_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

cog_ids <- readLines(cog_file)

# basic checks
stopifnot(
  nrow(counts) == length(cog_ids),
  ncol(counts) == nrow(meta)
)

stopifnot(
  all(c("sample", "group", "subcluster",
        "cell_number") %in% colnames(meta))
)

stopifnot(
  !anyDuplicated(cog_ids),
  all(counts@x >= 0),
  all(counts@x == round(counts@x))
)

rownames(counts) <- cog_ids

# check groups
meta$group <- factor(
  meta$group,
  levels = c("HC", "Pd")
)

# ---------------------------
# 3. predefine subclusters for analysis
# ---------------------------

target_clusters <- c(
  "Nicotinamide metabolism",
  "Twitching motility",
  "Translation regulation"
)

# primary subclusters
primary_clusters <- c(
  "Nicotinamide metabolism",
  "Twitching motility"
)

# exploratory subclusters
exploratory_clusters <- c(
  "Translation regulation"
)

# minimum cell-count threshold
min_cells_primary <- 10

# ---------------------------
# 4. read COG annotation
# ---------------------------

anno_file <- file.path(
  project_dir,
  "10_COG_Annotation.csv"
)

anno <- read.csv(
  anno_file,
  stringsAsFactors = FALSE
)

stopifnot(
  all(c("COG_ID", "Gene") %in% colnames(anno))
)

# ---------------------------
# 5. differential expression function
# ---------------------------

run_edgeR <- function(cluster_name,
                      min_cells = 0,
                      analysis_type = "Primary") {

  cat("\n====================================\n")
  cat("Analyzing:", cluster_name, "\n")
  cat("Analysis type:", analysis_type, "\n")
  cat("====================================\n")

  # extract the current subcluster
  idx <- which(meta$subcluster == cluster_name)

  if (length(idx) == 0) {
    stop("Subcluster not found: ", cluster_name)
  }

  sub_meta <- meta[idx, , drop = FALSE]

  sub_counts <- as.matrix(
    counts[, idx, drop = FALSE]
  )

  # cell-count filtering
  keep <- sub_meta$cell_number >= min_cells

  sub_meta <- sub_meta[keep, , drop = FALSE]

  sub_counts <- sub_counts[, keep, drop = FALSE]

  # ensure group order
  sub_meta$group <- droplevels(sub_meta$group)

  # independent sample count check
  group_n <- table(sub_meta$group)

  cat("Sample numbers:\n")
  print(group_n)

  if (!all(c("HC", "Pd") %in% names(group_n))) {
    stop("One comparison group is missing.")
  }

  if (any(group_n < 3)) {
    stop(
      "Fewer than 3 independent samples in one group. ",
      "Inferential analysis stopped."
    )
  }

  # check sample uniqueness
  stopifnot(!anyDuplicated(sub_meta$sample))

  # record library information
  lib_size <- colSums(sub_counts)

  sample_qc <- data.frame(
    sample = sub_meta$sample,
    group = sub_meta$group,
    cell_number = sub_meta$cell_number,
    library_size = lib_size
  )

  write.csv(
    sample_qc,
    file.path(
      result_dir,
      paste0(gsub("[^A-Za-z0-9]+", "_",
                  cluster_name), "_sample_QC.csv")
    ),
    row.names = FALSE
  )

  # remove COGs with zero total counts
  sub_counts <- sub_counts[
    rowSums(sub_counts) > 0,
    ,
    drop = FALSE
  ]

  # build the edgeR object
  group <- factor(
    sub_meta$group,
    levels = c("HC", "Pd")
  )

  y <- DGEList(
    counts = sub_counts,
    group = group
  )

  # design matrix
  design <- model.matrix(~ group)

  # low-expression filtering
  keep_gene <- filterByExpr(
    y,
    design = design
  )

  y <- y[
    keep_gene,
    ,
    keep.lib.sizes = FALSE
  ]

  cat("COGs before filtering:",
      nrow(sub_counts), "\n")

  cat("COGs after filtering:",
      nrow(y), "\n")

  if (nrow(y) < 2) {
    stop("Too few COGs after filtering.")
  }

  # TMM normalisation
  y <- calcNormFactors(
    y,
    method = "TMM"
  )

  # estimate dispersion
  y <- estimateDisp(
    y,
    design,
    robust = TRUE
  )

  # quasi-likelihood model
  fit <- glmQLFit(
    y,
    design,
    robust = TRUE
  )

  qlf <- glmQLFTest(
    fit,
    coef = 2
  )

  # export full differential expression results
  res <- topTags(
    qlf,
    n = Inf,
    sort.by = "PValue"
  )$table

  res$COG_ID <- rownames(res)

  # merge gene annotations
  res <- merge(
    res,
    anno,
    by = "COG_ID",
    all.x = TRUE,
    sort = FALSE
  )

  # sort by P value
  res <- res[
    order(res$PValue),
  ]

  # save full results
  prefix <- gsub(
    "[^A-Za-z0-9]+",
    "_",
    cluster_name
  )

  write.csv(
    res,
    file.path(
      result_dir,
      paste0(prefix, "_DE_full.csv")
    ),
    row.names = FALSE
  )

  # FDR-significant results
  sig <- res[
    !is.na(res$FDR) & res$FDR < 0.05,
  ]

  write.csv(
    sig,
    file.path(
      result_dir,
      paste0(prefix, "_DE_FDR05.csv")
    ),
    row.names = FALSE
  )

  # draw MA plot
  png(
    file.path(
      result_dir,
      paste0(prefix, "_MA.png")
    ),
    width = 1800,
    height = 1500,
    res = 200
  )

  plotMD(
    qlf,
    status = decideTests(
      qlf,
      adjust.method = "BH",
      p.value = 0.05
    ),
    main = cluster_name
  )

  abline(h = c(-1, 1), lty = 2)

  dev.off()

  # summarise results
  summary_result <- data.frame(
    subcluster = cluster_name,
    analysis_type = analysis_type,
    HC_samples = sum(group == "HC"),
    Pd_samples = sum(group == "Pd"),
    COGs_tested = nrow(res),
    FDR05_COGs = sum(res$FDR < 0.05,
                     na.rm = TRUE),
    min_FDR = min(res$FDR,
                  na.rm = TRUE)
  )

  write.csv(
    summary_result,
    file.path(
      result_dir,
      paste0(prefix, "_summary.csv")
    ),
    row.names = FALSE
  )

  cat("FDR < 0.05:",
      sum(res$FDR < 0.05, na.rm = TRUE),
      "\n")

  return(summary_result)
}

# ---------------------------
# 6. run the primary analysis
# ---------------------------

results <- list()

results[["Nicotinamide"]] <- run_edgeR(
  "Nicotinamide metabolism",
  min_cells = min_cells_primary,
  analysis_type = "Primary"
)

results[["Twitching"]] <- run_edgeR(
  "Twitching motility",
  min_cells = min_cells_primary,
  analysis_type = "Primary"
)

# ---------------------------
# 7. Translation regulation
#    exploratory analysis: retain samples with >= 5 cells
# ---------------------------

results[["Translation"]] <- run_edgeR(
  "Translation regulation",
  min_cells = 5,
  analysis_type = "Exploratory"
)

# ---------------------------
# 8. summary
# ---------------------------

final_summary <- do.call(
  rbind,
  results
)

write.csv(
  final_summary,
  file.path(
    result_dir,
    "13_Final_DE_Summary.csv"
  ),
  row.names = FALSE
)

cat("\n====================================\n")
cat("All analyses completed.\n")
cat("Results directory:\n")
cat(result_dir, "\n")
cat("====================================\n")

writeLines(
  capture.output(sessionInfo()),
  file.path(result_dir, "13_sessionInfo.txt")
)
