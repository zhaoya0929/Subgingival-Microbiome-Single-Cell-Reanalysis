# Portable paths -------------------------------------------------
repo_dir <- Sys.getenv("SUBGINGIVAL_REPO_DIR", unset = getwd())
source(file.path(repo_dir, "02_Scripts", "config.R"))
# ----------------------------------------------------------------

library(Matrix)

project_dir <- pb_dir

# read data
mat <- readMM(
  file.path(project_dir, "10_Nelongata_COG_Pseudobulk.mtx")
)

meta <- read.csv(
  file.path(project_dir, "10_Pseudobulk_Metadata.csv")
)

cog <- read.csv(
  file.path(project_dir, "10_COG_Annotation.csv")
)

# basic checks
stopifnot(
  nrow(mat) == nrow(cog),
  ncol(mat) == nrow(meta)
)

# compute expression metrics per sample-subcluster
qc <- data.frame(
  sample = meta$sample,
  group = meta$group,
  subcluster = meta$subcluster,
  cell_number = meta$cell_number,
  library_size = Matrix::colSums(mat),
  detected_COGs = Matrix::colSums(mat > 0)
)

# count independent samples per subcluster in each group
subcluster_summary <- do.call(
  rbind,
  lapply(unique(qc$subcluster), function(s) {

    d <- qc[qc$subcluster == s, ]

    data.frame(
      subcluster = s,
      HC_samples = sum(d$group == "HC"),
      Pd_samples = sum(d$group == "Pd"),
      HC_cells = sum(d$cell_number[d$group == "HC"]),
      Pd_cells = sum(d$cell_number[d$group == "Pd"]),
      HC_median_cells = median(
        d$cell_number[d$group == "HC"]
      ),
      Pd_median_cells = median(
        d$cell_number[d$group == "Pd"]
      )
    )
  })
)

# export files
write.csv(
  qc,
  file.path(project_dir, "12_Pseudobulk_QC.csv"),
  row.names = FALSE
)

write.csv(
  subcluster_summary,
  file.path(project_dir, "12_Subcluster_Sample_Summary.csv"),
  row.names = FALSE
)

cat("QC complete\n")
cat("sample-subcluster combinations:", nrow(qc), "\n")
cat("combinations with fewer than 10 cells:",
    sum(qc$cell_number < 10), "\n")
cat("combinations with fewer than 20 cells:",
    sum(qc$cell_number < 20), "\n")

print(subcluster_summary)
