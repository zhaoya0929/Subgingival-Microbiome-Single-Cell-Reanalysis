# Portable paths -------------------------------------------------
repo_dir <- Sys.getenv("SUBGINGIVAL_REPO_DIR", unset = getwd())
source(file.path(repo_dir, "02_Scripts", "config.R"))
# ----------------------------------------------------------------

# Inspect the archive without extracting it
matrix_file <- file.path(matrix_dir, "matrices.tar.gz")

# Check whether the file exists
file.exists(matrix_file)

# Check file size
file.info(matrix_file)$size / 1024^2

# List files inside the archive
matrix_files <- untar(
  matrix_file,
  list = TRUE
)

# output all file names
print(matrix_files)

# count files
length(matrix_files)

# save the file list
writeLines(
  matrix_files,
  file.path(result_dir, "03_matrix_file_list.txt")
)

cat("Archive inventory exported.\n")
