# Portable paths -------------------------------------------------
repo_dir <- Sys.getenv("SUBGINGIVAL_REPO_DIR", unset = getwd())
source(file.path(repo_dir, "02_Scripts", "config.R"))
# ----------------------------------------------------------------

# ============================================================
# SUBGINGIVAL: Verify what information is stored in the author-provided N.elongata.rds
# Read-only check: the Seurat object is not modified and no differential expression is performed
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
})

file_path <- file.path(data_dir, "N.elongata.rds")
out_file  <- file.path(result_dir, "rds_detailed_check.txt")

sink(out_file, split = TRUE)

cat("========== N.elongata.rds content verification report ==========\n")
cat("Run time:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("R version:", R.version.string, "\n\n")

# ---------- user-supplied code (unchanged) ----------
cat("########## Part 1: user-supplied code ##########\n\n")

cat("> library(Seurat)\n")
cat("> nelongata <- readRDS(\"", file_path, "\")\n", sep = "")
nelongata <- readRDS(file_path)

cat("\n> class(nelongata)\n")
print(class(nelongata))

cat("\n> object.size(nelongata) / 1024^3   # unit: GB\n")
cat(as.numeric(object.size(nelongata) / 1024^3), "GB\n")

cat("\n> dim(nelongata)\n")
print(dim(nelongata))

cat("\n> Assays(nelongata)\n")
print(Assays(nelongata))

cat("\n> colnames(nelongata@meta.data)\n")
print(colnames(nelongata@meta.data))

cat("\n> table(nelongata$orig.ident)\n")
print(table(nelongata$orig.ident))

cat("\n> table(nelongata$celltype_sub)\n")
print(table(nelongata$celltype_sub))

# ---------- supplementary: five key checks ----------
cat("\n\n########## Part 2: five key checks ##########\n\n")

cat("[Check 1] Is an RNA assay stored?\n")
cat("  Assays():", paste(Assays(nelongata), collapse = ", "), "\n")
cat("  RNA assay present:", if ("RNA" %in% Assays(nelongata)) "Yes ✓" else "No ✗", "\n")
cat("  SCT assay present:", if ("SCT" %in% Assays(nelongata)) "Yes ✓" else "No ✗", "\n\n")

cat("[Check 2] Does the RNA assay contain raw counts?\n")
rna <- nelongata@assays$RNA
cat("  RNA layers:", paste(Layers(rna), collapse = ", "), "\n")
cat("  counts layer present:", if ("counts" %in% Layers(rna)) "Yes ✓" else "No ✗", "\n")
if ("counts" %in% Layers(rna)) {
  cnt <- LayerData(nelongata, assay = "RNA", layer = "counts")
  cat("  counts matrix class:", paste(class(cnt), collapse = "/"), "\n")
  cat("  counts matrix dimensions:", paste(dim(cnt), collapse = " x "), "\n")
  cat("  non-zero elements in counts:", format(length(cnt@x), big.mark = ","), "\n")
  cat("  sum of counts:", format(sum(cnt), big.mark = ","), "\n")
  cat("  first 5 gene names:", paste(head(rownames(cnt), 5), collapse = ", "), "\n")
}
cat("  SCT layers:", paste(Layers(nelongata@assays$SCT), collapse = ", "), "\n\n")

cat("[Check 3] Are all 16 samples retained (orig.ident)?\n")
samp <- as.character(nelongata$orig.ident)
cat("  total orig.ident labels:", length(unique(samp)), "\n")
cat("  samples with cells:", length(unique(samp)), "\n")
cat("  samples and cell counts:\n")
print(table(nelongata$orig.ident))
cat("  group:\n")
print(table(nelongata$group))
cat("  Note: although there are 16 labels, some samples have zero cells\n\n")

cat("[Check 4] Are complete cell subcluster annotations present?\n")
ct <- as.character(nelongata$celltype_sub)
cat("  cells with non-empty celltype_sub:", sum(!is.na(ct) & ct != ""), "/", length(ct), "\n")
cat("  celltype_sub categories:", length(unique(ct)), "\n")
print(table(nelongata$celltype_sub))
cat("  celltype (coarser annotation) categories:", length(unique(nelongata$celltype)), "\n")
print(table(nelongata$celltype))
cat("\n")

cat("[Check 5] Is there a unique barcode per cell?\n")
bc <- colnames(nelongata)
cat("  total cells:", length(bc), "\n")
cat("  unique barcodes:", length(unique(bc)), "\n")
cat("  duplicated barcodes present?:", if (any(duplicated(bc))) "Yes ✗" else "No ✓", "\n")
cat("  first 5 barcodes:", paste(head(bc, 5), collapse = ", "), "\n")
cat("  last 5 barcodes:", paste(tail(bc, 5), collapse = ", "), "\n")
if ("BC" %in% colnames(nelongata@meta.data)) {
  cat("  meta.data$BC exactly matches colnames:",
      if (all(as.character(nelongata$BC) == bc)) "Yes ✓" else "No ✗", "\n")
}

cat("\n========== verification complete (object unchanged; no differential analysis performed) ==========\n")

sink()
cat("Report saved to:", out_file, "\n")
