# Subgingival microbiome data dictionary

## 1. Single-species Seurat objects (*.rds)

The primary object `N.elongata.rds` is used as an example; the other four species have the same structure.

- Object class: `Seurat`
- Dimensions: 4,794 genes x 5,204 cells (*N. elongata*)
- Assays: `RNA` (layers `counts`, `data`, `scale.data`) and `SCT`
- Reductions: `pca`, `harmony`, `umap`
- `counts` layer: dgCMatrix sparse matrix, 718,494 non-zero elements, sum 1,208,496

### meta.data fields

| Field | Meaning |
|---|---|
| `orig.ident` | Sample ID (HC1-HC8, Pd1-Pd8; 16 labels, but see sample annotation for samples with cells) |
| `nCount_RNA` / `nFeature_RNA` | Total RNA UMIs / detected genes |
| `species_info` | Species name |
| `group` | Group: HC (healthy) or Pd (periodontitis) |
| `nCount_SCT` / `nFeature_SCT` | SCT-normalised counts / features |
| `SCT_snn_res.0.4` / `SCT_snn_res.0.35` | SCT clustering resolution labels |
| `seurat_clusters` | Final cluster number |
| `BC` | Cell barcode with sample prefix, for example `HC1_AACCGCGACCCAATCGGCAG` |
| `celltype` | Primary functional category (coarser, 8 classes) |
| `celltype_sub` | Secondary functional subcluster used in the main analysis (8 classes) |

The eight `celltype_sub` classes for *N. elongata* are: Twitching motility, Translation regulation, Nicotinamide metabolism, Cell adhesion, Signal transduction, Binding-effector, Polysaccharides degradation, Antioxidant defense.

## 2. COG expression matrix archive (`matrices.tar.gz`)

- Top-level directory `COG/`, containing 46 sample directories (16 clinical samples HC1-HC8 / Pd1-Pd8 plus 30 additional labels).
- Each sample directory contains the standard 10x triplet:
  - `barcodes.tsv.gz`: cell barcodes (bare 20 bp sequences, no sample prefix)
  - `features.tsv.gz`: three columns = COG ID / gene name / `Gene Expression`
  - `matrix.mtx.gz`: sparse expression matrix, orientation **features x cells** (for example HC1: 10,652 COGs x 9,151 barcodes)

## 3. Key derived-file fields

| File | Fields | Meaning |
|---|---|---|
| `05_species_cell_metadata.csv` | `orig.ident/group/species_info/celltype/celltype_sub/BC/species_file` | Annotation summary for 30,605 cells across five species |
| `09_Nelongata_Cell_Annotation.csv` | `sample/species/cell_barcode/group/celltype_sub` | Annotation for 5,204 *N. elongata* cells (prefix stripped from barcodes) |
| `10_Pseudobulk_Metadata.csv` | `sample/group/subcluster/cell_number` | 79 sample-subcluster combinations; MTX column order follows this file's row order |
| `10_COG_ID.txt` | one column, one row per COG | 42,371 COG IDs; MTX row order follows this file |
| `10_Nelongata_COG_Pseudobulk.mtx` | - | 42,371 x 79 raw-count matrix, 102,521 non-zero elements |
| `12_Pseudobulk_QC.csv` | `sample/group/subcluster/cell_number/library_size/detected_COGs` | Cell count, library size and detected COGs per combination |
| `*_DE_full.csv` | `COG_ID/logFC/logCPM/F/PValue/FDR/Gene/Feature_type` | edgeR QL differential expression results, contrast Pd vs HC |

## 4. Barcode naming and matching rules

- Seurat barcode format: `sample_prefix_bare_barcode` (for example `HC1_AACCGCGACCCAATCGGCAG`).
- Matrix barcodes are bare sequences; matching is performed after stripping the sample prefix and taking the intersection.
- Full barcodes with prefixes are unique. After stripping prefixes, 4 bare sequences are shared across samples; therefore uniqueness is checked on full barcodes.
- Matching result: all 30,605 cells across five species and all 5,204 *N. elongata* cells matched 100% to the corresponding sample COG matrix.
