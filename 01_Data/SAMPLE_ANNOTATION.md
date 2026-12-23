# Subgingival microbiome sample annotation

## 1. Study design

Sixteen clinical samples: healthy controls HC1-HC8 and periodontitis samples Pd1-Pd8. Tables S2/S3 of the original paper show sequencing data for all 16 samples; the five single-species RDS objects and COG matrices used here cover only part of the cells.

## 2. Cell counts: 16 samples x 5 species

Source: `05_species_sample_counts_wide.csv` (counts from this reanalysis).

| Sample | Group | L.mirabilis | N.elongata | P.gingivalis | P.intermedia | T.denticola |
|---|---|---|---|---|---|---|
| HC1 | HC | 710 | 277 | 182 | 0 | 0 |
| HC2 | HC | 315 | 95 | 0 | 0 | 0 |
| HC3 | HC | 5510 | 1753 | 0 | 168 | 0 |
| HC4 | HC | 786 | 0 | 0 | 116 | 0 |
| HC5 | HC | 1562 | 119 | 0 | 842 | 0 |
| HC6 | HC | 235 | 512 | 0 | 1243 | 0 |
| HC7 | HC | 1836 | 1409 | 0 | 83 | 0 |
| HC8 | HC | 656 | 169 | 0 | 503 | 0 |
| Pd1 | Pd | 506 | 433 | 0 | 251 | 0 |
| Pd2 | Pd | 182 | 53 | 152 | 982 | 129 |
| Pd3 | Pd | 280 | 319 | 144 | 1145 | 0 |
| Pd4 | Pd | 204 | 0 | 82 | 191 | 144 |
| Pd5 | Pd | 0 | 0 | 2039 | 270 | 1029 |
| Pd6 | Pd | 0 | 0 | 401 | 561 | 115 |
| Pd7 | Pd | 137 | 0 | 749 | 271 | 118 |
| Pd8 | Pd | 0 | 65 | 275 | 152 | 145 |

**Totals**: L.mirabilis 12,919; N.elongata 5,204; P.gingivalis 4,024; P.intermedia 6,778; T.denticola 1,680; overall 30,605 cells.

## 3. *N. elongata* sample distribution (primary analysis)

*N. elongata* was captured in 11 samples: HC1, HC2, HC3, HC5, HC6, HC7, HC8, Pd1, Pd2, Pd3, Pd8. HC4 and Pd4-Pd7 have zero cells in this species RDS; this reflects species composition, not sequencing failure.

| Sample | Matrix barcodes | RDS cells | Matched | Match rate | Fraction of matrix barcodes |
|---|---|---|---|---|---|
| HC1 | 9,151 | 277 | 277 | 100% | 3.0% |
| HC2 | 5,116 | 95 | 95 | 100% | 1.9% |
| HC3 | 11,893 | 1,753 | 1,753 | 100% | 14.7% |
| HC5 | 10,777 | 119 | 119 | 100% | 1.1% |
| HC6 | 9,899 | 512 | 512 | 100% | 5.2% |
| HC7 | 7,225 | 1,409 | 1,409 | 100% | 19.5% |
| HC8 | 9,744 | 169 | 169 | 100% | 1.7% |
| Pd1 | 8,698 | 433 | 433 | 100% | 5.0% |
| Pd2 | 5,778 | 53 | 53 | 100% | 0.9% |
| Pd3 | 8,815 | 319 | 319 | 100% | 3.6% |
| Pd8 | 7,000 | 65 | 65 | 100% | 0.9% |

"Fraction of matrix barcodes" is the number of *N. elongata* cells divided by all matrix barcodes for that sample. It is a relative detection clue among captured cells and is not equivalent to true microbial abundance.

## 4. Sample support for group comparisons

| Species | HC samples | Pd samples | Comparison |
|---|---|---|---|
| L. mirabilis | 8 | 5 | Suitable |
| N. elongata | 7 | 4 | Suitable |
| P. intermedia | 6 | 8 | Suitable |
| P. gingivalis | 1 | 7 | Descriptive only |
| T. denticola | 0 | 6 | Descriptive only (no HC control) |

All statistical tests use **independent samples** as replicates; cells are not treated as biological replicates.
