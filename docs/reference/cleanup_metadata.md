# cleanup_metadata

Cleanup a data.table with metadata

## Usage

``` r
cleanup_metadata(
  df_metadata,
  cell_line_annotation = NULL,
  drug_annotation = NULL
)
```

## Arguments

- df_metadata:

  a data.table with metadata

- cell_line_annotation:

  optional data.table with cell line annotations; if NULL (default),
  they are read with
  [`get_cell_line_annotation()`](https://gdrplatform.github.io/gDRcore/reference/get_cell_line_annotation.md)

- drug_annotation:

  optional data.table with drug annotations; if NULL (default), they are
  read with
  [`get_drug_annotation()`](https://gdrplatform.github.io/gDRcore/reference/get_drug_annotation.md)

## Value

a data.table with cleaned metadata

## Details

Adds annotations and check whether user provided correct input data. For
each cell line and drug, an annotation value that the input data give (a
name, a tissue, a mechanism of action) is kept; the annotation table, or
the annotation package, fills the values the input lacks, and the
identifier and `"unknown"` fill the rest.

## Examples

``` r
df <- data.table::data.table(
  clid = "CELL_LINE",
  Gnumber = "DRUG_1",
  Concentration = c(0, 1),
  Duration = 72
)
cleanup_df <- cleanup_metadata(df)
#> INFO [2026-12-23 09:18:07] No annotation package: cell line names are the identifiers and the other annotations are filled in, unless the input data give them
#> INFO [2026-12-23 09:18:07] No annotation package: drug names are the identifiers and the other annotations are filled in, unless the input data give them
```
