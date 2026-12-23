# get_cell_line_annotation

Get cell line annotation data table

## Usage

``` r
get_cell_line_annotation(
  data,
  fname = "cell_lines.csv",
  fill = "unknown",
  annotation_package = get_default_annotation_package()
)
```

## Arguments

- data:

  data.table with cell line identifiers to be matched

- fname:

  string with file name containing the annotation

- fill:

  string indicating how unknown cell lines should be filled in the DB

- annotation_package:

  string with the name of the package containing the annotation, or
  `NULL` for no package; in that case the identifiers are used as names
  and the other annotations are set to `fill`. The default is the option
  `gDRcore.annotation_package` if set, otherwise the optional default
  annotation package if installed, otherwise `NULL`.

## Value

data.table with cell line annotations

## Examples

``` r
data <- data.table::data.table(clid = c("CL1", "CL2", "CL3"))
cell_line_annotation <- get_cell_line_annotation(data)
#> INFO [2026-12-23 09:18:14] No annotation package: cell line names are the identifiers and the other annotations are filled in, unless the input data give them
```
