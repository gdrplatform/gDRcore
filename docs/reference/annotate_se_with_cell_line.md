# annotate_se_with_cell_line

Annotate the colData of a SummarizedExperiment object with cell line
annotations

## Usage

``` r
annotate_se_with_cell_line(se, cell_line_annotation, fill = "unknown")
```

## Arguments

- se:

  SummarizedExperiment object containing dose-response data

- cell_line_annotation:

  data.table with cell line annotations

- fill:

  string indicating how unknown cell lines should be filled in the DB

## Value

SummarizedExperiment object with annotated cell lines

## Examples

``` r
se <- SummarizedExperiment::SummarizedExperiment(
   colData = data.table::data.table(clid = c("CL1", "CL2", "CL3"))
)
cell_line_annotation <- get_cell_line_annotation(data.table::as.data.table(SummarizedExperiment::colData(se)))
#> INFO [2026-12-23 17:28:20] No annotation package: cell line names are the identifiers and the other annotations are filled in, unless the input data give them
annotated_se <- annotate_se_with_cell_line(se, cell_line_annotation)
```
