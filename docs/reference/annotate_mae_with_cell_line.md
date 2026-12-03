# annotate_mae_with_cell_line

Annotate MultiAssayExperiment object with cell line annotations

## Usage

``` r
annotate_mae_with_cell_line(mae, cell_line_annotation, fill = "unknown")
```

## Arguments

- mae:

  MultiAssayExperiment object containing dose-response data

- cell_line_annotation:

  data.table with cell line annotations

- fill:

  string indicating how unknown cell lines should be filled in the DB

## Value

MultiAssayExperiment object with annotated cell lines

## Examples

``` r
mae <- MultiAssayExperiment::MultiAssayExperiment(
   experiments = list(exp1 = SummarizedExperiment::SummarizedExperiment(
     colData = data.table::data.table(clid = c("CL1", "CL2", "CL3"))
   ))
)
cell_line_annotation <- get_cell_line_annotation(data.table::as.data.table(
   SummarizedExperiment::colData(
     MultiAssayExperiment::experiments(mae)[[1]])))
#> INFO [2026-12-03 09:16:02] No annotation package: cell line identifiers are used as names, the other annotations are filled in
annotated_mae <- annotate_mae_with_cell_line(mae, cell_line_annotation)
```
