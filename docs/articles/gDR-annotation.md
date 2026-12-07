# gDR annotation

## Data Annotation Process for gDR Pipeline

### Introduction

Before running the gDR pipeline, it is essential to annotate the data
properly with drug and cell line information. This document outlines the
process of data annotation and the requirements for the annotation
files.

### Annotation Files

gDR uses two types of annotation: drug annotation and cell line
annotation. These annotations are added to a data table before running
the pipeline. The scripts for adding data annotation are located in
`R/add_annotation.R`, which contains several primary functions:
`annotate_dt_with_cell_line`, `annotate_dt_with_drug`,
`get_cell_line_annotation`, and `get_drug_annotation` for receiving the
default annotation for the data. Additionally, `annotate_se_with_drug`,
`annotate_mae_with_drug`, `annotate_se_with_cell_line`, and
`annotate_mae_with_cell_line` are provided to annotate
`SummarizedExperiment` and `MultiAssayExperiment` objects. It is
recommended to run the `cleanup_metadata` function, which adds
annotations and performs some data cleaning.

#### Annotation Sources

`get_cell_line_annotation` and `get_drug_annotation` take the annotation
from the package given in `annotation_package`. By default this is:

- the package set in the option `gDRcore.annotation_package`, if the
  option is set;
- `gDRinternal`, if it is installed (see below);
- no package otherwise.

Without an annotation package, cell lines and drugs keep their
identifiers as names, and the other annotations are set to `fill`
(`"unknown"` by default). The reference division time of the cell lines
is `NA`.

A package other than `gDRinternal` provides the annotation as two CSV
files in `inst/annotation_data`: `cell_lines.csv` and `drugs.csv`.
`gDRtestData` has such files for its synthetic data and is used this way
in the tests:

``` r
get_cell_line_annotation(data.table::data.table(clid = "CL00011"), annotation_package = "gDRtestData")
options(gDRcore.annotation_package = "gDRtestData")
```

#### User Annotation

Users can also pass their own annotation tables to `merge_data` and
`cleanup_metadata` through the `cell_line_annotation` and
`drug_annotation` arguments. The tables need the columns listed in the
next section.

``` r
cell_line_annotation <- data.table::fread("some/path/to/cell_line_annotation.csv")
drug_annotation <- data.table::fread("some/path/to/drug_annotation.csv")
input_df <- merge_data(
  manifest,
  treatments,
  data,
  cell_line_annotation = cell_line_annotation,
  drug_annotation = drug_annotation
)
```

### Annotation Requirements

gDR has specific requirements for the annotation files to properly
annotate the data.

#### Drug Annotation Requirements

The obligatory fields for drug annotation are:

- `Gnumber`: Represents the ID of the drug.
- `DrugName`: Represents the name of the drug.
- `drug_moa`: Represents the drug mechanism of action.

#### Cell Line Annotation Requirements

The obligatory fields for cell line annotation are:

- `clid`: Represents the cell line ID.
- `CellLineName`: Represents the name of the cell line.
- `Tissue`: Represents the primary tissue of the cell line.
- `ReferenceDivisionTime`: Represents the doubling time of the cell line
  in hours.
- `parental_identifier`: Represents the name of the parental cell line.
- `subtype`: Represents the subtype of the cell line.

If some information is not known for the cell line or drug, the
corresponding field should be left empty or NA. Nonetheless, since the
fill parameter is consistently specified in the annotation function, the
default value of ‘unknown’ can be altered by the user.

### Annotating SummarizedExperiment and MultiAssayExperiment Objects

To annotate `SummarizedExperiment` and `MultiAssayExperiment` objects,
use the functions `annotate_se_with_drug`, `annotate_mae_with_drug`,
`annotate_se_with_cell_line`, and `annotate_mae_with_cell_line`. These
functions take the experiment objects and the corresponding annotation
tables as input and return the annotated objects.

``` r
# Example for SummarizedExperiment
se <- SummarizedExperiment::SummarizedExperiment(
  rowData = data.table::data.table(Gnumber = c("D1", "D2", "D3"))
)
drug_annotation <- get_drug_annotation(data.table::as.data.table(SummarizedExperiment::rowData(se)))
annotated_se <- annotate_se_with_drug(se, drug_annotation)

# Example for MultiAssayExperiment
mae <- MultiAssayExperiment::MultiAssayExperiment(
  experiments = list(exp1 = SummarizedExperiment::SummarizedExperiment(
    rowData = data.table::data.table(clid = c("CL1", "CL2", "CL3"))
  ))
)
cell_line_annotation <- get_cell_line_annotation(data.table::as.data.table(
  SummarizedExperiment::rowData(
    MultiAssayExperiment::experiments(mae)[[1]])))
annotated_mae <- annotate_mae_with_cell_line(mae, cell_line_annotation)
```

### Additional Information for Genentech/Roche Users

For users within Genentech/Roche, we recommend utilizing our internal
annotation databases. We provide the `gDRinternal` package specifically
for internal users, which includes functions for managing internal
annotation data. If `gDRinternal` is installed, `gDRcore` uses it as the
source of annotation, unless the option `gDRcore.annotation_package` is
set.

### Conclusion

Proper annotation of drug and cell line data is crucial for running the
gDR pipeline effectively. By adhering to the annotation requirements and
following the outlined process, users can ensure accurate and reliable
results from the pipeline.

## SessionInfo

``` r
sessionInfo()
#> R version 4.6.2 (2026-10-29)
#> Platform: x86_64-pc-linux-gnu
#> Running under: Ubuntu 26.04.1 LTS
#> 
#> Matrix products: default
#> BLAS:   /usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3 
#> LAPACK: /usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.32.so;  LAPACK version 3.12.0
#> 
#> locale:
#>  [1] LC_CTYPE=C.UTF-8       LC_NUMERIC=C           LC_TIME=C.UTF-8       
#>  [4] LC_COLLATE=C.UTF-8     LC_MONETARY=C.UTF-8    LC_MESSAGES=C.UTF-8   
#>  [7] LC_PAPER=C.UTF-8       LC_NAME=C              LC_ADDRESS=C          
#> [10] LC_TELEPHONE=C         LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C   
#> 
#> time zone: UTC
#> tzcode source: system (glibc)
#> 
#> attached base packages:
#> [1] stats     graphics  grDevices utils     datasets  methods   base     
#> 
#> other attached packages:
#> [1] BiocStyle_2.43.0
#> 
#> loaded via a namespace (and not attached):
#>  [1] digest_0.6.39       desc_1.4.3          R6_2.6.1           
#>  [4] bookdown_0.48       fastmap_1.2.0       xfun_0.63          
#>  [7] cachem_1.1.0        knitr_1.52          htmltools_0.5.9    
#> [10] rmarkdown_2.32      lifecycle_1.0.5     cli_3.6.6          
#> [13] sass_0.5.0          pkgdown_2.2.1       textshaping_1.1.0  
#> [16] jquerylib_0.1.4     systemfonts_1.3.5   compiler_4.6.2     
#> [19] tools_4.6.2         ragg_1.5.2          bslib_0.12.0       
#> [22] evaluate_1.0.5      yaml_2.3.12         BiocManager_1.30.27
#> [25] otel_0.3.0          jsonlite_2.0.0      rlang_1.3.0        
#> [28] fs_2.1.0
```
