# gDRcore

    #> Warning: replacing previous import 'S4Arrays::makeNindexFromArrayViewport' by
    #> 'DelayedArray::makeNindexFromArrayViewport' when loading 'SummarizedExperiment'

## Overview

The `gDRcore` is part of the `gDR` suite. The package provides a set of
tools to process and analyze drug response data.

## Introduction

### Data model

The data model is built on the MultiAssayExperiment (MAE) structure.
Within an MAE, each SummarizedExperiment (SE) contains a different
experiment type (e.g., single-agent or combination treatment). Columns
of the MAE are defined by the cell lines and any modifications to them
and are shared with the SEs. Rows are defined by the treatments (e.g.,
drugs, perturbations) and are specific to each SE. Assays of the SE are
the different levels of data processing (raw, control, normalized,
averaged data, as well as metrics). Each nested element of the assays of
the SEs comprises the series themselves as a table (data.table in
practice). Although not all elements need to have a series or the same
number of elements, the attributes (columns of the table) should be
consistent across the SE.

### Drug processing

For drug response data, the input files need to be merged such that each
measurement (data) is associated with the correct metadata (cell line
properties and treatment definition). Metadata can be added with the
function `cleanup_metadata` if the right reference databases are in
place.

### Required columns

To process the data through `runDrugResponseProcessingPipeline`, the
input data should contain the required columns as well as optional
columns.

For single-agent experiments, the required columns are: \* Gnumber \*
DrugName \* drug_moa \* Concentration \* clid \* CellLineName \* Tissue
\* ReferenceDivisionTime \* parental_identifier \* subtype \* Duration
\* ReadoutValue

For combination experiments, additional required fields are: \*
Gnumber_2 \* DrugName_2 \* drug_moa_2 \* Concentration_2

If these columns have other names in your data, pass the names in
`input_identifiers`,
e.g. `runDrugResponseProcessingPipeline(input_df, input_identifiers = c(Compound = "drug_name", Hours = "duration"))`.
The columns are renamed to the names above, so the results carry the gDR
names, and the mapping is kept in `metadata(se)$input_identifiers`. The
other pipeline arguments, such as `override_untrt_controls`, can use
your names too. The well position columns are not mapped (name them
`WellRow` and `WellColumn`), and custom untreated tags are still set
with
[`gDRutils::set_env_identifier()`](https://gdrplatform.github.io/gDRutils/reference/identifiers.html);
for column names that route still works but is no longer needed.

gDR supports the inclusion of any additional metadata in the long table
for the pipeline. However, the most common supported by default are:

- Barcode (or Plate)
- BackgroundValue
- WellRow
- WellColumn

### gDR pipeline

When the data and metadata are merged into a long table, the wrapper
function `runDrugResponseProcessingPipeline` can be used to generate an
MAE with processed and analyzed data.

![Figure 1. The overview of the
runDrugResponseProcessingPipeline.](https://raw.githubusercontent.com/gdrplatform/gDRcore/main/inst/images/pipeline2.png).

In practice, `runDrugResponseProcessingPipeline` performs the following
steps:

- `create_SE`: Creates the structure of the MAE and the associated SEs
  by assigning metadata into the row and column attributes. The
  assignment is performed in the function `split_SE_components` (see
  details below for the assumptions made when building SE structures).
  `create_SE` also dispatches the raw data and controls into the right
  nested tables. Note that data may be duplicated between different SEs
  to make them self-contained.
- `normalize_SE`: Normalizes the raw data based on the control.
  Calculation of the GR value is based on a cell line division time
  provided by the reference database if no pre-treatment control is
  provided. If both pieces of information are missing, GR values cannot
  be calculated. Additional normalization can be added as new rows in
  the nested table.
- `average_SE`: Averages technical replicates that are stored in the
  same nested table.
- `fit_SE`: Fits the dose-response curves and calculates response
  metrics for each normalization type.
- `fit_SE.combinations`: Calculates synergy scores for drug combination
  data and, if the data is appropriate, fits along the two drugs and
  matrix-level metrics (e.g., isobolograms) are calculated. This is also
  performed for each normalization type independently.

![Figure 2. Detailed overview of the drug processing
pipeline.](https://raw.githubusercontent.com/gdrplatform/gDRcore/main/inst/images/pipeline.png).

The functions used to process the data have parameters for specifying
the names of the variables and assays. Additional parameters are
available to personalize the processing steps, such as forcing the
nesting (or not) of an attribute and specifying attributes that should
be considered as technical replicates or not.

## Use Cases

### Data preprocessing

Please familiarize yourself with the `gDRimport` package, which contains
a variety of tools to prepare input data for `gDRcore`.

This example is based on the artificial dataset called `data1` available
within the `gDRimport` package. `gDR` requires three types of data that
should be used as the raw input: Template, Manifest, and RawData. More
information about these three types of data can be found in our general
documentation.

``` r
td <- gDRimport::get_test_data()
```

The provided dataset needs to be merged into one `data.table` object to
be able to run the gDR pipeline. This process can be done using two
functions:
[`gDRimport::load_data()`](https://gdrplatform.github.io/gDRimport/reference/load_data.html)
and
[`gDRcore::merge_data()`](https://gdrplatform.github.io/gDRcore/reference/merge_data.md).

### Running gDR pipeline

We provide an all-in-one function that splits data into appropriate data
types, creates the SummarizedExperiment object for each data type,
splits data into treatment and control assays, normalizes, averages,
calculates gDR metrics, and finally, creates the MultiAssayExperiment
object. This function is called `runDrugResponseProcessingPipeline`.

``` r
mae <- runDrugResponseProcessingPipeline(input_df)
```

``` r
mae
#> A MultiAssayExperiment object of 2 listed
#>  experiments with user-defined names and respective classes.
#>  Containing an ExperimentList class object of length 2:
#>  [1] combination: SummarizedExperiment with 2 rows and 6 columns
#>  [2] single-agent: SummarizedExperiment with 3 rows and 6 columns
#> Functionality:
#>  experiments() - obtain the ExperimentList instance
#>  colData() - the primary/phenotype DataFrame
#>  sampleMap() - the sample coordination DataFrame
#>  `$`, `[`, `[[` - extract colData columns, subset, or experiment
#>  *Format() - convert into a long or wide DataFrame
#>  assays() - convert ExperimentList to a SimpleList of matrices
#>  exportClass() - save data to flat files
```

And we can subset the MultiAssayExperiment to receive the
SummarizedExperiment specific to any data type, e.g.

``` r
mae[["single-agent"]]
#> class: SummarizedExperiment 
#> dim: 3 6 
#> metadata(6): identifiers experiment_metadata ... fit_parameters
#>   .internal
#> assays(5): RawTreated Controls Normalized Averaged Metrics
#> rownames(3): G00002_G00002_unknown_168 G00004_G00004_unknown_168
#>   G00011_G00011_unknown_168
#> rowData names(4): Gnumber DrugName drug_moa Duration
#> colnames(6): CL00011_CL00011_unknown_unknown_unknown_NA
#>   CL00012_CL00012_unknown_unknown_unknown_NA ...
#>   CL00015_CL00015_unknown_unknown_unknown_NA
#>   CL00018_CL00018_unknown_unknown_unknown_NA
#> colData names(6): clid CellLineName ... subtype ReferenceDivisionTime
```

### Data extraction

Extraction of the data from either `MultiAssayExperiment` or
`SummarizedExperiment` objects into more user-friendly structures, as
well as other data transformations, can be done using `gDRutils`. We
encourage reading the `gDRutils` vignette to familiarize yourself with
these functionalities.

### Custom fitting

The standard pipeline uses
[`fit_SE()`](https://gdrplatform.github.io/gDRcore/reference/runDrugResponseProcessingPipelineFxns.md),
which fits a 3-parameter Hill (log-logistic) model to each curve: the
Hill slope `h`, the lower asymptote `x_inf` and the half-maximal
concentration `ec50` are fitted, and the upper asymptote `x_0` is fixed
at 1. If you need a different fitting approach (alternative models,
Bayesian fits, or custom metrics), the
[`apply_fit()`](https://gdrplatform.github.io/gDRutils/reference/apply_fit.html)
family lets you plug in any fitting function without modifying the
pipeline internals.

#### apply_fit(): generic interface

[`apply_fit()`](https://gdrplatform.github.io/gDRutils/reference/apply_fit.html)
(from `gDRutils`, re-exported by `gDRcore`) is the entry point for
custom fits;
[`apply_custom_fit()`](https://gdrplatform.github.io/gDRcore/reference/apply_custom_fit.md)
is a deprecated alias that gives a warning and calls
[`apply_fit()`](https://gdrplatform.github.io/gDRutils/reference/apply_fit.html).
It applies a user-supplied `fit_fn` to every (row × column ×
normalization_type) triplet in the input assay and persists results into
any named output assay. Experiment type is declared via `data_type`,
which resolves default slicing behaviour.

``` r
se <- mae[["single-agent"]]

my_fit_fn <- function(avg_dt) {
  list(
    x_mean   = mean(avg_dt$x, na.rm = TRUE),
    x_sd     = sd(avg_dt$x, na.rm = TRUE),
    n_points = nrow(avg_dt)
  )
}

# Results go into a custom-named assay — no collision with gDR native "Metrics"
se_out <- apply_fit(
  se,
  fit_fn       = my_fit_fn,
  data_type    = "single-agent",
  output_assay = "custom_summary",
  fit_source   = "my_analysis"
)
assayNames(se_out)   # includes "custom_summary"
```

Multiple fit functions can be applied by chaining calls:

``` r
combo_se_out <- combo_se |>
  apply_fit(bliss_fit_fn, "combination",
            output_assay = "custom_bliss", fit_source = "bliss") |>
  apply_fit(hss_fit_fn,   "combination",
            output_assay = "custom_hss",   fit_source = "hss")
```

An optional `summary_fn` can aggregate across normalization types for a
cell-level summary:

``` r
synergy_summary <- function(fit_dt) {
  list(
    mean_bliss_score = mean(fit_dt$bliss_score, na.rm = TRUE),
    any_synergistic  = any(fit_dt$bliss_score > 0, na.rm = TRUE)
  )
}

combo_se_out <- apply_fit(
  combo_se, bliss_fit_fn, "combination",
  output_assay  = "custom_bliss",
  summary_fn    = synergy_summary,
  summary_assay = "custom_bliss_summary",
  fit_source    = "bliss"
)
```

#### apply_fit_to_se() — single-agent convenience wrapper

[`apply_fit_to_se()`](https://gdrplatform.github.io/gDRutils/reference/apply_fit_to_se.html)
is a convenience wrapper for the single-agent case that writes into the
standard Metrics assay:

``` r
se_out <- apply_fit_to_se(
  mae[["single-agent"]],
  fit_fn     = fit_drug_response_metrics,
  fit_source = "hill_custom"
)
```

#### Key features

- **`merge = "merge"`** (default): new metrics coexist with existing
  rows, keyed by `fit_source` + slicing column values. Calling twice
  with the same `fit_source` is idempotent.
- **`merge = "replace"`**: overwrites the output assay, except the
  native gDR rows, which only the gDR pipeline replaces.
- **`on_error = "warn"`** (default): failed cells emit a warning and are
  skipped. Use `"stop"` to halt on the first error.
- **Named output assays**: each `fit_fn` owns its own assay name — no
  risk of overwriting gDR native assays (`"Metrics"`, `"scores"`,
  `"excess"`, etc.).

#### Reference implementations

| Function | Data type | Output assay | What it computes |
|----|----|----|----|
| [`fit_drug_response_metrics()`](https://gdrplatform.github.io/gDRutils/reference/fit_drug_response_metrics.html) | single-agent | any | 3-parameter Hill fit, `x_0` fixed at 1 (mirrors `fit_SE`) |
| [`fit_drug_response_metrics_4p()`](https://gdrplatform.github.io/gDRutils/reference/fit_drug_response_metrics_4p.html) | single-agent | any | 4-parameter Hill fit, `x_0` fitted as well |
| [`bliss_fit_fn()`](https://gdrplatform.github.io/gDRcore/reference/bliss_fit_fn.md) | combination | any | Bliss independence score and excess |
| [`hss_fit_fn()`](https://gdrplatform.github.io/gDRcore/reference/hss_fit_fn.md) | combination | any | Highest Single Agent score and excess |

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
#> [1] gDRcore_1.13.41    gDRtestData_1.13.5 BiocStyle_2.43.1  
#> 
#> loaded via a namespace (and not attached):
#>  [1] farver_2.1.2                fastmap_1.2.0              
#>  [3] BumpyMatrix_1.23.0          TH.data_1.1-5              
#>  [5] digest_0.6.39               lifecycle_1.0.5            
#>  [7] gDRutils_1.13.40            survival_3.8-12            
#>  [9] magrittr_2.0.5              compiler_4.6.2             
#> [11] rlang_1.3.0                 sass_0.5.0                 
#> [13] drc_4.0-0                   tools_4.6.2                
#> [15] plotrix_3.8-16              yaml_2.3.12                
#> [17] data.table_1.18.6.1         knitr_1.52                 
#> [19] lambda.r_1.2.6              S4Arrays_1.15.5            
#> [21] DelayedArray_0.41.0         RColorBrewer_1.1-3         
#> [23] abind_1.4-8                 multcomp_1.4-32            
#> [25] BiocParallel_1.49.2         purrr_1.3.0                
#> [27] BiocGenerics_0.61.1         desc_1.4.3                 
#> [29] grid_4.6.2                  stats4_4.6.2               
#> [31] scales_1.4.0                gtools_3.9.5               
#> [33] MASS_7.3-66                 MultiAssayExperiment_1.41.2
#> [35] SummarizedExperiment_1.45.0 cli_3.6.6                  
#> [37] mvtnorm_1.5-0               rmarkdown_2.33             
#> [39] ragg_1.6.0                  generics_0.1.4             
#> [41] otel_0.3.0                  readxl_1.6.0               
#> [43] cachem_1.1.0                stringr_1.6.0              
#> [45] splines_4.6.2               gDRimport_1.13.6           
#> [47] assertthat_0.2.1            parallel_4.6.2             
#> [49] formatR_1.14                BiocManager_1.30.28        
#> [51] cellranger_1.1.0            XVector_0.55.0             
#> [53] matrixStats_1.6.0           vctrs_0.7.4                
#> [55] Matrix_1.7-6                sandwich_3.1-3             
#> [57] jsonlite_2.1.0              carData_3.0-6              
#> [59] bookdown_0.48               car_3.1-5                  
#> [61] IRanges_2.49.0              S4Vectors_0.53.1           
#> [63] Formula_1.2-6               systemfonts_1.3.6          
#> [65] testthat_3.3.2              jquerylib_0.1.4            
#> [67] rematch_2.0.0               glue_1.8.1                 
#> [69] pkgdown_2.2.1               codetools_0.2-20           
#> [71] stringi_1.8.9               futile.logger_1.4.9        
#> [73] GenomicRanges_1.67.0        tibble_3.3.1               
#> [75] pillar_1.11.1               htmltools_0.5.9            
#> [77] Seqinfo_1.5.0               brio_1.1.5                 
#> [79] R6_2.6.1                    textshaping_1.1.0          
#> [81] evaluate_1.0.5              lattice_0.23-1             
#> [83] Biobase_2.75.1              futile.options_1.0.1       
#> [85] backports_1.5.1             bslib_0.12.0               
#> [87] SparseArray_1.15.0          checkmate_2.3.4            
#> [89] xfun_0.64                   fs_2.1.0                   
#> [91] MatrixGenerics_1.27.0       zoo_1.9-1                  
#> [93] pkgconfig_2.0.3
```
