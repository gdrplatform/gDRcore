# gDR -- data model

Abstract

This vignette comprehensively describes the data model used in the
gDRsuite.

## Introduction

This vignette is dedicated to providing an in-depth exploration of the
underlying data model employed in the gDR suite, with a focus on the
versatile
*[MultiAssayExperiment](https://bioconductor.org/packages/3.25/MultiAssayExperiment)*
object – the cornerstone of the gDR ecosystem. The vignette delves into
the intricacies of the data model, shedding light on how different
components are organized within the
*[MultiAssayExperiment](https://bioconductor.org/packages/3.25/MultiAssayExperiment)*
object. As the basic and essential object in the gDR, the
*[MultiAssayExperiment](https://bioconductor.org/packages/3.25/MultiAssayExperiment)*
encapsulates the diverse dimensions of drug response data, providing a
unified and coherent framework for analysis. Our primary goal is to
equip users with a detailed understanding of the gDRsuite data model and
its utilization within the
*[MultiAssayExperiment](https://bioconductor.org/packages/3.25/MultiAssayExperiment)*
object. Through practical examples and thorough explanations, we aim to
demonstrate how gDRcore’s core functions and pipeline facilitate
efficient analysis, providing valuable insights into drug response
dynamics. More information about the data processing can be found in the
*[gDRcore](https://bioconductor.org/packages/3.25/gDRcore)*.

![gDR data model](data_model.svg)

gDR data model

## General overview of the data model

In the gDR suite, the culmination of drug response data is encapsulated
in the form of a
*[MultiAssayExperiment](https://bioconductor.org/packages/3.25/MultiAssayExperiment)*
object, representing a versatile and cohesive framework for the analysis
of diverse experimental scenarios.

### Supported Experiments:

The experiment types come from the experiment-type registry of
*[gDRutils](https://bioconductor.org/packages/3.25/gDRutils)*: each type
is a record with its name, a short key, the group whose pipeline steps
it runs, the identifier roles that index the rows inside each assay
cell, its assays, its normalizations, its fit profiles and a
description. A `legacy` type only keeps objects created earlier valid.
The table below is read from the registry when the vignette is built, so
it lists the types of the installed `gDRutils`;
[`gDRutils::get_supported_experiments()`](https://gdrplatform.github.io/gDRutils/reference/get_supported_experiments.html)
returns the same names.

    ## Warning: replacing previous import 'S4Arrays::makeNindexFromArrayViewport' by
    ## 'DelayedArray::makeNindexFromArrayViewport' when loading 'SummarizedExperiment'

| Name | Key | Group | Status | Nested roles | Averaged and Metrics assays | Normalizations | Fit profiles | Report | Description |
|:---|:---|:---|:---|:---|:---|:---|:---|:---|:---|
| single-agent | sa | single-agent | live | concentration | Averaged, Metrics | RV, GR | single-agent | TRUE | One drug per treatment; dose-response curve over one concentration series |
| combination | combo | combination | live | concentration, concentration2 | Averaged, Metrics | RV, GR | combination | TRUE | Two drugs per treatment; response over a concentration grid, co-treatment or dose-ratio series |
| co-dilution | cd | single-agent | legacy | concentration | Averaged, Metrics | RV, GR | co-dilution | FALSE | Legacy: keeps old objects and the golden objects valid; becomes the layout codilution inside combination |
| time-course | time-course | time-course | live | concentration, duration | Averaged, Metrics | RV, GR | time-course-standard | FALSE | Live-cell imaging; cell counts over time. The pipeline makes LogFoldChange and, through the same steps as the other types, Normalized, Averaged and Metrics, with RV and GR as rows of normalization_type. Both are computed for the defined time windows (periods; one window, named all, when none is defined) and labelled by the window in the column period; no value per frame is stored. Metrics are fitted on the first profile of fit_profiles (time-course-standard), one curve per normalization_type and period. Duration is the nested time key of RawTreated, Controls and LogFoldChange, whose cells nest the concentration and the duration, the two roles of nested_roles; the cells of Normalized, Averaged and Metrics have no Duration and nest the concentration only, the nested_cols of the first fit profile. RawTreated, Controls and LogFoldChange are the required assays: stored objects hold only those, and validate_SE() validates Normalized, Averaged and Metrics when they are present; they will be required once objects are regenerated. The legacy fit_SE.timecourse(), with its own profiles (time-course, time-course-metrics) and the GrowthRates SE, is not declared here |

A new experiment type is added with
[`gDRutils::register_experiment_type()`](https://gdrplatform.github.io/gDRutils/reference/register_experiment_type.html),
without editing the packages; the section “Bring your own experiment
type” of the custom-fitting vignette shows an example.

### SummarizedExperiment objects:

Each experiment within the
*[MultiAssayExperiment](https://bioconductor.org/packages/3.25/MultiAssayExperiment)*
is represented as a
*[SummarizedExperiment](https://bioconductor.org/packages/3.25/SummarizedExperiment)*
object. This encapsulates the essential components necessary for
comprehensive analysis:

- `assays`: Containing the actual data, assays provide a numerical
  representation of drug responses and associated experimental
  measurements. In gDR, assays are represented by
  *[BumpyMatrix](https://bioconductor.org/packages/3.25/BumpyMatrix)*
  object.

- `rowData`: Encompassing information related to features, rowData
  provides context on the entities being analyzed, such as drugs,
  compounds, or concentrations. In gDR, rowData are represented by
  `DataFrame` object from
  *[S4Vectors](https://bioconductor.org/packages/3.25/S4Vectors)*

- `colData`: Describing the experimental conditions, colData captures
  metadata associated with the cell lines, including tissues, reference
  division time, and any relevant covariates. In gDR, colData are
  represented by `DataFrame` object from
  *[S4Vectors](https://bioconductor.org/packages/3.25/S4Vectors)*

- `metadata`: Offering additional information about the experiment,
  metadata provides a contextual layer to enhance the understanding of
  the experimental setup.

## MultiAssayExperiment object

At its core, the
*[MultiAssayExperiment](https://bioconductor.org/packages/3.25/MultiAssayExperiment)*
object is designed to hold a collection of
*[SummarizedExperiment](https://bioconductor.org/packages/3.25/SummarizedExperiment)*
objects, each representing a distinct experiment type within the gDR
suite. This simplicity ensures a clean and efficient organization of
data, facilitating a user-friendly experience.

To extract specific experiments from the
*[MultiAssayExperiment](https://bioconductor.org/packages/3.25/MultiAssayExperiment)*
object, the `[[` operator can be used For example, to access the data
related to combination experiments, one can use `MAE[["combination"]]`,
where `MAE` represents the
*[MultiAssayExperiment](https://bioconductor.org/packages/3.25/MultiAssayExperiment)*
object.

To gain insights into the available experiments within the
*[MultiAssayExperiment](https://bioconductor.org/packages/3.25/MultiAssayExperiment)*
object, the
[`MultiAssayExperiment::experiments`](https://github.com/waldronlab/MultiAssayExperiment/reference/MultiAssayExperiment-methods.html)
function can be used.

## SummarizedExperiment object

The
*[SummarizedExperiment](https://bioconductor.org/packages/3.25/SummarizedExperiment)*
object emerges as a pivotal structure, integrating drug response data
with essential metadata. This versatile container plays a central role
in the storage of information related to drugs, cell lines, and
experimental conditions, providing a comprehensive foundation for
nuanced analysis within the gDR.

The
*[SummarizedExperiment](https://bioconductor.org/packages/3.25/SummarizedExperiment)*
object in gDR contains four essential components:

### Assays

This section encapsulates the drug response data itself, offering a
numerical representation of experimental measurements. Whether it
involves single-agent studies, combination treatments, or co-dilution
experiments, the assays contain crucial data points for analysis. The
list of available assays for a given gDR experiment can be obtained
using
[`SummarizedExperiment::assayNames`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)
on the
*[SummarizedExperiment](https://bioconductor.org/packages/3.25/SummarizedExperiment)*
object. The extraction of a specific `assay` can be done using
[`SummarizedExperiment::assay`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)
function, i.e. `SummarizedExperiment::assay(se, "Normalized")`, where
`se` is the
*[SummarizedExperiment](https://bioconductor.org/packages/3.25/SummarizedExperiment)*
object, and `Normalized` is the name of the assay within the experiment.

The gDR experiments contain two sets of assays. One set is for
single-agent and co-dilution experiments (five basic assays), and
another set is for combinations experiments (five basic assays plus four
– combination-specific).

List of assays (combination-specific assays were marked with the
asterisk):

1.  RawTreated – stores treated references
2.  Controls – represents untreated, control references
3.  Normalized – represents normalized data to compute RelativeViability
    and GRValues (default gDR normalization types)
4.  Averaged – stores averaged replicates computed by the mean and
    standard deviation
5.  Metrics – contains fitted response curves
6.  excess (\*) – excess data for each pair of concentration values
    (represents Bliss excess, HSA excess, and data smoothing values)
7.  all_iso_points (\*) stores isobologram points
8.  isobolograms (\*) – stores isobologram curves
9.  scores (\*) – scores data for each pair of concentration values (HSA
    score, Bliss Score, and CI (combination index) scores)

All assays are stored as
*[BumpyMatrix](https://bioconductor.org/packages/3.25/BumpyMatrix)*
objects.

Assays represented by numbers 3-9 additionally contain information about
`normalization_type` to distinguish different metrics calculated for
each normalization type (RelativeViability and GRValues by default).

In gDR
*[BumpyMatrix](https://bioconductor.org/packages/3.25/BumpyMatrix)*
objects can be easily transformed into the
*[data.table](https://CRAN.R-project.org/package=data.table)* object
using
[`gDRutils::convert_se_assay_to_dt`](https://gdrplatform.github.io/gDRutils/reference/convert_se_assay_to_dt.html)
function. This function also includes information from the rowData and
colData.

### rowData

`rowData` provides context on the features being analyzed, `rowData` is
dedicated to information about drugs, compounds, or concentrations with
their annotations from the database. Additional perturbations and
replicates might be also stored in the `rowData`.

`rowData` can be extracted from the
*[SummarizedExperiment](https://bioconductor.org/packages/3.25/SummarizedExperiment)*
object using
[`SummarizedExperiment::rowData`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)
function.

### colData

`colData` represents the experimental cell lines. This includes details
about the cell lines and their annotations.

`colData` can be extracted from the
*[SummarizedExperiment](https://bioconductor.org/packages/3.25/SummarizedExperiment)*
object using
[`SummarizedExperiment::colData`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)
function.

### metadata

`metadata` offers an extra layer of information about the experiment
itself, metadata provides context to enhance comprehension. This may
include details about the experimental design, sources of data, or any
other relevant information that aids in the interpretation of results.

`metadata` information can be extracted using
[`S4Vectors::metadata`](https://rdrr.io/pkg/S4Vectors/man/Annotated-class.html)
function. In gDR object the metadata information is stored as a list.

## Session info

    ## R version 4.6.2 (2026-10-29)
    ## Platform: x86_64-pc-linux-gnu
    ## Running under: Ubuntu 26.04.1 LTS
    ## 
    ## Matrix products: default
    ## BLAS:   /usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3 
    ## LAPACK: /usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.32.so;  LAPACK version 3.12.0
    ## 
    ## locale:
    ##  [1] LC_CTYPE=C.UTF-8       LC_NUMERIC=C           LC_TIME=C.UTF-8       
    ##  [4] LC_COLLATE=C.UTF-8     LC_MONETARY=C.UTF-8    LC_MESSAGES=C.UTF-8   
    ##  [7] LC_PAPER=C.UTF-8       LC_NAME=C              LC_ADDRESS=C          
    ## [10] LC_TELEPHONE=C         LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C   
    ## 
    ## time zone: UTC
    ## tzcode source: system (glibc)
    ## 
    ## attached base packages:
    ## [1] stats     graphics  grDevices utils     datasets  methods   base     
    ## 
    ## other attached packages:
    ## [1] BiocStyle_2.43.1
    ## 
    ## loaded via a namespace (and not attached):
    ##  [1] Matrix_1.7-6                jsonlite_2.1.0             
    ##  [3] compiler_4.6.2              BiocManager_1.30.28        
    ##  [5] SummarizedExperiment_1.45.0 Biobase_2.75.1             
    ##  [7] GenomicRanges_1.67.0        jquerylib_0.1.4            
    ##  [9] systemfonts_1.3.6           IRanges_2.49.0             
    ## [11] Seqinfo_1.5.0               textshaping_1.1.0          
    ## [13] yaml_2.3.12                 fastmap_1.2.0              
    ## [15] lattice_0.23-1              XVector_0.55.0             
    ## [17] R6_2.6.1                    S4Arrays_1.15.5            
    ## [19] generics_0.1.4              knitr_1.52                 
    ## [21] backports_1.5.1             gDRutils_1.13.40           
    ## [23] BiocGenerics_0.61.1         checkmate_2.3.4            
    ## [25] DelayedArray_0.41.0         bookdown_0.48              
    ## [27] desc_1.4.3                  MatrixGenerics_1.27.0      
    ## [29] bslib_0.12.0                rlang_1.3.0                
    ## [31] cachem_1.1.0                xfun_0.64                  
    ## [33] fs_2.1.0                    sass_0.5.0                 
    ## [35] otel_0.3.0                  SparseArray_1.15.0         
    ## [37] cli_3.6.6                   pkgdown_2.2.1              
    ## [39] digest_0.6.39               grid_4.6.2                 
    ## [41] lifecycle_1.0.5             S4Vectors_0.53.1           
    ## [43] data.table_1.18.6.1         evaluate_1.0.5             
    ## [45] ragg_1.6.0                  abind_1.4-8                
    ## [47] stats4_4.6.2                rmarkdown_2.33             
    ## [49] matrixStats_1.6.0           tools_4.6.2                
    ## [51] htmltools_0.5.9
