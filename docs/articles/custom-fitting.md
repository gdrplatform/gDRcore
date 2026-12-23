# Custom fitting with apply_fit()

``` r
library(gDRcore)
library(gDRtestData)
library(gDRutils)
library(SummarizedExperiment)
library(BumpyMatrix)
library(data.table)
```

## Overview

The standard gDR pipeline fits dose-response curves using a fixed
3-parameter Hill (log-logistic) model
([`fit_SE()`](https://gdrplatform.github.io/gDRcore/reference/runDrugResponseProcessingPipelineFxns.md)):
the Hill slope, the lower asymptote and the half-maximal concentration
are fitted, and the upper asymptote `x_0` is fixed at 1. Sometimes you
need something different: an alternative curve model, custom synergy
metrics, Bayesian estimates, or bespoke pharmacology metrics for your
assay.

[`apply_fit()`](https://gdrplatform.github.io/gDRutils/reference/apply_fit.html)
and
[`apply_fits()`](https://gdrplatform.github.io/gDRutils/reference/apply_fits.html)
let you plug **any R function** into the gDR SE/MAE pipeline without
touching the pipeline internals.

These functions, the fit profile registry and
[`fit_drug_response_metrics()`](https://gdrplatform.github.io/gDRutils/reference/fit_drug_response_metrics.html)
now live in **gDRutils**, next to the curve-fitting maths they are built
on. gDRcore re-exports them for one release cycle, so the code below
keeps working as written; call them as
[`gDRutils::apply_fit()`](https://gdrplatform.github.io/gDRutils/reference/apply_fit.html)
in new code.

Key properties:

- Works with **single-agent**, **combination**, **time-course** and the
  legacy **co-dilution** data: `data_type` names one of the fit profiles
  listed by
  [`get_fit_profiles()`](https://gdrplatform.github.io/gDRutils/reference/get_fit_profiles.html).
- Each fit function writes to its **own named assay** — no risk of
  overwriting native gDR assays (`"Metrics"`, `"scores"`, `"excess"`,
  …).
- Results are **idempotent**: calling twice with the same `fit_source`
  overwrites rather than duplicates.
- [`apply_fits()`](https://gdrplatform.github.io/gDRutils/reference/apply_fits.html)
  applies N fit functions in a **single** BumpyMatrix traversal —
  efficient when you have several metrics to compute on the same data.

------------------------------------------------------------------------

## Data setup

We use a small synthetic single-agent SE from `gDRtestData`.

``` r
mae <- gDRutils::get_synthetic_data("finalMAE_small.qs2")
sa_se <- mae[["single-agent"]]
sa_se
#> class: SummarizedExperiment 
#> dim: 10 10 
#> metadata(6): identifiers experiment_metadata ... fit_parameters
#>   .internal
#> assays(5): RawTreated Controls Normalized Averaged Metrics
#> rownames(10): G00002_drug_002_moa_A_72 G00003_drug_003_moa_A_72 ...
#>   G00010_drug_010_moa_A_72 G00011_drug_011_moa_B_72
#> rowData names(4): Gnumber DrugName drug_moa Duration
#> colnames(10): CL00011_cellline_BA_tissue_x_26
#>   CL00012_cellline_CA_tissue_x_30 ... CL00019_cellline_JB_tissue_z_58
#>   CL00020_cellline_KB_tissue_z_62
#> colData names(4): clid CellLineName Tissue ReferenceDivisionTime
```

The `Averaged` assay is the input to custom fit functions. Each cell of
the BumpyMatrix contains one data.table per (drug × cell line) pair:

``` r
avg_cell <- BumpyMatrix::unsplitAsDataFrame(
  assay(sa_se, "Averaged"),
  row.field = "row", column.field = "column"
)
head(avg_cell[avg_cell$row == avg_cell$row[1] &
              avg_cell$column == avg_cell$column[1], ])
#> DataFrame with 6 rows and 6 columns
#>                      row                 column normalization_type
#>              <character>            <character>           <factor>
#> 1 G00002_drug_002_moa_.. CL00011_cellline_BA_..                 RV
#> 2 G00002_drug_002_moa_.. CL00011_cellline_BA_..                 GR
#> 3 G00002_drug_002_moa_.. CL00011_cellline_BA_..                 RV
#> 4 G00002_drug_002_moa_.. CL00011_cellline_BA_..                 GR
#> 5 G00002_drug_002_moa_.. CL00011_cellline_BA_..                 RV
#> 6 G00002_drug_002_moa_.. CL00011_cellline_BA_..                 GR
#>   Concentration         x      x_std
#>       <numeric> <numeric>  <numeric>
#> 1    0.00100000  0.924967 0.01066130
#> 2    0.00100000  0.944433 0.00805874
#> 3    0.00316228  0.739100 0.01484621
#> 4    0.00316228  0.793100 0.01302152
#> 5    0.01000000  0.435933 0.03071503
#> 6    0.01000000  0.481333 0.03811841
```

Each cell has four columns:

| Column | Description |
|----|----|
| `normalization_type` | `"GR"` or `"RV"` |
| `Concentration` | drug concentration (µM) |
| `x` | averaged normalized response (GR value or relative viability) |
| `x_std` | standard deviation across replicates |

------------------------------------------------------------------------

## The fit_fn contract

A fit function must satisfy this interface:

    fit_fn(avg_dt) -> named list (or single-row data.frame / data.table)

`avg_dt` is a **data.table** containing the rows for **one** combination
of slicing column values (by default: one `normalization_type`) for one
(drug × cell line) cell.

The returned named list becomes one row in the output assay. Column
names are the names of the list elements. `fit_source` is stamped
automatically by the generic layer — do not include it in the return
value.

### Minimal example

``` r
# The simplest possible fit_fn: compute mean and SD of the response
summary_fn <- function(avg_dt) {
  list(
    x_mean = mean(avg_dt$x, na.rm = TRUE),
    x_sd = sd(avg_dt$x, na.rm = TRUE),
    n = NROW(avg_dt)
  )
}
```

------------------------------------------------------------------------

## Single-agent: apply_fit()

Apply the summary function to every (drug × cell line ×
normalization_type) triplet and write results to a custom assay named
`"custom_summary"`.

``` r
sa_out <- apply_fit(
  sa_se,
  fit_fn = summary_fn,
  data_type = "single-agent",
  output_assay = "custom_summary",
  fit_source = "demo"
)
assayNames(sa_out)
#> [1] "RawTreated"     "Controls"       "Normalized"     "Averaged"      
#> [5] "Metrics"        "custom_summary"
```

``` r
summary_df <- BumpyMatrix::unsplitAsDataFrame(
  assay(sa_out, "custom_summary"),
  row.field = "row", column.field = "column"
)
head(summary_df)
#> DataFrame with 6 rows and 8 columns
#>                      row                 column    x_mean      x_sd         n
#>              <character>            <character> <numeric> <numeric> <integer>
#> 1 G00002_drug_002_moa_.. CL00011_cellline_BA_..  0.491452  0.221336         9
#> 2 G00002_drug_002_moa_.. CL00011_cellline_BA_..  0.466411  0.214770         9
#> 3 G00003_drug_003_moa_.. CL00011_cellline_BA_..  0.417704  0.273562         9
#> 4 G00003_drug_003_moa_.. CL00011_cellline_BA_..  0.419170  0.256418         9
#> 5 G00004_drug_004_moa_.. CL00011_cellline_BA_..  0.843222  0.107986         9
#> 6 G00004_drug_004_moa_.. CL00011_cellline_BA_..  0.803893  0.133827         9
#>    fit_source normalization_type       fit_id
#>   <character>        <character>  <character>
#> 1        demo                 GR 00de294b0d0d
#> 2        demo                 RV 00de294b0d0d
#> 3        demo                 GR 00de294b0d0d
#> 4        demo                 RV 00de294b0d0d
#> 5        demo                 GR 00de294b0d0d
#> 6        demo                 RV 00de294b0d0d
```

One row per (drug × cell line × normalization_type) triplet. The native
`"Metrics"` assay is untouched — because we chose a custom assay name.

### Writing to the Metrics assay

You can also write directly to `"Metrics"` — for example when replacing
the standard gDR Hill fit with your own model:

``` r
# SE straight from the pipeline — already has a native "Metrics" assay
# (fit_source = "gDR")
"Metrics" %in% assayNames(sa_se)
#> [1] TRUE

# Apply a custom fit to the same assay, coexisting alongside gDR rows
custom_hill <- apply_fit(
  sa_se,
  fit_fn = fit_drug_response_metrics,
  data_type = "single-agent",
  output_assay = "Metrics",
  fit_source = "custom_hill"   # distinct key keeps native "gDR" rows intact
)

metrics_df <- BumpyMatrix::unsplitAsDataFrame(
  assay(custom_hill, "Metrics"),
  row.field = "row", column.field = "column"
)
unique(metrics_df$fit_source)   # both "gDR" and "custom_hill"
#> [1] "gDR"         "custom_hill"
```

With `merge = "merge"` (default) the upsert key is
`fit_source + normalization_type`, so native rows (`fit_source = "gDR"`)
are preserved. `merge = "replace"` drops the rows of the other fit
sources but keeps the native rows too; only the gDR pipeline
(`fit_source = "gDR"`, `native = TRUE`) replaces them.

### Idempotent merge

Calling again with the same `fit_source` **replaces** those rows rather
than appending:

``` r
n_before <- NROW(BumpyMatrix::unsplitAsDataFrame(
  assay(sa_out, "custom_summary"),
  row.field = "row", column.field = "column"
))

# Call again — same fit_source, same data
sa_out2 <- apply_fit(
  sa_out,
  fit_fn = summary_fn,
  data_type = "single-agent",
  output_assay = "custom_summary",
  fit_source = "demo"
)
n_after <- NROW(BumpyMatrix::unsplitAsDataFrame(
  assay(sa_out2, "custom_summary"),
  row.field = "row", column.field = "column"
))

stopifnot(n_before == n_after)   # no duplicate rows
message("Row count before: ", n_before, " — after: ", n_after, " (no change)")
```

### Coexisting fit sources

Different `fit_source` values live **side by side** in the same assay:

``` r
extra_fn <- function(avg_dt) list(x_max = max(avg_dt$x, na.rm = TRUE))

sa_two <- sa_out |>
  apply_fit(extra_fn, "single-agent",
                   output_assay = "custom_summary",
                   fit_source = "extremes")

sources <- unique(BumpyMatrix::unsplitAsDataFrame(
  assay(sa_two, "custom_summary"),
  row.field = "row", column.field = "column"
)$fit_source)
message("fit_source values in assay: ", paste(sources, collapse = ", "))
```

------------------------------------------------------------------------

## Reference Hill fit: fit_drug_response_metrics()

[`fit_drug_response_metrics()`](https://gdrplatform.github.io/gDRutils/reference/fit_drug_response_metrics.html)
is a reference single-agent fit function that is the standard
[`fit_SE()`](https://gdrplatform.github.io/gDRcore/reference/runDrugResponseProcessingPipelineFxns.md)
fit.

| Property | Value |
|----|----|
| Model | 3-parameter log-logistic ([`drc::LL.3u`](https://rdrr.io/pkg/drc/man/LL.3.html), `x_0` fixed at 1) |
| Equivalent to | [`fit_SE()`](https://gdrplatform.github.io/gDRcore/reference/runDrugResponseProcessingPipelineFxns.md) |
| `x_mean` | Predicted from the fitted curve |
| `fit_type` value | `"DRC3pHillFitModelFixS0"` or `"DRCConstantFitResult"` |
| Output columns | Full `Metrics` assay schema including `p_value`, `rss`, `x_AOC_range`, `x_max`, `x_sd_avg` |

### Numerical equivalence with fit_SE()

[`fit_drug_response_metrics()`](https://gdrplatform.github.io/gDRutils/reference/fit_drug_response_metrics.html)
is **numerically identical** to
[`fit_SE()`](https://gdrplatform.github.io/gDRcore/reference/runDrugResponseProcessingPipelineFxns.md).
The fit is deterministic —
[`drc::drm`](https://rdrr.io/pkg/drc/man/drm.html) does not use random
number generation, so [`set.seed()`](https://rdrr.io/r/base/Random.html)
has no effect. Differences between the two are purely algorithmic:

- Same [`drc::LL.3u`](https://rdrr.io/pkg/drc/man/LL.3.html) model,
  `x_0 = 1`, identical priors and concentration bounds
- Same `x_mean`: predicted from the fitted curve over the observed
  concentration range
- Same `pcutoff = 0.05` fallback: when the F-test gives
  `p_value ≥ pcutoff`, the result is replaced by a flat
  `DRCConstantFitResult`
- Same `n_point_cutoff = 4`: fewer unique concentrations → constant fit
  without attempting the sigmoidal model
- All output columns present in the native `"Metrics"` assay

These parameters can be overridden if your data requires it:

``` r
# Loosen the significance threshold or force the sigmoidal fit
fit_drug_response_metrics(avg_dt, pcutoff = 0.1)
fit_drug_response_metrics(avg_dt, force_fit = TRUE)
# Different range for x_AOC_range computation
fit_drug_response_metrics(avg_dt, range_conc = c(1e-3, 10))
```

``` r
hill_out <- apply_fit(
  sa_se,
  fit_fn = fit_drug_response_metrics,
  data_type = "single-agent",
  output_assay = "custom_hill",
  fit_source = "hill_ref"
)

hill_df <- BumpyMatrix::unsplitAsDataFrame(
  assay(hill_out, "custom_hill"),
  row.field = "row", column.field = "column"
)
head(hill_df[, c("row", "column", "normalization_type",
                  "ec50", "xc50", "h", "r2", "fit_type")])
#> DataFrame with 6 rows and 8 columns
#>                      row                 column normalization_type       ec50
#>              <character>            <character>        <character>  <numeric>
#> 1 G00002_drug_002_moa_.. CL00011_cellline_BA_..                 GR 0.00451256
#> 2 G00002_drug_002_moa_.. CL00011_cellline_BA_..                 RV 0.00379589
#> 3 G00003_drug_003_moa_.. CL00011_cellline_BA_..                 GR 0.00471408
#> 4 G00003_drug_003_moa_.. CL00011_cellline_BA_..                 RV 0.00396299
#> 5 G00004_drug_004_moa_.. CL00011_cellline_BA_..                 GR 0.01715280
#> 6 G00004_drug_004_moa_.. CL00011_cellline_BA_..                 RV 0.01654638
#>         xc50         h        r2               fit_type
#>    <numeric> <numeric> <numeric>            <character>
#> 1 0.00895622   1.91190  0.988441 DRC3pHillFitModelFixS0
#> 2 0.00725317   1.82703  0.992470 DRC3pHillFitModelFixS0
#> 3 0.00659147   2.27009  0.990529 DRC3pHillFitModelFixS0
#> 4 0.00565558   2.34960  0.995851 DRC3pHillFitModelFixS0
#> 5        Inf   3.14371  0.991428 DRC3pHillFitModelFixS0
#> 6        Inf   3.15994  0.991887 DRC3pHillFitModelFixS0
```

`ec50` is the raw model parameter: the concentration at which the fitted
curve is halfway between its asymptotes `x_0` and `x_inf`. `xc50` is the
concentration at which the fitted curve reaches a response of 0.5 (50%
viability for RV, the GR50 for GR), as reported in the native
`"Metrics"` assay. It is set to `Inf` when it lies above
`capping_fold × max(Concentration)` and to `-Inf` when it lies below the
lowest non-zero concentration divided by `capping_fold` (see
[`gDRutils::cap_xc50()`](https://gdrplatform.github.io/gDRutils/reference/cap_xc50.html)).

### Changing the optimiser: solvers

[`fit_drug_response_metrics()`](https://gdrplatform.github.io/gDRutils/reference/fit_drug_response_metrics.html)
is the one Hill fit in gDR: single-agent, co-dilution and the
single-agent fits inside a combination all go through it. What finds the
curve’s parameters is its `solver` argument,
[`gDRutils::solver_drc()`](https://gdrplatform.github.io/gDRutils/reference/solver_drc.html)
by default ([`drc::drm`](https://rdrr.io/pkg/drc/man/drm.html),
`L-BFGS-B` within the model bounds). A solver is any function of
`(conc, x, model, control)` that returns the Hill parameters, the
residual sum of squares and whether it converged, so another optimiser
plugs in without rewriting the fit, and everything around it (capping,
the constant-fit test, the metrics) stays the same.

``` r
names(gDRutils::get_solvers())
# one curve
fit_drug_response_metrics(avg_dt, solver = my_solver)
# the whole pipeline: single-agent fits and the combination fits
runDrugResponseProcessingPipeline(x, fit_args = list(solver = my_solver))
```

The solver is recorded in the provenance like any other fit argument, so
[`refit_from_provenance()`](https://gdrplatform.github.io/gDRutils/reference/refit_from_provenance.html)
re-runs the same optimiser.

------------------------------------------------------------------------

## summary_fn: cell-level aggregation

An optional `summary_fn` is called **once per (drug × cell line) cell**
on all rows produced by `fit_fn` for that cell (one row per
normalization type). It is the right place for metrics that aggregate
across normalization types — for example, whether the result is
synergistic across both GR and RV.

``` r
# Aggregate: mean xc50 and flag whether both norm types fitted successfully
hill_summary_fn <- function(fit_dt) {
  list(
    mean_xc50 = mean(fit_dt$xc50, na.rm = TRUE),
    mean_r2 = mean(fit_dt$r2, na.rm = TRUE),
    all_converged = all(fit_dt$fit_type == "DRC3pHillFitModelFixS0", na.rm = TRUE)
  )
}

hill_with_summary <- apply_fit(
  sa_se,
  fit_fn = fit_drug_response_metrics,
  data_type = "single-agent",
  output_assay = "custom_hill",
  summary_fn = hill_summary_fn,
  summary_assay = "custom_hill_summary",
  fit_source = "hill_ref"
)
assayNames(hill_with_summary)
#> [1] "RawTreated"          "Controls"            "Normalized"         
#> [4] "Averaged"            "Metrics"             "custom_hill"        
#> [7] "custom_hill_summary"
```

``` r
sumdf <- BumpyMatrix::unsplitAsDataFrame(
  assay(hill_with_summary, "custom_hill_summary"),
  row.field = "row", column.field = "column"
)
head(sumdf[, c("row", "column", "mean_xc50", "mean_r2", "all_converged")])
#> DataFrame with 6 rows and 5 columns
#>                      row                 column  mean_xc50   mean_r2
#>              <character>            <character>  <numeric> <numeric>
#> 1 G00002_drug_002_moa_.. CL00011_cellline_BA_.. 0.00810470  0.990455
#> 2 G00003_drug_003_moa_.. CL00011_cellline_BA_.. 0.00612352  0.993190
#> 3 G00004_drug_004_moa_.. CL00011_cellline_BA_..        Inf  0.991658
#> 4 G00005_drug_005_moa_.. CL00011_cellline_BA_..        Inf  0.977308
#> 5 G00006_drug_006_moa_.. CL00011_cellline_BA_..        Inf  0.997368
#> 6 G00007_drug_007_moa_.. CL00011_cellline_BA_..        Inf  0.850211
#>   all_converged
#>       <logical>
#> 1          TRUE
#> 2          TRUE
#> 3          TRUE
#> 4          TRUE
#> 5          TRUE
#> 6          TRUE
```

One row per (drug × cell line) — regardless of how many normalization
types were fitted.

------------------------------------------------------------------------

## Combination data: synergy scores

### What fit_SE.combinations() does internally

Before describing the new extension API, it helps to understand what the
standard
[`fit_SE.combinations()`](https://gdrplatform.github.io/gDRcore/reference/fit_SE.combinations.md)
function does. It is a single loop over each (drug-combo × cell-line)
pair that executes **five sequential steps**, each writing to a separate
assay:

| Step | Key functions | Output assay | Description |
|----|----|----|----|
| 1 | `fit_combo_cotreatments()`, `fit_combo_codilutions()` | `Metrics` | Fit SA dose-response curves at each co-treatment concentration; produces `ec50`, `h`, `x_inf`, `x_0` per SA series |
| 2 | [`map_ids_to_fits()`](https://gdrplatform.github.io/gDRcore/reference/map_ids_to_fits.md) | *(internal)* | Predict **smooth** single-agent responses at every combo concentration using the SA fits from step 1; average col/row/codilution predictions; on the single-agent arms only the fit along the arm is used |
| 3 | [`calculate_HSA()`](https://gdrplatform.github.io/gDRcore/reference/calculate_matrix_metric.md), [`calculate_Bliss()`](https://gdrplatform.github.io/gDRcore/reference/calculate_matrix_metric.md), [`calculate_excess()`](https://gdrplatform.github.io/gDRcore/reference/calculate_excess.md) | `excess` | Compute expected response (HSA = min of SAs; Bliss = product/GR formula); compute per-point excess = expected − observed |
| 4 | `calculate_Loewe()` | `isobolograms`, `all_iso_points` | Compute combination index (CI, column `CI_100x`) via isobologram analysis; CI \< 1 = synergy |
| 5 | [`calculate_score()`](https://gdrplatform.github.io/gDRcore/reference/calculate_score.md) | `scores` | Reduce per-point excess to a scalar: mean of top-10-percentile values → `bliss_score`, `hsa_score`; `CIScore_50`, `CIScore_80` are the CI of the isobolograms from step 4 at response levels 0.5 and 0.2 |

**The key insight:** step 2 (smooth) depends on step 1 (SA fits), and
steps 3–5 all depend on step 2. The boundaries between steps are clean,
which means they can be extracted as independent public functions.

**All five steps are now available as independent public functions:**

| Step | Public function | Output assay |
|----|----|----|
| 1+2 | [`apply_combo_sa_fits()`](https://gdrplatform.github.io/gDRcore/reference/apply_combo_sa_fits.md) | `Metrics` |
| 3 | [`apply_combo_excess()`](https://gdrplatform.github.io/gDRcore/reference/apply_combo_excess.md) | `excess` |
| 4 | [`apply_combo_isobolograms()`](https://gdrplatform.github.io/gDRcore/reference/apply_combo_isobolograms.md) | `isobolograms`, `all_iso_points` |
| 5 | [`apply_combo_scores()`](https://gdrplatform.github.io/gDRcore/reference/apply_combo_scores.md) | `scores` |

[`fit_SE.combinations()`](https://gdrplatform.github.io/gDRcore/reference/fit_SE.combinations.md)
is now a thin wrapper that calls these four functions in sequence. You
can run any subset, swap out a step, or pass a pre-computed assay from a
previous step to the next one.

#### Running all steps individually

``` r
# Start from an Averaged-only SE
combo_mae <- gDRutils::get_synthetic_data("finalMAE_combo_matrix_small")
combo_name <- gDRutils::get_supported_experiments("combo")
se <- combo_mae[[combo_name]]
SummarizedExperiment::assays(se) <- SummarizedExperiment::assays(se)["Averaged"]

# Step 1+2: SA fits → Metrics
se <- apply_combo_sa_fits(se)
# Step 3: smooth → excess
se <- apply_combo_excess(se)
# Step 4: Loewe CI → isobolograms
se <- apply_combo_isobolograms(se)
# Step 5: scores
se <- apply_combo_scores(se, excess_assay = "excess")
assayNames(se)
#> [1] "Averaged"       "Metrics"        "excess"         "isobolograms"  
#> [5] "all_iso_points" "scores"
```

This produces identical results to
[`fit_SE.combinations()`](https://gdrplatform.github.io/gDRcore/reference/fit_SE.combinations.md).

#### Skipping a step

If you only need SA fits and scores (skipping isobolograms):

``` r
se2 <- combo_mae[[combo_name]]
SummarizedExperiment::assays(se2) <- SummarizedExperiment::assays(se2)["Averaged"]

se2 <- apply_combo_sa_fits(se2)
se2 <- apply_combo_excess(se2)
se2 <- apply_combo_scores(se2, excess_assay = "excess")
assayNames(se2)  # no "isobolograms" or "all_iso_points"
#> [1] "Averaged" "Metrics"  "excess"   "scores"
```

Without isobolograms, `CIScore_50` and `CIScore_80` in the `scores`
assay are `NA`.

------------------------------------------------------------------------

### Two approaches for combination scoring in the new API

Two approaches are available, depending on whether you have SA fits or
only raw averaged data.

### Approach 1: apply_combo_scores() — replicate fit_SE.combinations exactly

[`apply_combo_scores()`](https://gdrplatform.github.io/gDRcore/reference/apply_combo_scores.md)
is a high-level function that reproduces the Bliss and HSA scoring logic
of
[`fit_SE.combinations()`](https://gdrplatform.github.io/gDRcore/reference/fit_SE.combinations.md)
exactly, using fitted SA curves from the `Metrics` assay to generate
smooth single-agent predictions.

| Property | Value |
|----|----|
| Requires | `Averaged` + `Metrics` assay (with `dilution_drug`, `ec50`, `h`, …) |
| Equivalent to | [`fit_SE.combinations()`](https://gdrplatform.github.io/gDRcore/reference/fit_SE.combinations.md) Bliss and HSA scores |
| Accuracy | cor \> 0.998 with `fit_SE.combinations` on real data |
| Use when | Replacing or extending `fit_SE.combinations` for standard data |

``` r
# Use the small synthetic combo dataset which has both Averaged and Metrics
combo_mae <- gDRutils::get_synthetic_data("finalMAE_combo_matrix_small")
combo_name <- gDRutils::get_supported_experiments("combo")
combo_se_full <- combo_mae[[combo_name]]

# combo_se_full already has Metrics from fit_SE.combinations
combo_scored <- apply_combo_scores(combo_se_full)
assayNames(combo_scored)
#> [1] "RawTreated"     "Controls"       "Normalized"     "Averaged"      
#> [5] "Metrics"        "excess"         "isobolograms"   "all_iso_points"
#> [9] "scores"
```

``` r
scores_df <- BumpyMatrix::unsplitAsDataFrame(
  assay(combo_scored, "scores"),
  row.field = "row", column.field = "column"
)
scores_df[, c("row", "column", "normalization_type", "bliss_score", "hsa_score")]
#> DataFrame with 24 rows and 5 columns
#>                        row                 column normalization_type
#>                <character>            <character>        <character>
#> 1   G00004_drug_004_moa_.. CL00016_cellline_GB_..                 RV
#> 2   G00004_drug_004_moa_.. CL00016_cellline_GB_..                 GR
#> 3   G00004_drug_004_moa_.. CL00016_cellline_GB_..                 RV
#> 4   G00004_drug_004_moa_.. CL00016_cellline_GB_..                 GR
#> 5   G00005_drug_005_moa_.. CL00016_cellline_GB_..                 RV
#> ...                    ...                    ...                ...
#> 20  G00005_drug_005_moa_.. CL00017_cellline_HB_..                 GR
#> 21  G00006_drug_006_moa_.. CL00017_cellline_HB_..                 RV
#> 22  G00006_drug_006_moa_.. CL00017_cellline_HB_..                 GR
#> 23  G00006_drug_006_moa_.. CL00017_cellline_HB_..                 RV
#> 24  G00006_drug_006_moa_.. CL00017_cellline_HB_..                 GR
#>      bliss_score hsa_score
#>        <numeric> <numeric>
#> 1   0.0000469716  0.116998
#> 2   0.1413947493  0.220456
#> 3   0.0001400437  0.070816
#> 4   0.1580962320  0.181277
#> 5   0.0000838109  0.103779
#> ...          ...       ...
#> 20  0.2364577231  0.241234
#> 21  0.0000370882  0.171868
#> 22  0.3292018804  0.340173
#> 23  0.0000362476  0.206407
#> 24  0.4231324920  0.428746
```

`bliss_score > 0` and `hsa_score > 0` indicate synergy.

### Approach 2: bliss_fit_fn / hss_fit_fn — simplified, no SA fits needed

[`bliss_fit_fn()`](https://gdrplatform.github.io/gDRcore/reference/bliss_fit_fn.md)
and
[`hss_fit_fn()`](https://gdrplatform.github.io/gDRcore/reference/hss_fit_fn.md)
are lower-level fit functions for
[`apply_fit()`](https://gdrplatform.github.io/gDRutils/reference/apply_fit.html)
that compute synergy scores directly from the raw Averaged data, without
requiring prior SA curve fits.

| Property    | Value                                                       |
|-------------|-------------------------------------------------------------|
| Requires    | `Averaged` assay only                                       |
| SA response | Raw single-agent edge points (no curve smoothing)           |
| Use when    | Prototyping, custom models, or when SA fits are unavailable |

``` r
# Build a minimal synthetic combination SE (Averaged only, no Metrics needed)
combo_dt <- data.table::CJ(
  row = c("DrugA", "DrugB"),
  column = "CellLine1",
  normalization_type = c("GR", "RV"),
  Concentration = c(0, 0.1, 1.0),
  Concentration_2 = c(0, 0.1, 1.0)
)
set.seed(42L)
combo_dt[, x := pmax(0.05,
  1 - 0.3 * Concentration / (Concentration + 0.5) -
      0.2 * Concentration_2 / (Concentration_2 + 0.5) +
      rnorm(.N, 0, 0.03))]

data_cols <- setdiff(names(combo_dt), c("row", "column"))
combo_bumpy <- BumpyMatrix::splitAsBumpyMatrix(
  combo_dt[, data_cols, with = FALSE],
  row = combo_dt$row, col = combo_dt$column
)
combo_se <- SummarizedExperiment(assays = list(Averaged = combo_bumpy))
```

``` r
bliss_out <- apply_fit(
  combo_se,
  fit_fn = bliss_fit_fn,
  data_type = "combination",
  output_assay = "custom_bliss",
  fit_source = "bliss"
)

bliss_df <- BumpyMatrix::unsplitAsDataFrame(
  assay(bliss_out, "custom_bliss"),
  row.field = "row", column.field = "column"
)
bliss_df[, c("row", "column", "normalization_type",
             "bliss_score", "bliss_excess_mean", "n_combo_points")]
#> DataFrame with 4 rows and 6 columns
#>           row      column normalization_type bliss_score bliss_excess_mean
#>   <character> <character>        <character>   <numeric>         <numeric>
#> 1       DrugA   CellLine1                 GR   0.0404576        0.02194040
#> 2       DrugA   CellLine1                 RV   0.1790833        0.07174050
#> 3       DrugB   CellLine1                 GR   0.1083000        0.02410753
#> 4       DrugB   CellLine1                 RV   0.0473357        0.00199227
#>   n_combo_points
#>        <integer>
#> 1              4
#> 2              4
#> 3              4
#> 4              4
```

``` r
hss_out <- apply_fit(
  combo_se,
  fit_fn = hss_fit_fn,
  data_type = "combination",
  output_assay = "custom_hss",
  fit_source = "hss"
)

hss_df <- BumpyMatrix::unsplitAsDataFrame(
  assay(hss_out, "custom_hss"),
  row.field = "row", column.field = "column"
)
hss_df[, c("row", "column", "normalization_type",
           "hss_score", "hss_excess_mean")]
#> DataFrame with 4 rows and 5 columns
#>           row      column normalization_type hss_score hss_excess_mean
#>   <character> <character>        <character> <numeric>       <numeric>
#> 1       DrugA   CellLine1                 GR  0.118126       0.0711634
#> 2       DrugA   CellLine1                 RV  0.232106       0.0971858
#> 3       DrugB   CellLine1                 GR  0.197907       0.0726057
#> 4       DrugB   CellLine1                 RV  0.166576       0.0480229
```

### Approach 3: musyc_fit_fn — a fitted synergy model

[`musyc_fit_fn()`](https://gdrplatform.github.io/gDRcore/reference/musyc_fit_fn.md)
fits the MuSyC dose-response surface (Meyer et al. 2019) to the whole
grid and returns its parameters: `alpha12`/`alpha21` measure synergy of
potency, `beta` synergy of efficacy. It keeps the `synergy` defaults,
bounds `E` by the normalization and `C` to the tested dose range, and
keeps the best of several starts. The fit runs in R, with the settings
of the Python `synergy` package.

[`musyc_summary_fn()`](https://gdrplatform.github.io/gDRcore/reference/musyc_summary_fn.md)
collapses the fits of all normalization types into one row per cell.

``` r
musyc_out <- apply_fit(
  combo_se,
  fit_fn = musyc_fit_fn,
  data_type = "combination",
  output_assay = "musyc_params",
  summary_fn = musyc_summary_fn,
  summary_assay = "musyc_summary",
  fit_source = "musyc"
)

musyc_df <- BumpyMatrix::unsplitAsDataFrame(
  assay(musyc_out, "musyc_params"),
  row.field = "row", column.field = "column"
)
musyc_df[, c("row", "column", "normalization_type",
             "alpha12", "alpha21", "beta", "r2")]
#> DataFrame with 4 rows and 7 columns
#>           row      column normalization_type      alpha12              alpha21
#>   <character> <character>        <character>    <numeric>            <numeric>
#> 1       DrugA   CellLine1                 GR 30145.433476 394440123733.4261475
#> 2       DrugA   CellLine1                 RV     3.356148            0.9636621
#> 3       DrugB   CellLine1                 GR     7.246754            0.3385268
#> 4       DrugB   CellLine1                 RV     0.792896            0.0333442
#>        beta        r2
#>   <numeric> <numeric>
#> 1 -0.852232  0.997432
#> 2  1.225538  0.998352
#> 3  1.205367  0.982340
#> 4  1.823369  0.999359
```

------------------------------------------------------------------------

## Efficient multi-fit: apply_fits()

When several fit functions operate on the **same input assay**, use
[`apply_fits()`](https://gdrplatform.github.io/gDRutils/reference/apply_fits.html)
to traverse each BumpyMatrix cell **once** and apply all functions in
that single pass.

``` r
combo_multi <- apply_fits(
  combo_se,
  fit_fns = list(
    custom_bliss = bliss_fit_fn,
    custom_hss = hss_fit_fn
  ),
  data_type = "combination",
  fit_source = "synergy_panel"
)
assayNames(combo_multi)
#> [1] "Averaged"     "custom_bliss" "custom_hss"
```

Both assays are written in one traversal — equivalent to chaining two
[`apply_fit()`](https://gdrplatform.github.io/gDRutils/reference/apply_fit.html)
calls but without the overhead of a second unsplit + iteration.

### Shared pre-computation pattern

When two metrics share an expensive intermediate (e.g. fitted
single-agent curves), a single fit function can return a **named list of
named lists** to populate multiple assays from one computation:

``` r
# Each top-level name maps to an output assay; inner lists are the rows
bliss_and_hss_combined <- function(dt) {
  # Expensive step done ONCE per cell
  sa1 <- dt[dt$Concentration_2 == 0 & dt$Concentration > 0, ]
  sa2 <- dt[dt$Concentration == 0   & dt$Concentration_2 > 0, ]

  list(
    custom_bliss = list(bliss_score = mean(sa1$x) - mean(sa2$x)), # simplified
    custom_hss = list(hss_score = min(c(sa1$x, sa2$x)))
  )
}

apply_fits(
  combo_se,
  fit_fns = list(custom_bliss = bliss_and_hss_combined,
                    custom_hss = bliss_and_hss_combined),
  data_type = "combination",
  fit_source = "shared"
)
```

------------------------------------------------------------------------

## Chaining with pipe

The functions are pipe-friendly — each call returns the updated SE:

``` r
result_se <- combo_se |>
  apply_fit(bliss_fit_fn, "combination",
                   output_assay = "custom_bliss",
                   fit_source = "bliss") |>
  apply_fit(hss_fit_fn, "combination",
                   output_assay = "custom_hss",
                   fit_source = "hss") |>
  apply_fit(
    function(dt) list(n_obs = NROW(dt)),
    "combination",
    output_assay = "combo_diagnostics",
    fit_source = "qc"
  )

assayNames(result_se)
#> [1] "Averaged"          "custom_bliss"      "custom_hss"       
#> [4] "combo_diagnostics"
```

------------------------------------------------------------------------

## Error handling

By default, a failed cell emits a warning and is skipped
(`on_error = "warn"`). Use `on_error = "stop"` to halt immediately and
propagate the error — useful when debugging a new fit function.

``` r
buggy_fn <- function(dt) {
  if (dt$normalization_type[1] == "GR") stop("GR not supported")
  list(x_rv = mean(dt$x, na.rm = TRUE))
}

se_partial <- withCallingHandlers(
  apply_fit(
    sa_se, buggy_fn, "single-agent",
    output_assay = "rv_only",
    fit_source = "rv_fn",
    on_error = "warn"
  ),
  warning = function(w) {
    message("[caught] ", conditionMessage(w))
    invokeRestart("muffleWarning")
  }
)
# Only RV rows are written; GR cells were skipped with a warning
rv_df <- BumpyMatrix::unsplitAsDataFrame(
  assay(se_partial, "rv_only"),
  row.field = "row", column.field = "column"
)
unique(rv_df$normalization_type)
#> [1] "RV"
```

------------------------------------------------------------------------

## A new assay

[`apply_fit()`](https://gdrplatform.github.io/gDRutils/reference/apply_fit.html)
does not need drugs and cell lines. Any SE whose cells hold a long table
will do, once a fit profile tells
[`apply_fit()`](https://gdrplatform.github.io/gDRutils/reference/apply_fit.html)
how to slice the cells. The example below is a biochemical screen:
compounds × targets, percent activity over a dilution series.

### From a long table to an SE

[`convert_dt_to_se()`](https://gdrplatform.github.io/gDRutils/reference/convert_dt_to_se.html)
puts the row and column identifiers into `rowData` and `colData` and
nests the remaining columns in one BumpyMatrix assay.

``` r
set.seed(1)
ic50 <- c(cmpdA = 0.01, cmpdB = 0.3, cmpdC = 5)
biochem_dt <- CJ(
  compound = names(ic50), target = c("PI3Ka", "PI3Kb"),
  Concentration = 10^seq(-3, 1, length.out = 8), replicate = 1:2
)
biochem_dt[, Activity := 100 / (1 + (Concentration / ic50[compound])^1.2) + rnorm(.N, 0, 3)]
biochem_dt[, assay_type := "IC50"]

# cmpdC was run at three concentrations only
biochem_dt <- biochem_dt[!(compound == "cmpdC" & Concentration < 0.5)]

biochem_se <- convert_dt_to_se(biochem_dt, "compound", "target", "Biochemical")
biochem_se
#> class: SummarizedExperiment 
#> dim: 3 2 
#> metadata(0):
#> assays(1): Biochemical
#> rownames(3): cmpdA cmpdB cmpdC
#> rowData names(1): compound
#> colnames(2): PI3Ka PI3Kb
#> colData names(1): target
```

### A profile and a fit function

The profile names the input assay and the columns that split a cell into
sub-experiments. It lives in the current R session only, so register it
again after a restart.

``` r
register_fit_profile(
  "biochemical",
  slicing_cols = "assay_type",
  input_assay = "Biochemical",
  description = "biochemical activity, % of control"
)

fit_4pl <- function(dt) {
  if (uniqueN(dt$Concentration) < 4) stop("fewer than 4 concentrations")
  m <- stats::nls(
    Activity ~ bottom + (top - bottom) / (1 + 10^((log10(Concentration) - logic50) * h)),
    data = dt,
    start = list(bottom = 0, top = 100, logic50 = median(log10(dt$Concentration)), h = 1),
    algorithm = "port", lower = c(-20, 50, -6, 0.1), upper = c(50, 150, 3, 5)
  )
  cf <- stats::coef(m)
  list(bottom = cf[["bottom"]], top = cf[["top"]], ic50 = 10^cf[["logic50"]], h = cf[["h"]])
}
```

### Fitting and reading the result

``` r
biochem_out <- apply_fit(
  biochem_se, fit_4pl, "biochemical",
  output_assay = "BiochemFits",
  fit_source = "4pl"
)
biochem_fits <- convert_se_assay_to_dt(biochem_out, "BiochemFits")
biochem_fits[, .(compound, target, ic50 = signif(ic50, 2), h = round(h, 2))]
#>    compound target  ic50     h
#>      <char> <char> <num> <num>
#> 1:    cmpdA  PI3Ka 0.010  1.18
#> 2:    cmpdB  PI3Ka 0.310  1.26
#> 3:    cmpdA  PI3Kb 0.011  1.34
#> 4:    cmpdB  PI3Kb 0.280  1.27
```

Both cmpdC fits failed with a warning, so its row is empty; the other
four results are kept, and so is the assay.

------------------------------------------------------------------------

## Bring your own experiment type

A fit profile is enough for
[`apply_fit()`](https://gdrplatform.github.io/gDRutils/reference/apply_fit.html),
as in the previous section. For the rest of gDR the data also need an
experiment type: the validators
([`validate_SE()`](https://gdrplatform.github.io/gDRutils/reference/validate_SE.html),
[`validate_MAE()`](https://gdrplatform.github.io/gDRutils/reference/validate_MAE.html)),
the schema,
[`get_supported_experiments()`](https://gdrplatform.github.io/gDRutils/reference/get_supported_experiments.html)
and the pipeline read the record of the type in the experiment-type
registry of
*[gDRutils](https://bioconductor.org/packages/3.25/gDRutils)*.
[`register_experiment_type()`](https://gdrplatform.github.io/gDRutils/reference/register_experiment_type.html)
adds a record without editing the packages. The record names identifier
roles (`"concentration"`), not column names, and declares the
normalizations of the type; a cell-growth normalization such as RV or GR
makes no sense for an enzyme assay, so the example below declares enzyme
inhibition (`"EI"`). The vignette “gDR – data model” lists the built-in
types.

``` r
set.seed(2)
ei_dt <- CJ(
  compound = names(ic50), target = c("PI3Ka", "PI3Kb"),
  Concentration = 10^seq(-3, 1, length.out = 8)
)
ei_dt[, x := 1 / (1 + (Concentration / ic50[compound])^1.2) + rnorm(.N, 0, 0.02)]
ei_dt[, normalization_type := "EI"]
ei_se <- convert_dt_to_se(ei_dt, "compound", "target", "Averaged")

fit_ic50 <- function(dt) {
  m <- stats::nls(
    x ~ 1 / (1 + 10^((log10(Concentration) - logic50) * h)),
    data = dt,
    start = list(logic50 = -1, h = 1),
    algorithm = "port", lower = c(-6, 0.1), upper = c(3, 5)
  )
  cf <- stats::coef(m)
  list(ic50 = 10^cf[["logic50"]], h = cf[["h"]])
}
```

[`with_experiment_types()`](https://gdrplatform.github.io/gDRutils/reference/local_experiment_types.html)
keeps the registration to one block of code; outside it,
[`register_experiment_type()`](https://gdrplatform.github.io/gDRutils/reference/register_experiment_type.html)
registers the type for the rest of the session. The fit profile of the
type slices the cells by `normalization_type`, and its slicing value is
the id of the normalization.

``` r
with_experiment_types({
  register_fit_profile(
    "enzyme-inhibition",
    slicing_cols = "normalization_type", slicing_values = "EI",
    input_assay = "Averaged"
  )
  register_experiment_type(
    name = "enzyme-inhibition", key = "ei",
    nested_roles = "concentration",
    assays = list(averaged = "Averaged", metrics = "Metrics"),
    fit_profiles = "enzyme-inhibition",
    required_metadata = character(0),
    normalizations = list(
      list(id = "EI", label = "Enzyme inhibition (fraction)",
           direction = "lower_is_stronger", unit = "dimensionless")
    ),
    description = "Compounds x targets, enzyme activity over a dilution series"
  )
  print(get_supported_experiments())

  ei_out <- apply_fit(
    ei_se, fit_ic50, "enzyme-inhibition",
    output_assay = "Metrics", fit_source = "nls"
  )
  validate_SE(ei_out, data_type = "enzyme-inhibition")
  ei_fits <- convert_se_assay_to_dt(ei_out, "Metrics")
  print(ei_fits[, .(compound, target, normalization_type, ic50 = signif(ic50, 2), h = round(h, 2))])
})
#> [1] "single-agent"      "combination"       "co-dilution"      
#> [4] "time-course"       "enzyme-inhibition"
#>    compound target normalization_type  ic50     h
#>      <char> <char>             <char> <num> <num>
#> 1:    cmpdA  PI3Ka                 EI  0.01  1.20
#> 2:    cmpdB  PI3Ka                 EI  0.32  1.26
#> 3:    cmpdC  PI3Ka                 EI  4.80  1.11
#> 4:    cmpdA  PI3Kb                 EI  0.01  1.21
#> 5:    cmpdB  PI3Kb                 EI  0.31  1.16
#> 6:    cmpdC  PI3Kb                 EI  5.00  1.29
get_supported_experiments()
#> [1] "single-agent" "combination"  "co-dilution"  "time-course"
```

`required_metadata = character(0)` leaves out the metadata that
`gDRcore` adds to the objects it builds (`experiment_metadata` and
`Keys`), because this SE is built without it. The registration lives in
the R session: an object of a registered type does not validate in a new
session until the type is registered again.
[`?register_experiment_type`](https://gdrplatform.github.io/gDRutils/reference/register_experiment_type.html)
describes every field of the record.

------------------------------------------------------------------------

## Time-course data: `fit_SE.timecourse()`

Live-cell imaging experiments (e.g. Incucyte) produce per-well cell
counts at multiple time points rather than endpoint readouts. The
standard
[`fit_SE()`](https://gdrplatform.github.io/gDRcore/reference/runDrugResponseProcessingPipelineFxns.md)
pipeline is not appropriate for this layout.
[`fit_SE.timecourse()`](https://gdrplatform.github.io/gDRcore/reference/fit_SE.timecourse.md)
provides a dedicated two-stage pipeline:

| Stage | What it does | Output |
|----|----|----|
| 1 | `lm(LogFoldChange ~ Duration)` per well per time window → mean growth rate (doublings/day) across replicates | `GrowthRates` assay |
| 2 | Logistic Hill fit on `NormalizedGrowthRate ~ log10(Concentration)` per `(Drug, CellLine, period)` | `Metrics` assay |

### Inputs

[`fit_SE.timecourse()`](https://gdrplatform.github.io/gDRcore/reference/fit_SE.timecourse.md)
expects a `SummarizedExperiment` with a `LogFoldChange` assay — the
output of `normalize_SE(se, data_type = "time-course")`:

``` r
# periods: named list of half-open c(start_hour, end_hour) windows,
# i.e. a timepoint is used when start_hour <= Duration < end_hour
periods <- list(
  early = c(0, 48),
  late = c(48, 96)
)

# normalization_map: per-period DMSO reference; must name every period
#   "None"  → keep raw growth rate (doublings/day)
#   "early" → divide by DMSO rate from the "early" period
norm_map <- c(early = "None", late = "early")

se_fit <- fit_SE.timecourse(
  se_tc,                          # SE with LogFoldChange assay
  periods = periods,
  normalization_map = norm_map
)
```

Starting from raw data,
[`runDrugResponseProcessingPipeline()`](https://gdrplatform.github.io/gDRcore/reference/runDrugResponseProcessingPipelineFxns.md)
recognizes time-course plates by repeated readings of a well, starting
at time zero, and returns them as a `"time-course"` experiment. Next to
the `LogFoldChange` assay it holds the `Normalized`, `Averaged` and
`Metrics` assays of the standard steps, with RV and GR as
`normalization_type` and the windows given as `periods` as `period`
(without `periods`, one window `"all"` covers the whole series). The
same object is ready for this call:

``` r
mae <- runDrugResponseProcessingPipeline(merged_dt, periods = periods)  # output of merge_data()
se_fit <- fit_SE.timecourse(mae[["time-course"]],
                            periods = periods,
                            normalization_map = norm_map)
```

### Output structure

The result is a `SummarizedExperiment` where **columns = period names**:

``` r
# One column per period
colnames(se_fit)   # c("early", "late")

# Metrics assay: fitted parameters per (Drug × CellLine × period)
metrics_dt <- gDRutils::convert_se_assay_to_dt(se_fit, "Metrics")
head(metrics_dt[, c("DrugName", "CellLineName", "ec50", "xc50", "r2",
                     "x_inf", "x_0", "N_conc")])
```

Each row is one dose-response curve for a `(Drug, CellLine, period)`
combination, with the same fit columns as
[`fit_SE()`](https://gdrplatform.github.io/gDRcore/reference/runDrugResponseProcessingPipelineFxns.md):
`ec50`, `xc50`, `h`, `r2`, `x_mean`, `x_AOC`, `N_conc`, `fit_type`, etc.

### Custom fitting for time-course data

Both stages are pluggable, so the custom fit interface covers
time-course data the same way it covers single-agent and combination
screens.

Stage 2 takes a `fit_fn` with the usual contract — it receives one
`normalization_type = "NGR"` slice of the `GrowthRates` assay, with
`NormalizedGrowthRate` as the response and `Concentration` as the x
axis:

``` r
auc_fn <- function(dt) {
  list(auc_ngr = mean(dt$NormalizedGrowthRate, na.rm = TRUE))
}

se_fit <- fit_SE.timecourse(
  se_tc,
  periods = periods,
  normalization_map = norm_map,
  fit_fn = auc_fn                 # fit_source defaults to "custom"
)
```

Stage 1 takes a `rate_fn`, which receives the timepoints of a single
well within a single window and returns one growth rate in doublings per
day. Replace it when the default `lm(LogFoldChange ~ Duration)` slope is
not the right estimator — for example for screens with only two usable
timepoints, or when the growth phase has to be selected per well:

``` r
endpoint_rate_fn <- function(dt) {
  ord <- order(dt$Duration)
  24 * diff(range(dt$LogFoldChange[ord])) / diff(range(dt$Duration[ord]))
}

se_fit <- fit_SE.timecourse(
  se_tc,
  periods = periods,
  normalization_map = norm_map,
  rate_fn = endpoint_rate_fn
)
```

The stages can also be run separately, which is the same two-step
workflow as
[`average_SE()`](https://gdrplatform.github.io/gDRcore/reference/runDrugResponseProcessingPipelineFxns.md)
→
[`apply_fit()`](https://gdrplatform.github.io/gDRutils/reference/apply_fit.html)
for single-agent data.
[`compute_growth_rates()`](https://gdrplatform.github.io/gDRcore/reference/compute_growth_rates.md)
returns the growth rate table — one row per
`(CellLine, Drug, Concentration, partner slots, period)`, **controls
included**, with `GrowthRate`, `sd_GrowthRate` and `rate_0` — and
[`growth_rates_to_se()`](https://gdrplatform.github.io/gDRcore/reference/growth_rates_to_se.md)
turns it into the stage 2 input:

``` r
growth_dt <- compute_growth_rates(se_tc, periods, norm_map, rate_fn = endpoint_rate_fn)

se_fit <- apply_fit(
  growth_rates_to_se(growth_dt),
  fit_fn = auc_fn,
  data_type = "time-course-metrics", # profile supplies input_assay = "GrowthRates"
  output_assay = "Metrics",
  merge = "replace",
  fit_source = "custom"
)
```

Note that
[`fit_SE.timecourse()`](https://gdrplatform.github.io/gDRcore/reference/fit_SE.timecourse.md)
keeps the `GrowthRates` assay in its output, so an already-fitted object
can be re-fitted with a different `fit_fn` without recomputing stage 1.
A custom `fit_fn` receives the arguments in `fit_args`, and both stages
are recorded in the provenance of the output (see below).

### Key design notes

- **`normalization_type = "NGR"`** (NormalizedGrowthRate) — distinct
  from `"GR"` (GR value) and `"RV"` (Relative Viability) used in
  single-agent screens. Time-course data has no RV/GR split.
- **Half-open windows `[start, end)`** — contiguous periods partition
  the time-course: the shared boundary belongs to the later window and
  `t = 0` is kept.
- **All partner-drug slots in the row key** — each combination arm at
  each partner concentration gets its own dose-response curve.
- **`untreated_tag` from `gDRutils`** — DMSO detection uses
  `get_env_identifiers("untreated_tag")` rather than hardcoded strings.
- **Two profiles, one
  [`apply_fit()`](https://gdrplatform.github.io/gDRutils/reference/apply_fit.html)
  pass** — `"time-course"` supplies the default input assay of stage 1,
  `"time-course-metrics"` drives the stage 2 slicing. Stage 1 aggregates
  replicates and normalises against control wells that live in *other*
  BumpyMatrix cells, so it cannot be expressed as an
  [`apply_fit()`](https://gdrplatform.github.io/gDRutils/reference/apply_fit.html)
  pass; that is why it is pluggable through `rate_fn` instead. See
  GDR-3506 for the planned multi-stage profile model.

------------------------------------------------------------------------

## Provenance: how each fit was produced

Every call to
[`apply_fit()`](https://gdrplatform.github.io/gDRutils/reference/apply_fit.html)
and
[`apply_fits()`](https://gdrplatform.github.io/gDRutils/reference/apply_fits.html)
stores the recipe of the fit in `metadata(se)$provenance`: the function
that produced it, the arguments it got, and the call settings.
[`fit_SE()`](https://gdrplatform.github.io/gDRcore/reference/runDrugResponseProcessingPipelineFxns.md),
[`fit_SE.combinations()`](https://gdrplatform.github.io/gDRcore/reference/fit_SE.combinations.md)
and
[`fit_SE.timecourse()`](https://gdrplatform.github.io/gDRcore/reference/fit_SE.timecourse.md)
record their fits the same way, so a stored object says which code
produced each result, and the fit can be re-run later.

Pass settings through `fit_args` rather than wrapping the function in a
closure, so they appear in the recipe:

``` r
prov_se <- apply_fit(
  sa_se,
  fit_fn = fit_drug_response_metrics,
  data_type = "single-agent",
  output_assay = "custom_hill",
  fit_source = "hill_loose",
  fit_args = list(pcutoff = 0.1)
)
gDRutils::summarize_fit_provenance(prov_se)
#>          assay fit_source       fit_id
#>         <char>     <char>       <char>
#> 1:     Metrics        gDR 7207b9e81092
#> 2: custom_hill hill_loose 619a8233dc7f
#>                                               fn solver
#>                                           <char> <char>
#> 1:  gDRutils::fit_drug_response_metrics (1.13.4)    drc
#> 2: gDRutils::fit_drug_response_metrics (1.13.40)    drc
#>                                                                                                        fit_args
#>                                                                                                          <char>
#> 1: capping_fold = 5, range_conc = c(0.005, 5), pcutoff = 0.05, n_point_cutoff = 4, force_fit = FALSE, cap = 0.1
#> 2:                                                                                                pcutoff = 0.1
#>                                                                                                          model
#>                                                                                                         <char>
#> 1: 3-parameter log-logistic Hill, upper asymptote fixed at 1 (drc::LL.3u; the solver is recorded with the fit)
#> 2: 3-parameter log-logistic Hill, upper asymptote fixed at 1 (drc::LL.3u; the solver is recorded with the fit)
```

The `fit_source` column of the assay is the key into the recipes:

``` r
recipe <- gDRutils::get_fit_provenance(prov_se, "custom_hill", "hill_loose")
recipe$fn[c("name", "package", "version")]
#> $name
#> [1] "fit_drug_response_metrics"
#> 
#> $package
#> [1] "gDRutils"
#> 
#> $version
#> [1] "1.13.40"
recipe$fn$info$model
#> [1] "3-parameter log-logistic Hill, upper asymptote fixed at 1 (drc::LL.3u; the solver is recorded with the fit)"
recipe$fit_args
#> $pcutoff
#> [1] 0.1
```

A function from an installed package is stored by reference (package,
name, version and a hash of its code). A function written in the session
is stored as source code, together with the values it reads from its
environment.
[`check_reproducibility()`](https://gdrplatform.github.io/gDRutils/reference/check_reproducibility.html)
re-runs each recorded fit and compares the results; it evaluates stored
source code only with `allow_source = TRUE`, since the object may come
from someone else:

``` r
gDRutils::check_reproducibility(prov_se)
#>          assay fit_source       fit_id reproducible n_rows
#>         <char>     <char>       <char>       <lgcl>  <int>
#> 1:     Metrics        gDR 7207b9e81092        FALSE    200
#> 2: custom_hill hill_loose 619a8233dc7f         TRUE    200
#>                                                                                                                                                                         detail
#>                                                                                                                                                                         <char>
#> 1: Column 'ec50': Mean relative difference: 0.0000002314282; gDRutils::fit_drug_response_metrics was recorded with version 1.13.4 but 1.13.40 is installed; results may differ
#> 2:                                                                                                                                                               results match
```

[`set_fit_fn_info()`](https://gdrplatform.github.io/gDRutils/reference/set_fit_fn_info.html)
attaches a short description of what a fit function computes, which is
copied into its recipe:

``` r
summary_fn <- gDRutils::set_fit_fn_info(
  summary_fn,
  model = "mean and SD of the response",
  description = "Mean and standard deviation of the averaged response over all concentrations."
)
```

For combination data each step of
[`fit_SE.combinations()`](https://gdrplatform.github.io/gDRcore/reference/fit_SE.combinations.md)
has a recipe under its assay (`Metrics`, `excess`, `isobolograms`,
`all_iso_points`, `scores`), including the `score_FUN` used for the
scores. For time-course data the growth-rate stage is recorded under
`provenance$steps$growth_rates`, with the `rate_fn`, `periods` and
`normalization_map`, because it cannot be recomputed from the fitted
object.

The recipe holds plain lists, strings and numbers (about 1 KB per fit)
and no timestamp, so fitting the same data with the same code gives an
identical object.

------------------------------------------------------------------------

## Quick reference

### Function signatures

``` r
# Single fit → one output assay
apply_fit(
  se,
  fit_fn,
  data_type = "single-agent", # or "combination", "time-course-metrics"
  slicing_cols = NULL, # NULL → data_type default
  slicing_values = NULL, # NULL → all unique values found
  input_assay = NULL, # NULL → data_type default ("Averaged")
  output_assay, # REQUIRED — your assay name
  summary_fn = NULL, # optional cell-level aggregator
  summary_assay = NULL,
  merge = "merge", # or "replace"
  on_error = "warn", # or "stop"
  fit_source, # REQUIRED — upsert key tag
  fit_args = list() # extra arguments for fit_fn, recorded in the provenance
)

# Multiple fits → one BumpyMatrix pass
apply_fits(
  se,
  fit_fns, # named list: name = output assay, value = fit function
  data_type = "single-agent",
  fit_source,
  ...
)
```

### fit_fn contract

|  |  |
|----|----|
| **Input** | `data.table` — one BumpyMatrix cell, filtered to one `slicing_cols` value |
| **Output** | Named list → one row in `output_assay`; or named list of named lists for multi-assay pattern |
| **fit_source** | Stamped by the generic layer — do **not** include in the return value |
| **slicing columns** | The caller’s value (e.g. `normalization_type`) IS available in the data.table — no need to filter again |

### summary_fn contract

|  |  |
|----|----|
| **Input** | `data.table` — all rows written by `fit_fn` for one (row × column) cell |
| **Output** | Named list → one row in `summary_assay` |
| **When to use** | Aggregated metrics that span normalization types (e.g. “converged in at least one type?”) |

### Reference implementations

#### Single-agent fit functions (for `apply_fit()`)

| Function | Model | Equivalent to | Key output columns |
|----|----|----|----|
| [`fit_drug_response_metrics()`](https://gdrplatform.github.io/gDRutils/reference/fit_drug_response_metrics.html) | 3p LL.3u, `x_0 = 1` | [`fit_SE()`](https://gdrplatform.github.io/gDRcore/reference/runDrugResponseProcessingPipelineFxns.md) | `ec50`, `xc50`, `h`, `r2`, `x_mean`, `x_AOC`, `fit_type = "DRC3pHillFitModelFixS0"` |
| [`fit_drug_response_metrics_4p()`](https://gdrplatform.github.io/gDRutils/reference/fit_drug_response_metrics_4p.html) | 4p LL.4, `x_0` free | — (extended variant) | `ec50`, `xc50`, `h`, `r2`, `x_0`, `x_mean`, `fit_type = "DRC4pHillFitModel"` |

#### Combination scoring

##### Composable step functions

| Function | Step | Output assay | Description |
|----|----|----|----|
| `apply_combo_sa_fits(se)` | 1+2 | `Metrics` | SA curve fits + smooth predictions |
| `apply_combo_excess(se)` | 3 | `excess` | HSA/Bliss excess per combo point |
| `apply_combo_isobolograms(se)` | 4 | `isobolograms`, `all_iso_points` | Loewe CI isobologram |
| `apply_combo_scores(se)` | 5 | `scores` | Bliss/HSA scalar scores |

[`fit_SE.combinations()`](https://gdrplatform.github.io/gDRcore/reference/fit_SE.combinations.md)
is a thin wrapper that calls all four in order.

##### Lower-level scoring functions (for `apply_fit()`)

| Function | Level | Requires | Equivalent to | Key output columns |
|----|----|----|----|----|
| `apply_combo_scores(se)` | SE-level (recommended) | `Averaged` + `Metrics` | [`fit_SE.combinations()`](https://gdrplatform.github.io/gDRcore/reference/fit_SE.combinations.md) Bliss & HSA | `bliss_score`, `hsa_score` |
| [`bliss_fit_fn()`](https://gdrplatform.github.io/gDRcore/reference/bliss_fit_fn.md) | triplet `fit_fn` | `Averaged` only | — (simplified, no SA fits) | `bliss_score`, `bliss_excess_mean`, `n_combo_points` |
| [`hss_fit_fn()`](https://gdrplatform.github.io/gDRcore/reference/hss_fit_fn.md) | triplet `fit_fn` | `Averaged` only | — (simplified, no SA fits) | `hss_score`, `hss_excess_mean`, `n_combo_points` |
| [`musyc_fit_fn()`](https://gdrplatform.github.io/gDRcore/reference/musyc_fit_fn.md) | triplet `fit_fn` | `Averaged` only | — (MuSyC surface fit) | `alpha12`, `alpha21`, `beta`, `r2` |

**When to use which:** - Use
[`apply_combo_scores()`](https://gdrplatform.github.io/gDRcore/reference/apply_combo_scores.md)
when you have a fully fitted SE (after
[`fit_SE.combinations()`](https://gdrplatform.github.io/gDRcore/reference/fit_SE.combinations.md)
or
[`apply_fit_to_se()`](https://gdrplatform.github.io/gDRutils/reference/apply_fit_to_se.html))
and want scores numerically consistent with the standard gDR pipeline. -
Use
[`bliss_fit_fn()`](https://gdrplatform.github.io/gDRcore/reference/bliss_fit_fn.md)
/
[`hss_fit_fn()`](https://gdrplatform.github.io/gDRcore/reference/hss_fit_fn.md)
when prototyping a new scoring approach, when SA fits are unavailable,
or when embedding score computation inside a larger custom `fit_fn`.

------------------------------------------------------------------------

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
#> [1] stats4    stats     graphics  grDevices utils     datasets  methods  
#> [8] base     
#> 
#> other attached packages:
#>  [1] data.table_1.18.6.1         BumpyMatrix_1.23.0         
#>  [3] SummarizedExperiment_1.45.0 Biobase_2.75.1             
#>  [5] GenomicRanges_1.67.0        Seqinfo_1.5.0              
#>  [7] IRanges_2.49.0              S4Vectors_0.53.1           
#>  [9] BiocGenerics_0.61.1         generics_0.1.4             
#> [11] MatrixGenerics_1.27.0       matrixStats_1.6.0          
#> [13] gDRutils_1.13.40            gDRtestData_1.13.5         
#> [15] gDRcore_1.13.42             BiocStyle_2.43.1           
#> 
#> loaded via a namespace (and not attached):
#>  [1] xfun_0.64                   bslib_0.12.0               
#>  [3] lattice_0.23-1              tools_4.6.2                
#>  [5] sandwich_3.1-3              parallel_4.6.2             
#>  [7] drc_4.0-0                   Matrix_1.7-6               
#>  [9] checkmate_2.3.4             RColorBrewer_1.1-3         
#> [11] desc_1.4.3                  RcppParallel_6.2.2         
#> [13] lifecycle_1.0.5             farver_2.1.2               
#> [15] compiler_4.6.2              textshaping_1.1.0          
#> [17] codetools_0.2-20            carData_3.0-6              
#> [19] htmltools_0.5.9             sass_0.5.0                 
#> [21] yaml_2.3.12                 charport_0.3.0             
#> [23] Formula_1.2-6               pkgdown_2.2.1              
#> [25] car_3.1-5                   jquerylib_0.1.4            
#> [27] MASS_7.3-66                 BiocParallel_1.49.2        
#> [29] DelayedArray_0.41.0         cachem_1.1.0               
#> [31] multcomp_1.4-32             abind_1.4-8                
#> [33] qs2_0.5.0                   gtools_3.9.5               
#> [35] digest_0.6.39               mvtnorm_1.5-0              
#> [37] bookdown_0.48               splines_4.6.2              
#> [39] fastmap_1.2.0               grid_4.6.2                 
#> [41] cli_3.6.6                   SparseArray_1.15.0         
#> [43] S4Arrays_1.15.5             survival_3.8-12            
#> [45] TH.data_1.1-5               scales_1.4.0               
#> [47] backports_1.5.1             plotrix_3.8-16             
#> [49] lambda.r_1.2.6              rmarkdown_2.33             
#> [51] XVector_0.55.0              otel_0.3.0                 
#> [53] futile.logger_1.4.9         zoo_1.9-1                  
#> [55] ragg_1.6.0                  evaluate_1.0.5             
#> [57] knitr_1.52                  MultiAssayExperiment_1.41.2
#> [59] futile.options_1.0.1        rlang_1.3.0                
#> [61] Rcpp_1.1.2                  glue_1.8.1                 
#> [63] formatR_1.14                BiocManager_1.30.28        
#> [65] jsonlite_2.1.0              R6_2.6.1                   
#> [67] systemfonts_1.3.6           fs_2.1.0
```
