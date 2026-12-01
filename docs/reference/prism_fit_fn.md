# Fit function: PRISM's algorithm for gDR-processed data

A fit function for
[`gDRutils::apply_fit()`](https://gdrplatform.github.io/gDRstyle/reference/apply_fit.html)
that fits one cell of gDR-processed single-agent data with
[`fit_prism_curve`](https://gdrplatform.github.io/gDRcore/reference/fit_prism_curve.md),
using every replicate point. Use it on the `Normalized` assay, the
relative viability only:

## Usage

``` r
prism_fit_fn(dt, ...)
```

## Arguments

- dt:

  `data.table` with the points of one cell: the concentration column and
  `x` (and `normalization_type`).

- ...:

  further arguments of
  [`fit_prism_curve`](https://gdrplatform.github.io/gDRcore/reference/fit_prism_curve.md)
  (`cap`, `ul_bounds`, `min_doses`, `ic50_min_doses`).

## Value

One-row `data.table` with the `Metrics` columns of the curve (`x_0`,
`x_inf`, `ec50`, `h`, `r2`, `fit_type`, `N_conc`, ...) and PRISM's
values (`prism_auc`, `prism_ic50`, ...), mapped as in
[`add_PRISM_metrics`](https://gdrplatform.github.io/gDRcore/reference/add_PRISM_metrics.md).

## Details

    gDRutils::apply_fit(se, prism_fit_fn, "single-agent", input_assay = "Normalized",
                        output_assay = "Metrics", slicing_values = "RV",
                        fit_source = "PRISM_refit")

This applies PRISM's method to the data as gDR processed them (after
masking, with gDR's curve identity). It does not reproduce PRISM's
numbers: gDR's PRISM import caps viability at 1.03 (PRISM fits up to
1.5), and gDR merges the curves of a cell line's barcodes and compound
plates into one cell. For PRISM's own curves, refit PRISM's file with
[`add_PRISM_refit_metrics`](https://gdrplatform.github.io/gDRcore/reference/add_PRISM_refit_metrics.md).

## Examples

``` r
if (prism_fit_available()) {
  mae <- gDRutils::get_synthetic_data("finalMAE_prism")
  se <- MultiAssayExperiment::experiments(mae)[["single-agent"]]
  se <- gDRutils::apply_fit(se, prism_fit_fn, "single-agent", input_assay = "Normalized",
                            output_assay = "Metrics", slicing_values = "RV",
                            fit_source = "PRISM_refit")
}
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   non-finite finite-difference value [4]
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   non-finite finite-difference value [4]
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   non-finite finite-difference value [1]
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   non-finite finite-difference value [1]
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   non-finite finite-difference value [1]
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   non-finite finite-difference value [4]
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   non-finite finite-difference value [4]
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   non-finite finite-difference value [4]
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   non-finite finite-difference value [4]
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   non-finite finite-difference value [1]
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   non-finite finite-difference value [4]
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   non-finite finite-difference value [4]
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   non-finite finite-difference value [4]
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   non-finite finite-difference value [4]
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   non-finite finite-difference value [4]
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   non-finite finite-difference value [4]
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   non-finite finite-difference value [1]
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   non-finite finite-difference value [4]
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   non-finite finite-difference value [4]
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   non-finite finite-difference value [4]
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   non-finite finite-difference value [4]
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   non-finite finite-difference value [1]
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   non-finite finite-difference value [4]
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   non-finite finite-difference value [4]
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   non-finite finite-difference value [4]
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   non-finite finite-difference value [4]
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   non-finite finite-difference value [4]
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   non-finite finite-difference value [4]
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   non-finite finite-difference value [4]
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   non-finite finite-difference value [4]
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   non-finite finite-difference value [4]
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   non-finite finite-difference value [4]
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   non-finite finite-difference value [4]
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   non-finite finite-difference value [4]
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   non-finite finite-difference value [4]
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   non-finite finite-difference value [4]
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   non-finite finite-difference value [4]
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   non-finite finite-difference value [4]
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   non-finite finite-difference value [4]
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   non-finite finite-difference value [4]
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
#> Error in optim(startVec, opfct, hessian = TRUE, method = "L-BFGS-B", lower = lowerLimits,  : 
#>   L-BFGS-B needs finite values of 'fn'
```
