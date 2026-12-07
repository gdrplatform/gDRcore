# Refit PRISM's replicate-level data with PRISM's algorithm

Fits every curve of PRISM's replicate-level log2 fold changes (read with
[`gDRimport::read_PRISM_l2fc()`](https://gdrplatform.github.io/gDRimport/reference/read_PRISM_l2fc.html))
with
[`fit_prism_curve`](https://gdrplatform.github.io/gDRcore/reference/fit_prism_curve.md),
one curve per cell line barcode, compound and plate as PRISM fits them.
Curves with fewer than `min_doses` doses are left out, as in PRISM's
pipeline. The result has the shape of PRISM's DRC table, so it can be
compared with a delivered table or added to the `Metrics` assay with
[`add_PRISM_refit_metrics`](https://gdrplatform.github.io/gDRcore/reference/add_PRISM_refit_metrics.md).

## Usage

``` r
refit_PRISM_curves(
  prism_points,
  curve_cols = .prism_curve_cols,
  dose_col = "pert_dose",
  l2fc_col = "l2fc",
  keep_cols = NULL,
  cap = 1.5,
  ul_bounds = c(0.8, 1.01),
  min_doses = 5L,
  ic50_min_doses = 6L
)
```

## Arguments

- prism_points:

  `data.table` with one row per replicate point: the curve columns,
  `dose_col` and `l2fc_col`.

- curve_cols:

  character vector, the columns that identify a curve (those present are
  used); by default PRISM's: `pool_id`, `depmap_id`, `lua`, `cell_set`,
  `growth_condition`, `pert_type`, `pert_name`, `pert_id`, `day`,
  `x_project_id`, `pert_plate` and `pert_vehicle`.

- dose_col, l2fc_col:

  strings, the columns with the dose and the log2 fold change.

- keep_cols:

  character vector, further columns kept with each curve (one value per
  curve), e.g. the cell line identifier and Duration added by
  [`gDRimport::read_PRISM_l2fc()`](https://gdrplatform.github.io/gDRimport/reference/read_PRISM_l2fc.html).

- cap:

  number, the viabilities above it are set to it before the fit.

- ul_bounds:

  numeric vector of two, the bounds of the upper limit.

- min_doses:

  integer, the smallest number of distinct doses fitted.

- ic50_min_doses:

  integer, the smallest number of distinct doses that gives an IC50.

## Value

`data.table` with one row per curve: `curve_cols`, `keep_cols` and the
columns of
[`fit_prism_curve`](https://gdrplatform.github.io/gDRcore/reference/fit_prism_curve.md).
The `gDR_import` attribute of `prism_points` (the input files) is kept.

## Examples

``` r
if (prism_fit_available()) {
  points <- data.table::data.table(
    depmap_id = "ACH-000001", pert_name = "drug A", day = 5,
    pert_dose = rep(10^seq(-3, 1, length.out = 8), each = 3)
  )
  points$l2fc <- log2(0.2 + 0.8 / (1 + (points$pert_dose / 0.1)^1.5))
  refit_PRISM_curves(points)
}
#>     depmap_id pert_name   day            fit_name lower_limit upper_limit
#>        <char>    <char> <num>              <char>       <num>       <num>
#> 1: ACH-000001    drug A     5 drc_drm_constrained         0.2   0.9999999
#>        slope inflection                    mse              mad
#>        <num>      <num>                  <num>            <num>
#> 1: -1.500001  0.1000001 0.00000000000001019439 0.00000004565936
#>    frac_var_explained successful_fit auc_riemann minimum_dose maximum_dose
#>                 <num>         <lgcl>       <num>        <num>        <num>
#> 1:                  1           TRUE         0.6        0.001           10
#>      auc   log2_auc log2_ic50      ic50
#>    <num>      <num>     <num>     <num>
#> 1:   0.6 -0.7369656 -2.830599 0.1405739
```
