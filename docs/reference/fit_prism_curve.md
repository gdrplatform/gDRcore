# Fit a dose-response curve with PRISM's algorithm

Fits the 4-parameter log-logistic curve
`upper_limit + (lower_limit - upper_limit) / (1 + (dose / inflection)^slope)`
the way PRISM fits its screens: every replicate point is used, viability
is capped at `cap`, and five fits are tried in this order, keeping the
accepted one that explains the most variance (the earlier one on a tie):

1.  `drc_drm_constrained`:
    [`drc::drm()`](https://rdrr.io/pkg/drc/man/drm.html) with `LL.4()`,
    the upper limit in `ul_bounds`, the lower limit between 0 and 1.01
    and a decreasing curve;

2.  `drc_drm_unconstrained`: the same with the slope unbounded, kept
    only when the curve decreases;

3.  `dr4pl_initMan_constrained_optNM`:
    [`dr4pl::dr4pl()`](https://rdrr.io/pkg/dr4pl/man/dr4pl.html) from
    (1, 8 x the lowest dose, -3, 0.01) with Nelder-Mead and the bounds
    of fit 1;

4.  `dr4pl_initL_unconstrained`: `dr4pl` with the logistic start, upper
    limit 1 (between 0.99 and 1.01) and lower limit 0.3, kept when the
    curve decreases;

5.  `dr4pl_initL_constrained`: `dr4pl` with the logistic start, upper
    limit 1 and lower limit 0.005, and the bounds of fit 1.

A `drc` fit is accepted when it converged with finite parameters; a
`dr4pl` fit that did not converge is replaced by its robust refit, and
fits 3 and 5 are then accepted when they converged with finite
parameters.

## Usage

``` r
fit_prism_curve(
  dose,
  viability,
  cap = 1.5,
  ul_bounds = c(0.8, 1.01),
  min_doses = 5L,
  ic50_min_doses = 6L
)
```

## Arguments

- dose:

  numeric vector of doses (above 0), one per point.

- viability:

  numeric vector of viabilities (e.g. `2^l2fc`), one per point.

- cap:

  number, the viabilities above it are set to it before the fit.

- ul_bounds:

  numeric vector of two, the bounds of the upper limit.

- min_doses:

  integer, the smallest number of distinct doses fitted.

- ic50_min_doses:

  integer, the smallest number of distinct doses that gives an IC50.

## Value

One-row `data.table` with the columns of PRISM's DRC table: `fit_name`,
`lower_limit`, `upper_limit`, `slope`, `inflection`, `mse`, `mad`,
`frac_var_explained`, `successful_fit`, `auc_riemann`, `minimum_dose`,
`maximum_dose`, `auc`, `log2_auc`, `log2_ic50` and `ic50`. Without an
accepted fit, `successful_fit` is `FALSE` and the curve values are `NA`.

## Details

`auc` is the integral over log2 dose of the curve clamped between 0 and
1, divided by the log2 dose range; `auc_riemann` is the mean of the
points capped at 1. `log2_ic50` is where the curve crosses 0.5 within
the tested doses, and `NA` when it does not, when the lower limit is at
least 0.5 or the upper limit at most 0.5, or with fewer than
`ic50_min_doses` doses.

Needs the `dr4pl` package (see
[`prism_fit_available`](https://gdrplatform.github.io/gDRcore/reference/prism_fit_available.md)).

## Examples

``` r
if (prism_fit_available()) {
  dose <- rep(10^seq(-3, 1, length.out = 8), each = 3)
  viability <- 0.2 + 0.8 / (1 + (dose / 0.1)^1.5) + stats::rnorm(24, sd = 0.03)
  fit_prism_curve(dose, viability)
}
#>               fit_name lower_limit upper_limit     slope inflection
#>                 <char>       <num>       <num>     <num>      <num>
#> 1: drc_drm_constrained   0.1925959   0.9848292 -1.508184  0.1052859
#>             mse        mad frac_var_explained successful_fit auc_riemann
#>           <num>      <num>              <num>         <lgcl>       <num>
#> 1: 0.0009823862 0.02197405          0.9920511           TRUE   0.5905577
#>    minimum_dose maximum_dose       auc   log2_auc log2_ic50      ic50
#>           <num>        <num>     <num>      <num>     <num>     <num>
#> 1:        0.001           10 0.5931346 -0.7535686 -2.811767 0.1424209
```
