# Add PRISM-algorithm fits of PRISM's replicate-level data to the Metrics assay

Refits PRISM's replicate-level data with
[`refit_PRISM_curves`](https://gdrplatform.github.io/gDRcore/reference/refit_PRISM_curves.md)
and adds the curves to the `Metrics` assay of processed PRISM data as
`fit_source`, next to the gDR fits and the curves PRISM delivered
([`add_PRISM_metrics`](https://gdrplatform.github.io/gDRcore/reference/add_PRISM_metrics.md),
`fit_source = "PRISM"`). The curves are matched to the cells as in
[`add_PRISM_metrics`](https://gdrplatform.github.io/gDRcore/reference/add_PRISM_metrics.md),
and the columns of a curve are mapped onto the gDR model the same way.

## Usage

``` r
add_PRISM_refit_metrics(
  se,
  prism_points,
  drug_map = NULL,
  cap = 1.5,
  normalization_type = "RV",
  fit_source = "PRISM_refit",
  metrics_assay = "Metrics",
  averaged_assay = "Averaged"
)
```

## Arguments

- se:

  `SummarizedExperiment` of single-agent PRISM data, processed by gDR.

- prism_points:

  `data.table` of replicate points, as returned by
  `gDRimport::read_PRISM_l2fc()`: PRISM's curve columns, `pert_dose`,
  `l2fc`, the cell line identifier and Duration.

- drug_map:

  named character vector mapping PRISM's `pert_name` to the drug
  identifier in `se`, for data imported with other drug identifiers. By
  default the `pert_name` is the drug identifier, as in the PRISM LEVEL5
  import.

- cap:

  number, the viabilities above it are set to it before the fit.

- normalization_type:

  string, the normalization type of the PRISM curves.

- fit_source:

  string, the fit source of the refitted curves.

- metrics_assay:

  string, name of the assay with the fits.

- averaged_assay:

  string, name of the assay used to count the concentrations (`N_conc`).

## Value

`se` with the refitted curves in `metrics_assay`. The fit is recorded in
the provenance under `fit_source`, and the step `"prism_refit"` holds
the input files, the settings, the `drc` and `dr4pl` versions and the
number of curves fitted, added and left out.

## Details

Run it after
[`fit_SE`](https://gdrplatform.github.io/gDRcore/reference/runDrugResponseProcessingPipelineFxns.md),
which replaces the whole `Metrics` assay.

## Examples

``` r
if (prism_fit_available() && requireNamespace("gDRimport", quietly = TRUE) &&
    exists("read_PRISM_l2fc", asNamespace("gDRimport"))) {
  mae <- gDRutils::get_synthetic_data("finalMAE_prism")
  se <- MultiAssayExperiment::experiments(mae)[["single-agent"]]
  points <- gDRimport::read_PRISM_l2fc(
    l2fc_path = system.file("testdata/prism_l2fc.csv", package = "gDRimport"),
    meta_data_path = system.file("testdata/prism_drc_model.csv", package = "gDRimport")
  )
  se <- add_PRISM_refit_metrics(se, points)
  metrics <- gDRutils::convert_se_assay_to_dt(se, "Metrics")
  metrics[metrics$fit_source == "PRISM_refit", ]
}
```
