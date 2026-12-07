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
  [`gDRimport::read_PRISM_l2fc()`](https://gdrplatform.github.io/gDRimport/reference/read_PRISM_l2fc.html):
  PRISM's curve columns, `pert_dose`, `l2fc`, the cell line identifier
  and Duration.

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
#>                                            rId
#>                                         <char>
#> 1: G00106_GDC-8025_TEAD1|TEAD2|TEAD3|TEAD4_120
#> 2: G00106_GDC-8025_TEAD1|TEAD2|TEAD3|TEAD4_120
#> 3: G00106_GDC-8025_TEAD1|TEAD2|TEAD3|TEAD4_120
#> 4: G00106_GDC-8025_TEAD1|TEAD2|TEAD3|TEAD4_120
#>                                                                                                                   cId
#>                                                                                                                <char>
#> 1:           HEL_HAEMATOPOIETIC_AND_LYMPHOID_TISSUE_HEL_HAEMATOPOIETIC_AND_LYMPHOID_TISSUE_Myeloid_unknown_unknown_NA
#> 2:   HEL9217_HAEMATOPOIETIC_AND_LYMPHOID_TISSUE_HEL9217_HAEMATOPOIETIC_AND_LYMPHOID_TISSUE_Myeloid_unknown_unknown_NA
#> 3:   HEL9217_HAEMATOPOIETIC_AND_LYMPHOID_TISSUE_HEL9217_HAEMATOPOIETIC_AND_LYMPHOID_TISSUE_Myeloid_unknown_unknown_NA
#> 4: MONOMAC6_HAEMATOPOIETIC_AND_LYMPHOID_TISSUE_MONOMAC6_HAEMATOPOIETIC_AND_LYMPHOID_TISSUE_Myeloid_unknown_unknown_NA
#>    x_mean x_AOC x_AOC_range  xc50 x_max        ec50      x_inf       x_0
#>     <num> <num>       <num> <num> <num>       <num>      <num>     <num>
#> 1:     NA    NA          NA    NA    NA   0.8707424 0.19175167 1.0027958
#> 2:     NA    NA          NA    NA    NA   2.3410894 0.35818792 1.0019091
#> 3:     NA    NA          NA    NA    NA   1.6767195 0.30666209 0.9994461
#> 4:     NA    NA          NA    NA    NA 398.6213636 0.00234535 1.0074277
#>           h         r2 p_value   rss maxlog10Concentration N_conc x_sd_avg
#>       <num>      <num>   <num> <num>                 <num>  <int>    <num>
#> 1: 1.338406 0.99565093      NA    NA                     1      8       NA
#> 2: 1.382654 0.99045163      NA    NA                     1      8       NA
#> 3: 1.464060 0.99313236      NA    NA                     1      8       NA
#> 4: 1.066080 0.04543967      NA    NA                     1      8       NA
#>                   fit_type normalization_type  fit_source prism_auc
#>                     <char>             <char>      <char>     <num>
#> 1:     drc_drm_constrained                 RV PRISM_refit 0.8015721
#> 2:     drc_drm_constrained                 RV PRISM_refit 0.9017552
#> 3:     drc_drm_constrained                 RV PRISM_refit 0.8722225
#> 4: dr4pl_initL_constrained                 RV PRISM_refit 0.9995395
#>    prism_log2_auc prism_auc_riemann prism_ic50 prism_log2_ic50    prism_mse
#>             <num>             <num>      <num>           <num>        <num>
#> 1:  -0.3190957702         0.7735556   1.255043       0.3277372 0.0004070106
#> 2:  -0.1491922231         0.8728015   5.840066       2.5459848 0.0003941644
#> 3:  -0.1972319336         0.8424066   3.206238       1.6808817 0.0003921507
#> 4:  -0.0006644744         0.9583333         NA              NA 0.0103367544
#>     prism_mad prism_successful_fit prism_minimum_dose prism_maximum_dose
#>         <num>               <lgcl>              <num>              <num>
#> 1: 0.02183188                 TRUE            0.00046                 10
#> 2: 0.01957193                 TRUE            0.00046                 10
#> 3: 0.01975185                 TRUE            0.00046                 10
#> 4: 0.09795324                 TRUE            0.00046                 10
#>     depmap_id              pert_id pool_id      lua cell_set pert_plate
#>        <char>               <char>  <char>   <char>   <char>     <char>
#> 1: ACH-000004 PRC-000000001-001-01      P1 LUA-0001      CS1     PLATE1
#> 2: ACH-000005 PRC-000000001-001-01      P1 LUA-0002      CS1     PLATE1
#> 3: ACH-000005 PRC-000000001-001-01      P2 LUA-0003      CS1     PLATE2
#> 4: ACH-000006 PRC-000000001-001-01      P1 LUA-0004      CS1     PLATE1
#>    x_project_id      screen Gnumber DrugName                drug_moa Duration
#>          <char>      <char>  <char>   <char>                  <char>    <num>
#> 1: TEST_PROJECT TEST_SCREEN  G00106 GDC-8025 TEAD1|TEAD2|TEAD3|TEAD4      120
#> 2: TEST_PROJECT TEST_SCREEN  G00106 GDC-8025 TEAD1|TEAD2|TEAD3|TEAD4      120
#> 3: TEST_PROJECT TEST_SCREEN  G00106 GDC-8025 TEAD1|TEAD2|TEAD3|TEAD4      120
#> 4: TEST_PROJECT TEST_SCREEN  G00106 GDC-8025 TEAD1|TEAD2|TEAD3|TEAD4      120
#>                                           clid
#>                                         <char>
#> 1:      HEL_HAEMATOPOIETIC_AND_LYMPHOID_TISSUE
#> 2:  HEL9217_HAEMATOPOIETIC_AND_LYMPHOID_TISSUE
#> 3:  HEL9217_HAEMATOPOIETIC_AND_LYMPHOID_TISSUE
#> 4: MONOMAC6_HAEMATOPOIETIC_AND_LYMPHOID_TISSUE
#>                                   CellLineName  Tissue parental_identifier
#>                                         <char>  <char>              <char>
#> 1:      HEL_HAEMATOPOIETIC_AND_LYMPHOID_TISSUE Myeloid             unknown
#> 2:  HEL9217_HAEMATOPOIETIC_AND_LYMPHOID_TISSUE Myeloid             unknown
#> 3:  HEL9217_HAEMATOPOIETIC_AND_LYMPHOID_TISSUE Myeloid             unknown
#> 4: MONOMAC6_HAEMATOPOIETIC_AND_LYMPHOID_TISSUE Myeloid             unknown
#>    subtype ReferenceDivisionTime
#>     <char>                <lgcl>
#> 1: unknown                    NA
#> 2: unknown                    NA
#> 3: unknown                    NA
#> 4: unknown                    NA
```
