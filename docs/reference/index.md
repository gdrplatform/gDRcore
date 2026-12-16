# Package index

## Pipeline

Run different components of the gDR drug response processing pipeline.
Either create a SummarizedExperiment and normalize raw treated and
control data (create_and_normalize_SE), average data (average_SE), or
fit the processed data (fit_SE).

- [`add_PRISM_metrics()`](https://gdrplatform.github.io/gDRcore/reference/add_PRISM_metrics.md)
  : Add the curve fits delivered by PRISM to the Metrics assay
- [`compute_growth_rates()`](https://gdrplatform.github.io/gDRcore/reference/compute_growth_rates.md)
  : Compute per-period growth rates for time-course screens
- [`fit_SE.combinations()`](https://gdrplatform.github.io/gDRcore/reference/fit_SE.combinations.md)
  : fit_SE for combination screens
- [`fit_SE.timecourse()`](https://gdrplatform.github.io/gDRcore/reference/fit_SE.timecourse.md)
  : fit_SE for time-course (Incucyte) screens
- [`get_period_timepoints()`](https://gdrplatform.github.io/gDRcore/reference/get_period_timepoints.md)
  : List the measurement timepoints entering each growth-rate window
- [`growth_rates_to_se()`](https://gdrplatform.github.io/gDRcore/reference/growth_rates_to_se.md)
  : Convert a growth rate table into the stage 2 SummarizedExperiment
- [`read_intermediate_data()`](https://gdrplatform.github.io/gDRcore/reference/read_intermediate_data.md)
  : Read the SummarizedExperiment saved after a pipeline step
- [`average_SE()`](https://gdrplatform.github.io/gDRcore/reference/runDrugResponseProcessingPipelineFxns.md)
  [`create_SE()`](https://gdrplatform.github.io/gDRcore/reference/runDrugResponseProcessingPipelineFxns.md)
  [`fit_SE()`](https://gdrplatform.github.io/gDRcore/reference/runDrugResponseProcessingPipelineFxns.md)
  [`normalize_SE()`](https://gdrplatform.github.io/gDRcore/reference/runDrugResponseProcessingPipelineFxns.md)
  [`create_and_normalize_SE()`](https://gdrplatform.github.io/gDRcore/reference/runDrugResponseProcessingPipelineFxns.md)
  [`runDrugResponseProcessingPipeline()`](https://gdrplatform.github.io/gDRcore/reference/runDrugResponseProcessingPipelineFxns.md)
  : Run drug response processing pipeline

## Merging data

- [`merge_data()`](https://gdrplatform.github.io/gDRcore/reference/merge_data.md)
  : merge_data

## Combination helpers

- [`calculate_excess()`](https://gdrplatform.github.io/gDRcore/reference/calculate_excess.md)
  : Calculate the difference between values in two data.tables
- [`calculate_HSA()`](https://gdrplatform.github.io/gDRcore/reference/calculate_matrix_metric.md)
  [`calculate_Bliss()`](https://gdrplatform.github.io/gDRcore/reference/calculate_matrix_metric.md)
  [`.calculate_matrix_metric()`](https://gdrplatform.github.io/gDRcore/reference/calculate_matrix_metric.md)
  : Calculate a metric for combination data.
- [`calculate_score()`](https://gdrplatform.github.io/gDRcore/reference/calculate_score.md)
  : Calculate score for HSA and Bliss

## Annotation

- [`annotate_dt_with_cell_line()`](https://gdrplatform.github.io/gDRcore/reference/annotate_dt_with_cell_line.md)
  : annotate_dt_with_cell_line
- [`annotate_dt_with_drug()`](https://gdrplatform.github.io/gDRcore/reference/annotate_dt_with_drug.md)
  : annotate_dt_with_drug
- [`annotate_mae_with_cell_line()`](https://gdrplatform.github.io/gDRcore/reference/annotate_mae_with_cell_line.md)
  : annotate_mae_with_cell_line
- [`annotate_mae_with_drug()`](https://gdrplatform.github.io/gDRcore/reference/annotate_mae_with_drug.md)
  : annotate_mae_with_drug
- [`annotate_se_with_cell_line()`](https://gdrplatform.github.io/gDRcore/reference/annotate_se_with_cell_line.md)
  : annotate_se_with_cell_line
- [`annotate_se_with_drug()`](https://gdrplatform.github.io/gDRcore/reference/annotate_se_with_drug.md)
  : annotate_se_with_drug
- [`get_cell_line_annotation()`](https://gdrplatform.github.io/gDRcore/reference/get_cell_line_annotation.md)
  : get_cell_line_annotation
- [`get_cellline_annotation_from_dt()`](https://gdrplatform.github.io/gDRcore/reference/get_cellline_annotation_from_dt.md)
  : Retrieve the cell line annotation from the annotated dt input
- [`get_drug_annotation()`](https://gdrplatform.github.io/gDRcore/reference/get_drug_annotation.md)
  : get_drug_annotation
- [`get_drug_annotation_from_dt()`](https://gdrplatform.github.io/gDRcore/reference/get_drug_annotation_from_dt.md)
  : Retrieve the drug annotation from the annotated dt input

## Calculating GR

- [`calculate_GR_value()`](https://gdrplatform.github.io/gDRcore/reference/calculate_GR_value.md)
  [`calculate_time_dep_GR_value()`](https://gdrplatform.github.io/gDRcore/reference/calculate_GR_value.md)
  [`calculate_endpt_GR_value()`](https://gdrplatform.github.io/gDRcore/reference/calculate_GR_value.md)
  : Calculate a GR value.

## Converting to raw data

- [`convert_mae_to_raw_data()`](https://gdrplatform.github.io/gDRcore/reference/convert_mae_to_raw_data.md)
  : Transform mae into raw data
- [`convert_se_to_raw_data()`](https://gdrplatform.github.io/gDRcore/reference/convert_se_to_raw_data.md)
  : Transform se into raw_data

## Data type

- [`identify_data_type()`](https://gdrplatform.github.io/gDRcore/reference/identify_data_type.md)
  : Identify type of data
- [`process_perturbations()`](https://gdrplatform.github.io/gDRcore/reference/process_perturbations.md)
  : Cleanup additional perturbations in the data.table
- [`split_raw_data()`](https://gdrplatform.github.io/gDRcore/reference/split_raw_data.md)
  : Split raw data into list based on the data types

## Preparing input

- [`apply_input_identifiers()`](https://gdrplatform.github.io/gDRcore/reference/apply_input_identifiers.md)
  : Rename the identifier columns of an input table to the gDR defaults
- [`prepare_input(`*`<MultiAssayExperiment>`*`)`](https://gdrplatform.github.io/gDRcore/reference/prepare_input.MultiAssayExperiment.md)
  : Prepare input data common for all experiments
- [`prepare_input()`](https://gdrplatform.github.io/gDRcore/reference/prepare_input.md)
  : Prepare input data common for all experiments
- [`prepare_input(`*`<data.table>`*`)`](https://gdrplatform.github.io/gDRcore/reference/prepare_input.data.table.md)
  : Prepare input data common for all experiments

## Mappping

- [`.map_references()`](https://gdrplatform.github.io/gDRcore/reference/dot-map_references.md)
  : Map references
- [`map_df()`](https://gdrplatform.github.io/gDRcore/reference/map_df.md)
  : Map treated conditions to their respective references.
- [`map_ids_to_fits()`](https://gdrplatform.github.io/gDRcore/reference/map_ids_to_fits.md)
  : Get predicted values for a given fit and input.
- [`map_untreated()`](https://gdrplatform.github.io/gDRcore/reference/map_untreated.md)
  : Identify untreated rows based on Drug treatment alone

## Utils

- [`cleanup_metadata()`](https://gdrplatform.github.io/gDRcore/reference/cleanup_metadata.md)
  : cleanup_metadata
- [`data_model()`](https://gdrplatform.github.io/gDRcore/reference/data_model.md)
  : Detect model of data
- [`data_model(`*`<character>`*`)`](https://gdrplatform.github.io/gDRcore/reference/data_model.character.md)
  : Detect model of data from experiment name
- [`data_model(`*`<data.table>`*`)`](https://gdrplatform.github.io/gDRcore/reference/data_model.data.table.md)
  : Detect model of data in data.table
- [`get_assays_per_pipeline_step()`](https://gdrplatform.github.io/gDRcore/reference/get_assays_per_pipeline_step.md)
  : get info about created/present assays in SE at the given pipeline
  step
- [`get_default_nested_identifiers()`](https://gdrplatform.github.io/gDRcore/reference/get_default_nested_identifiers.md)
  : Get default nested identifiers
- [`grr_matches()`](https://gdrplatform.github.io/gDRcore/reference/grr_matches.md)
  : Value Matching
- [`identify_keys()`](https://gdrplatform.github.io/gDRcore/reference/identify_keys.md)
  : identify_keys
- [`set_import_units()`](https://gdrplatform.github.io/gDRcore/reference/import_units.md)
  [`warn_assumed_units()`](https://gdrplatform.github.io/gDRcore/reference/import_units.md)
  : Carry the concentration units of an import in its record
- [`order_result_df()`](https://gdrplatform.github.io/gDRcore/reference/order_result_df.md)
  : Order_result_df
- [`replace_conc_with_standardized_conc()`](https://gdrplatform.github.io/gDRcore/reference/replace_conc_with_standardized_conc.md)
  : Standardize concentrations.

## Test utils

- [`test_synthetic_data()`](https://gdrplatform.github.io/gDRcore/reference/test_synthetic_data.md)
  : Testing synthetic data form gDRtestData package

## Combination fit interface

Reference implementations for combination synergy scoring, applied
through the generic fit interface in gDRutils.

- [`apply_combo_sa_fits()`](https://gdrplatform.github.io/gDRcore/reference/apply_combo_sa_fits.md)
  : apply_combo_sa_fits
- [`apply_combo_excess()`](https://gdrplatform.github.io/gDRcore/reference/apply_combo_excess.md)
  : apply_combo_excess
- [`apply_combo_isobolograms()`](https://gdrplatform.github.io/gDRcore/reference/apply_combo_isobolograms.md)
  : apply_combo_isobolograms
- [`apply_combo_scores()`](https://gdrplatform.github.io/gDRcore/reference/apply_combo_scores.md)
  : apply_combo_scores
- [`bliss_fit_fn()`](https://gdrplatform.github.io/gDRcore/reference/bliss_fit_fn.md)
  : bliss_fit_fn
- [`hss_fit_fn()`](https://gdrplatform.github.io/gDRcore/reference/hss_fit_fn.md)
  : hss_fit_fn
- [`musyc_fit_fn()`](https://gdrplatform.github.io/gDRcore/reference/musyc_fit_fn.md)
  : musyc_fit_fn
- [`musyc_summary_fn()`](https://gdrplatform.github.io/gDRcore/reference/musyc_summary_fn.md)
  : musyc_summary_fn
- [`musyc_available()`](https://gdrplatform.github.io/gDRcore/reference/musyc_available.md)
  : musyc_available
- [`predict_musyc_surface()`](https://gdrplatform.github.io/gDRcore/reference/predict_musyc_surface.md)
  : predict_musyc_surface

## PRISM fits

Fits with PRISM’s algorithm, added to the Metrics assay next to the gDR
fits and the curves PRISM delivered (add_PRISM_metrics).

- [`add_PRISM_refit_metrics()`](https://gdrplatform.github.io/gDRcore/reference/add_PRISM_refit_metrics.md)
  : Add PRISM-algorithm fits of PRISM's replicate-level data to the
  Metrics assay
- [`fit_prism_curve()`](https://gdrplatform.github.io/gDRcore/reference/fit_prism_curve.md)
  : Fit a dose-response curve with PRISM's algorithm
- [`prism_fit_available()`](https://gdrplatform.github.io/gDRcore/reference/prism_fit_available.md)
  : Whether the PRISM fit can run
- [`prism_fit_fn()`](https://gdrplatform.github.io/gDRcore/reference/prism_fit_fn.md)
  : Fit function: PRISM's algorithm for gDR-processed data
- [`refit_PRISM_curves()`](https://gdrplatform.github.io/gDRcore/reference/refit_PRISM_curves.md)
  : Refit PRISM's replicate-level data with PRISM's algorithm

## Moved to gDRutils

The generic fit interface and the fit profile registry now live in
gDRutils. They are re-exported here for one release cycle, together with
the two deprecated aliases.

- [`reexports`](https://gdrplatform.github.io/gDRcore/reference/reexports.md)
  [`apply_fit`](https://gdrplatform.github.io/gDRcore/reference/reexports.md)
  [`apply_fit_to_se`](https://gdrplatform.github.io/gDRcore/reference/reexports.md)
  [`apply_fits`](https://gdrplatform.github.io/gDRcore/reference/reexports.md)
  [`fit_drug_response_metrics`](https://gdrplatform.github.io/gDRcore/reference/reexports.md)
  [`fit_drug_response_metrics_4p`](https://gdrplatform.github.io/gDRcore/reference/reexports.md)
  [`get_fit_profile`](https://gdrplatform.github.io/gDRcore/reference/reexports.md)
  [`get_fit_profiles`](https://gdrplatform.github.io/gDRcore/reference/reexports.md)
  [`register_fit_profile`](https://gdrplatform.github.io/gDRcore/reference/reexports.md)
  : Objects exported from other packages
- [`apply_custom_fit()`](https://gdrplatform.github.io/gDRcore/reference/apply_custom_fit.md)
  : Deprecated alias for apply_fit
- [`apply_custom_fits()`](https://gdrplatform.github.io/gDRcore/reference/apply_custom_fits.md)
  : Deprecated alias for apply_fits
