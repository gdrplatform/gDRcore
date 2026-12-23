# Run drug response processing pipeline

Run different components of the gDR drug response processing pipeline.
Either: create a SummarizedExperiment and normalize raw treated and
control data (create_and_normalize_SE), average data (average_SE), or
fit the processed data (fit_SE). See details for more in-depth
explanations.

## Usage

``` r
average_SE(
  se,
  data_type,
  series_identifiers = NULL,
  normalized_assay = "Normalized",
  averaged_assay = "Averaged"
)

create_SE(
  df_,
  data_type,
  readout = "ReadoutValue",
  nested_identifiers = NULL,
  nested_confounders = intersect(names(df_), gDRutils::get_env_identifiers("barcode")),
  override_untrt_controls = NULL,
  import_info = attr(df_, "gDR_import", exact = TRUE),
  units = import_info[["units"]],
  input_identifiers = attr(df_, "gDR_input_identifiers", exact = TRUE)
)

fit_SE(
  se,
  data_type = "single-agent",
  nested_identifiers = NULL,
  averaged_assay = "Averaged",
  metrics_assay = "Metrics",
  n_point_cutoff = 4,
  range_conc = c(0.005, 5),
  force_fit = FALSE,
  pcutoff = 0.05,
  cap = 0.1,
  curve_type = NULL,
  fit_fn = gDRutils::fit_drug_response_metrics,
  fit_args = list()
)

normalize_SE(
  se,
  data_type,
  nested_identifiers = NULL,
  nested_confounders = gDRutils::get_SE_identifiers(se, "barcode", simplify = TRUE),
  control_mean_fxn = function(x) {
     mean(x, trim = 0.25)
 },
  control_assay = "Controls",
  raw_treated_assay = "RawTreated",
  normalized_assay = "Normalized",
  ndigit_rounding = 4,
  periods = NULL
)

create_and_normalize_SE(
  df_,
  data_type,
  readout = "ReadoutValue",
  control_mean_fxn = function(x) {
     mean(x, trim = 0.25)
 },
  nested_identifiers = NULL,
  nested_confounders = intersect(names(df_), gDRutils::get_env_identifiers("barcode")),
  override_untrt_controls = NULL,
  ndigit_rounding = 4,
  control_assay = "Controls",
  raw_treated_assay = "RawTreated",
  normalized_assay = "Normalized"
)

runDrugResponseProcessingPipeline(
  x,
  readout = "ReadoutValue",
  control_mean_fxn = function(x) {
     mean(x, trim = 0.25)
 },
  nested_identifiers_l = NULL,
  nested_confounders = gDRutils::get_env_identifiers("barcode"),
  override_untrt_controls = NULL,
  ndigit_rounding = 4,
  n_point_cutoff = 4,
  control_assay = "Controls",
  raw_treated_assay = "RawTreated",
  normalized_assay = "Normalized",
  averaged_assay = "Averaged",
  metrics_assay = "Metrics",
  split_data = TRUE,
  data_dir = NULL,
  partial_run = FALSE,
  start_from = get_pipeline_steps()[1],
  selected_experiments = NULL,
  range_conc = c(0.005, 5),
  force_fit = FALSE,
  pcutoff = 0.05,
  cap = 0.1,
  curve_type = NULL,
  fit_fn = gDRutils::fit_drug_response_metrics,
  fit_args = list(),
  periods = NULL,
  input_identifiers = NULL
)
```

## Arguments

- se:

  `SummarizedExperiment` object.

- data_type:

  single-agent vs combination

- series_identifiers:

  character vector of identifiers in `measured` or `metric` which define
  a unique data point. For time-course data the window (`period`) is
  always added.

- normalized_assay:

  string of the assay name containing the normalized data. Defaults to
  `"Normalized"`.

- averaged_assay:

  string of the name of the averaged assay in the SummarizedExperiment.
  Defaults to `"Averaged"`.

- df\_:

  data.table of raw drug response data containing both treated and
  untreated values. If a column called `"BackgroundValue"` exists in
  `df_`, it will be removed from the `readout` column.

- readout:

  string of the name containing the cell viability readout values.

- nested_identifiers:

  character vector with the nested_identifiers for the given SE with a
  given data_type

- nested_confounders:

  Character vector of the nested_confounders for a given assay.
  nested_keys is character vector of column names to include in the
  data.tables in the assays of the resulting `SummarizedExperiment`
  object. Defaults to the `nested_identifiers` and `nested_confounders`
  if passed through `create_and_normalize_SE` or
  `runDrugResponseProcessingPipeline`.

- override_untrt_controls:

  named list containing defining factors in the treatments. Defaults to
  `NULL`.

- import_info:

  list or `NULL`; record of the input files that gDRimport attaches to
  the loaded data (see
  [`get_import_provenance`](https://gdrplatform.github.io/gDRimport/reference/get_import_provenance.html)).
  It is stored under `provenance$steps$import`. Its element `units`,
  when it has one, holds the concentration unit of each drug (see
  [`set_import_units`](https://gdrplatform.github.io/gDRcore/reference/import_units.md));
  `create_SE()` stores it with
  [`gDRutils::set_drug_units()`](https://gdrplatform.github.io/gDRutils/reference/drug_units.html)
  on each experiment, and a drug without an entry is stored as uM,
  assumed.

- units:

  `NULL` or the table of the units of the drugs, as the element `units`
  of `import_info` (the default). Without units `create_SE()` stores no
  unit record.

- input_identifiers:

  named character vector or `NULL`; the user's names of the identifier
  columns of `x`, mapped to the gDR identifiers they hold, e.g.
  `c(Compound = "drug_name")`. The columns are renamed to the default
  gDR names with
  [`apply_input_identifiers()`](https://gdrplatform.github.io/gDRcore/reference/apply_input_identifiers.md)
  and the mapping is stored in `metadata(se)$input_identifiers`. The
  columns named in `nested_identifiers_l`, `nested_confounders` and
  `override_untrt_controls` can be given under the user's names too. For
  `create_SE()` it defaults to the mapping that
  [`apply_input_identifiers()`](https://gdrplatform.github.io/gDRcore/reference/apply_input_identifiers.md)
  attached to `df_`.

- metrics_assay:

  string of the name of the metrics assay to output in the returned
  SummarizedExperiment Defaults to `"Metrics"`.

- n_point_cutoff:

  integer of how many points should be considered the minimum required
  to try to fit a curve. Defaults to `4`.

- range_conc:

  vector of concetrations range values.

- force_fit:

  boolean indicating whether or not to force the fit.

- pcutoff:

  numeric cutoff value.

- cap:

  numeric value representing the value to cap the highest allowed
  relative viability at.

- curve_type:

  character vector of the normalization types to fit, or `NULL`
  (default) for the normalizations that the record of the experiment
  type declares
  ([`get_experiment_normalizations`](https://gdrplatform.github.io/gDRutils/reference/get_experiment_normalizations.html)).
  A normalization that the record does not declare stops with its name.

- fit_fn:

  function fitting each single-agent curve, called by
  [`gDRutils::apply_fit()`](https://gdrplatform.github.io/gDRutils/reference/apply_fit.html).
  Defaults to
  [`gDRutils::fit_drug_response_metrics`](https://gdrplatform.github.io/gDRutils/reference/fit_drug_response_metrics.html),
  the gDR Hill fit. A replacement must return the Metrics columns
  (`gDRutils::get_header("response_metrics")`). The pipeline records the
  fits of a replacement as its own, under `fit_source = "gDR"`.
  [`fit_SE.timecourse()`](https://gdrplatform.github.io/gDRcore/reference/fit_SE.timecourse.md),
  which adds fits to an existing object, records a custom `fit_fn` as
  `"custom"` instead.

- fit_args:

  named list of further arguments for the fits, e.g.
  `list(solver = my_solver)` to fit the Hill curve with another
  optimiser (see
  [`gDRutils::get_solvers()`](https://gdrplatform.github.io/gDRutils/reference/get_solvers.html)).
  Passed to `fit_fn` for single-agent data, and to
  [`gDRutils::fit_drug_response_metrics()`](https://gdrplatform.github.io/gDRutils/reference/fit_drug_response_metrics.html)
  for the single-agent fits of a combination. For single-agent data, an
  entry named `n_point_cutoff`, `range_conc`, `force_fit`, `pcutoff` or
  `cap` replaces the argument of that name and is the value recorded in
  `metadata(se)$fit_parameters`; the record lists the values handed to
  `fit_fn`. `range_conc`, `force_fit`, `pcutoff`, `cap`, `curve_type`
  and `fit_fn` apply to single-agent data only; the fits of a
  combination take their settings from `fit_args` alone.

- control_mean_fxn:

  function indicating how to average controls. Defaults to
  `mean(x, trim = 0.25)`.

- control_assay:

  string containing the name of the assay representing the controls in
  the `se`. Defaults to `"Controls"`.

- raw_treated_assay:

  string containing the name of the assay representing the raw treated
  data in the `se`. Defaults to `"RawTreated"`.

- ndigit_rounding:

  integer indicating number of digits to round to in calculations.
  Defaults to `4`.

- periods:

  `NULL` or a named list of time windows for time-course data, each
  `c(start, end)` in the unit of the duration, half-open: a frame at the
  start belongs to the window, one at the end to the next. The RV and
  the GR of the time-course data are computed for these windows. `NULL`
  (default) is one window named `"all"` that covers the whole series. It
  is recorded in the settings of the normalize step and ignored for
  other data types.

- x:

  data.table of MAE with drug response data

- nested_identifiers_l:

  list with the nested_identifiers(character v ectors) for
  `single-agent` and (optionally) for `combination` data

- split_data:

  boolean indicating whether data provided as the MultiAssayExperiment
  should be split again into appropriate data types

- data_dir:

  string with the path to the directory with intermediate data of
  experiments (qs2 files). If set to NULL (default) intermediate data is
  not saved/read in.

- partial_run:

  logical flag indicating if the pipeline should be run partially (from
  the step defined with `start_from`)

- start_from:

  string indicating the pipeline step from which partial run should be
  launched

- selected_experiments:

  character vector with experiments for which pipeline should be run.
  This option works only for the pipeline being run partially (i.e. with
  `partial_run` flag set to `TRUE`)

## Value

MAE object

## Details

`runDrugResponseProcessingPipeline` is made up of 3 separate steps:

- "create_and_normalize_SE"

- "average_SE"

- "fit_SE"

For create_and_normalize_SE, this creates a SummarizedExperiment object
from a data.table, where the data.table contains treatments on rows, and
conditions on columns. A SummarizedExperiment object containing two
asssays is created: treated readouts will live in an assay called
`"RawTreated"`, and reference readouts live in an assay called
`"Controls"`. Subsequently, the treated and control elements will be
normalized to output two metrics:

For average_SE, take the normalized assay and average the nested
`DataFrame`s across unique`nested_identifiers`.

For fit_SE, take the averaged assay and fit curves to obtain metrics,
one set of metrics for each normalization type set.

Each experiment runs the steps of the group of its type, the `group`
field of its record in the experiment-type registry
([`gDRutils::get_experiment_type()`](https://gdrplatform.github.io/gDRutils/reference/get_experiment_type.html)):
combination data is fitted with `fit_SE.combinations`, the other groups
with `fit_SE`, and a type registered in a built-in group (single-agent,
combination or time-course) runs the steps of that group. A type in a
group of its own has no steps and stops with an error.

Each step records its settings in `metadata(se)$provenance`: create_SE
under `steps$create` (including the number of masked wells it dropped),
normalize_SE under `steps$normalize` (including how GR was computed for
each drug x cell line pair), average_SE under `steps$average`, and the
fit under `fits` (see
[`get_SE_provenance`](https://gdrplatform.github.io/gDRutils/reference/fit_provenance.html)).
Steps read back from intermediate files in a partial run keep what they
recorded when they were written.

Pipeline can be run partially with `partial_run` flag set to TRUE. The
`start_from` string defines the step from which the pipeline will be
launched. However, partial run of the pipeline is possible only if the
whole pipeline was launched at least once with defined `data_dir` and
intermediate data was saved as qs2 files into `data_dir`.

Time-course data is recognized by repeated readings of the same well on
a plate that also has a reading at exactly time zero and at least three
time points; a plate read repeatedly without a reading at time zero is
processed as end-point data, with a warning. Time-course data goes
through the same steps as the other types, for the windows given in
`periods`. Next to the `"LogFoldChange"` assay it gets the vehicle wells
in `"Controls"` and, as normalization types RV and GR, the values of
every window (`period`) in `"Normalized"`, `"Averaged"` and `"Metrics"`;
the duration stays the time key of `"RawTreated"`, `"Controls"` and
`"LogFoldChange"`. No value of a single frame is stored. Per well, the
RV of a window is the mean over the frames of the window of the readout
over the trimmed mean of the vehicle readouts of the same plate, cell
line and frame; frames without a vehicle reading are left out of the
mean, with a warning. The GR of a window is
`2^(slope / control slope) - 1`: the slope of the `LogFoldChange` over
the duration, in doublings per day, over all the frames of the window,
and the mean slope of the vehicle wells of the same plate, cell line and
window as control; it is `NA`, with a warning, for a well with fewer
than two frames in the window or without a positive control slope. The
values of replicate wells are averaged by `average_SE()`. The fit makes
one curve for each normalization type and window; in a combination arm,
a row of its own, the upper asymptote is the response of the row of the
partner alone (same cell line, normalization type and window), and a row
without a concentration above zero has no Metrics. `normalize_SE()`
upgrades a stored time-course SE made by gDRcore 1.11.10 or later. An SE
made before, which holds the duration in `rowData` instead of in the
nested data, is refused with an error of class
`"gDRcore_legacy_time_course_layout"`: rebuild it with `create_SE()`
from its raw data. The older growth-rate analysis of
[`fit_SE.timecourse`](https://gdrplatform.github.io/gDRcore/reference/fit_SE.timecourse.md)
is not changed.

Pipeline can be run for the selected experiments by changing the default
value of `selected_experiments` param. This scenario only works when
`partial_run` is enabled.

## Examples

``` r
d <- rep(seq(0.1, 0.9, 0.1), each = 4)
v <- rep(seq(0.1, 0.4, 0.1), 9)
df <- S4Vectors::DataFrame(
  Concentration = d,
  normalization_type = rep(c("GR", "RV"), length(v) * 2),
  x = rep(v, 2)
)
normalized <- BumpyMatrix::splitAsBumpyMatrix(row = 1, column = 1, x = df)

keys <- list(Trt = "Concentration")
assays <- list("Normalized" = normalized)
se <- SummarizedExperiment::SummarizedExperiment(assays = assays)
se <- gDRutils::set_SE_keys(se, keys)
se <- gDRutils::set_SE_identifiers(se, gDRutils::get_env_identifiers())
se1 <- average_SE(
  se,
  data_type = "single-agent",
  normalized_assay = "Normalized",
  averaged_assay = "Averaged"
)


td <- gDRimport::get_test_data()
l_tbl <- gDRimport::load_data(
  manifest_file = gDRimport::manifest_path(td),
  df_template_files = gDRimport::template_path(td),
  results_file = gDRimport::result_path(td)
)
#> INFO [2026-12-23 17:28:44] Manifest loaded successfully
#> INFO [2026-12-23 17:28:44] Reading Template_7daytreated.xlsx with load_templates_xlsx
#> INFO [2026-12-23 17:28:44] Reading Template_Untreated.xlsx with load_templates_xlsx
#> INFO [2026-12-23 17:28:44] Loading Template_7daytreated.xlsx
#> INFO [2026-12-23 17:28:44] Loading Template_Untreated.xlsx
#> INFO [2026-12-23 17:28:44] Templates loaded successfully!
#> INFO [2026-12-23 17:28:44] Reading file /home/runner/work/_temp/Library/gDRimport/extdata/data1/RawData_day0.xlsx, sheet Readout_0077vs0068_day7
#> New names:
#> • `` -> `...1`
#> • `` -> `...2`
#> • `` -> `...3`
#> • `` -> `...4`
#> • `` -> `...5`
#> • `` -> `...6`
#> • `` -> `...7`
#> • `` -> `...8`
#> • `` -> `...9`
#> • `` -> `...10`
#> • `` -> `...11`
#> • `` -> `...12`
#> • `` -> `...13`
#> • `` -> `...14`
#> • `` -> `...15`
#> • `` -> `...16`
#> • `` -> `...17`
#> • `` -> `...18`
#> • `` -> `...19`
#> • `` -> `...20`
#> • `` -> `...21`
#> • `` -> `...22`
#> • `` -> `...23`
#> • `` -> `...24`
#> • `` -> `...25`
#> INFO [2026-12-23 17:28:44] Plate 201904190a read; 384 wells
#> INFO [2026-12-23 17:28:44] Plate 201904190b read; 384 wells
#> INFO [2026-12-23 17:28:44] Plate 201904190c read; 384 wells
#> INFO [2026-12-23 17:28:44] Plate 201904190d read; 384 wells
#> INFO [2026-12-23 17:28:44] Plate 201904190e read; 384 wells
#> INFO [2026-12-23 17:28:44] Plate 201904190f read; 384 wells
#> INFO [2026-12-23 17:28:44] File done
#> INFO [2026-12-23 17:28:44] Reading file /home/runner/work/_temp/Library/gDRimport/extdata/data1/RawData_day7.xlsx, sheet Readout_0077vs0068_day7
#> New names:
#> • `` -> `...1`
#> • `` -> `...2`
#> • `` -> `...3`
#> • `` -> `...4`
#> • `` -> `...5`
#> • `` -> `...6`
#> • `` -> `...7`
#> • `` -> `...8`
#> • `` -> `...9`
#> • `` -> `...10`
#> • `` -> `...11`
#> • `` -> `...12`
#> • `` -> `...13`
#> • `` -> `...14`
#> • `` -> `...15`
#> • `` -> `...16`
#> • `` -> `...17`
#> • `` -> `...18`
#> • `` -> `...19`
#> • `` -> `...20`
#> • `` -> `...21`
#> • `` -> `...22`
#> • `` -> `...23`
#> • `` -> `...24`
#> • `` -> `...25`
#> INFO [2026-12-23 17:28:44] Plate 201904197a read; 384 wells
#> INFO [2026-12-23 17:28:44] Plate 201904197b read; 384 wells
#> INFO [2026-12-23 17:28:44] Plate 201904197c read; 384 wells
#> INFO [2026-12-23 17:28:44] Plate 201904197d read; 384 wells
#> INFO [2026-12-23 17:28:44] Plate 201904197e read; 384 wells
#> INFO [2026-12-23 17:28:44] Plate 201904197f read; 384 wells
#> INFO [2026-12-23 17:28:44] File done
#> INFO [2026-12-23 17:28:44] Concentration units resolved for 3 drug(s)
imported_data <- merge_data(
  l_tbl$manifest,
  l_tbl$treatments,
  l_tbl$data
)
#> INFO [2026-12-23 17:28:44] Merging data
#> INFO [2026-12-23 17:28:44] Merging the metadata (manifest and treatment files)
#> WARN [2026-12-23 17:28:44] 4608 well loaded, 768 wells discarded for lack of annotation,
#>     3840 data point selected
#> INFO [2026-12-23 17:28:44] No annotation package: cell line names are the identifiers and the other annotations are filled in, unless the input data give them
#> INFO [2026-12-23 17:28:44] No annotation package: drug names are the identifiers and the other annotations are filled in, unless the input data give them

se <- purrr::quietly(create_SE)(imported_data, data_type = "single-agent")


td <- gDRimport::get_test_data()
l_tbl <- gDRimport::load_data(
  manifest_file = gDRimport::manifest_path(td),
  df_template_files = gDRimport::template_path(td),
  results_file = gDRimport::result_path(td)
)
#> INFO [2026-12-23 17:28:44] Manifest loaded successfully
#> INFO [2026-12-23 17:28:44] Reading Template_7daytreated.xlsx with load_templates_xlsx
#> INFO [2026-12-23 17:28:44] Reading Template_Untreated.xlsx with load_templates_xlsx
#> INFO [2026-12-23 17:28:44] Loading Template_7daytreated.xlsx
#> INFO [2026-12-23 17:28:45] Loading Template_Untreated.xlsx
#> INFO [2026-12-23 17:28:45] Templates loaded successfully!
#> INFO [2026-12-23 17:28:45] Reading file /home/runner/work/_temp/Library/gDRimport/extdata/data1/RawData_day0.xlsx, sheet Readout_0077vs0068_day7
#> New names:
#> • `` -> `...1`
#> • `` -> `...2`
#> • `` -> `...3`
#> • `` -> `...4`
#> • `` -> `...5`
#> • `` -> `...6`
#> • `` -> `...7`
#> • `` -> `...8`
#> • `` -> `...9`
#> • `` -> `...10`
#> • `` -> `...11`
#> • `` -> `...12`
#> • `` -> `...13`
#> • `` -> `...14`
#> • `` -> `...15`
#> • `` -> `...16`
#> • `` -> `...17`
#> • `` -> `...18`
#> • `` -> `...19`
#> • `` -> `...20`
#> • `` -> `...21`
#> • `` -> `...22`
#> • `` -> `...23`
#> • `` -> `...24`
#> • `` -> `...25`
#> INFO [2026-12-23 17:28:45] Plate 201904190a read; 384 wells
#> INFO [2026-12-23 17:28:45] Plate 201904190b read; 384 wells
#> INFO [2026-12-23 17:28:45] Plate 201904190c read; 384 wells
#> INFO [2026-12-23 17:28:45] Plate 201904190d read; 384 wells
#> INFO [2026-12-23 17:28:45] Plate 201904190e read; 384 wells
#> INFO [2026-12-23 17:28:45] Plate 201904190f read; 384 wells
#> INFO [2026-12-23 17:28:45] File done
#> INFO [2026-12-23 17:28:45] Reading file /home/runner/work/_temp/Library/gDRimport/extdata/data1/RawData_day7.xlsx, sheet Readout_0077vs0068_day7
#> New names:
#> • `` -> `...1`
#> • `` -> `...2`
#> • `` -> `...3`
#> • `` -> `...4`
#> • `` -> `...5`
#> • `` -> `...6`
#> • `` -> `...7`
#> • `` -> `...8`
#> • `` -> `...9`
#> • `` -> `...10`
#> • `` -> `...11`
#> • `` -> `...12`
#> • `` -> `...13`
#> • `` -> `...14`
#> • `` -> `...15`
#> • `` -> `...16`
#> • `` -> `...17`
#> • `` -> `...18`
#> • `` -> `...19`
#> • `` -> `...20`
#> • `` -> `...21`
#> • `` -> `...22`
#> • `` -> `...23`
#> • `` -> `...24`
#> • `` -> `...25`
#> INFO [2026-12-23 17:28:45] Plate 201904197a read; 384 wells
#> INFO [2026-12-23 17:28:45] Plate 201904197b read; 384 wells
#> INFO [2026-12-23 17:28:45] Plate 201904197c read; 384 wells
#> INFO [2026-12-23 17:28:45] Plate 201904197d read; 384 wells
#> INFO [2026-12-23 17:28:45] Plate 201904197e read; 384 wells
#> INFO [2026-12-23 17:28:45] Plate 201904197f read; 384 wells
#> INFO [2026-12-23 17:28:45] File done
#> INFO [2026-12-23 17:28:45] Concentration units resolved for 3 drug(s)
imported_data <- merge_data(
  l_tbl$manifest,
  l_tbl$treatments,
  l_tbl$data
)
#> INFO [2026-12-23 17:28:45] Merging data
#> INFO [2026-12-23 17:28:45] Merging the metadata (manifest and treatment files)
#> WARN [2026-12-23 17:28:45] 4608 well loaded, 768 wells discarded for lack of annotation,
#>     3840 data point selected
#> INFO [2026-12-23 17:28:45] No annotation package: cell line names are the identifiers and the other annotations are filled in, unless the input data give them
#> INFO [2026-12-23 17:28:45] No annotation package: drug names are the identifiers and the other annotations are filled in, unless the input data give them

inl <- prepare_input(imported_data)
#> Warning: 'Plate' nested confounder(s) is/are not present in the data.
#>     Switching into 'Barcode' nested confounder(s).
se <- create_SE(
 inl$df_list[["single-agent"]],
 data_type = "single-agent",
 nested_confounders = inl$nested_confounders)

normalize_SE(se, data_type = "single-agent")
#> class: SummarizedExperiment 
#> dim: 3 6 
#> metadata(4): identifiers experiment_metadata Keys provenance
#> assays(3): RawTreated Controls Normalized
#> rownames(3): G00002_G00002_unknown_168 G00004_G00004_unknown_168
#>   G00011_G00011_unknown_168
#> rowData names(4): Gnumber DrugName drug_moa Duration
#> colnames(6): CL00011_CL00011_unknown_unknown_unknown_NA
#>   CL00012_CL00012_unknown_unknown_unknown_NA ...
#>   CL00015_CL00015_unknown_unknown_unknown_NA
#>   CL00018_CL00018_unknown_unknown_unknown_NA
#> colData names(6): clid CellLineName ... subtype ReferenceDivisionTime
p_dir <- file.path(tempdir(), "pcheck")
dir.create(p_dir)
td <- gDRimport::get_test_data()
l_tbl <- gDRimport::load_data(
  manifest_file = gDRimport::manifest_path(td),
  df_template_files = gDRimport::template_path(td),
  results_file = gDRimport::result_path(td)
)
#> INFO [2026-12-23 17:28:45] Manifest loaded successfully
#> INFO [2026-12-23 17:28:45] Reading Template_7daytreated.xlsx with load_templates_xlsx
#> INFO [2026-12-23 17:28:45] Reading Template_Untreated.xlsx with load_templates_xlsx
#> INFO [2026-12-23 17:28:45] Loading Template_7daytreated.xlsx
#> INFO [2026-12-23 17:28:45] Loading Template_Untreated.xlsx
#> INFO [2026-12-23 17:28:45] Templates loaded successfully!
#> INFO [2026-12-23 17:28:45] Reading file /home/runner/work/_temp/Library/gDRimport/extdata/data1/RawData_day0.xlsx, sheet Readout_0077vs0068_day7
#> New names:
#> • `` -> `...1`
#> • `` -> `...2`
#> • `` -> `...3`
#> • `` -> `...4`
#> • `` -> `...5`
#> • `` -> `...6`
#> • `` -> `...7`
#> • `` -> `...8`
#> • `` -> `...9`
#> • `` -> `...10`
#> • `` -> `...11`
#> • `` -> `...12`
#> • `` -> `...13`
#> • `` -> `...14`
#> • `` -> `...15`
#> • `` -> `...16`
#> • `` -> `...17`
#> • `` -> `...18`
#> • `` -> `...19`
#> • `` -> `...20`
#> • `` -> `...21`
#> • `` -> `...22`
#> • `` -> `...23`
#> • `` -> `...24`
#> • `` -> `...25`
#> INFO [2026-12-23 17:28:45] Plate 201904190a read; 384 wells
#> INFO [2026-12-23 17:28:45] Plate 201904190b read; 384 wells
#> INFO [2026-12-23 17:28:45] Plate 201904190c read; 384 wells
#> INFO [2026-12-23 17:28:45] Plate 201904190d read; 384 wells
#> INFO [2026-12-23 17:28:45] Plate 201904190e read; 384 wells
#> INFO [2026-12-23 17:28:45] Plate 201904190f read; 384 wells
#> INFO [2026-12-23 17:28:45] File done
#> INFO [2026-12-23 17:28:45] Reading file /home/runner/work/_temp/Library/gDRimport/extdata/data1/RawData_day7.xlsx, sheet Readout_0077vs0068_day7
#> New names:
#> • `` -> `...1`
#> • `` -> `...2`
#> • `` -> `...3`
#> • `` -> `...4`
#> • `` -> `...5`
#> • `` -> `...6`
#> • `` -> `...7`
#> • `` -> `...8`
#> • `` -> `...9`
#> • `` -> `...10`
#> • `` -> `...11`
#> • `` -> `...12`
#> • `` -> `...13`
#> • `` -> `...14`
#> • `` -> `...15`
#> • `` -> `...16`
#> • `` -> `...17`
#> • `` -> `...18`
#> • `` -> `...19`
#> • `` -> `...20`
#> • `` -> `...21`
#> • `` -> `...22`
#> • `` -> `...23`
#> • `` -> `...24`
#> • `` -> `...25`
#> INFO [2026-12-23 17:28:46] Plate 201904197a read; 384 wells
#> INFO [2026-12-23 17:28:46] Plate 201904197b read; 384 wells
#> INFO [2026-12-23 17:28:46] Plate 201904197c read; 384 wells
#> INFO [2026-12-23 17:28:46] Plate 201904197d read; 384 wells
#> INFO [2026-12-23 17:28:46] Plate 201904197e read; 384 wells
#> INFO [2026-12-23 17:28:46] Plate 201904197f read; 384 wells
#> INFO [2026-12-23 17:28:46] File done
#> INFO [2026-12-23 17:28:46] Concentration units resolved for 3 drug(s)
imported_data <- merge_data(
  l_tbl$manifest,
  l_tbl$treatments,
  l_tbl$data
)
#> INFO [2026-12-23 17:28:46] Merging data
#> INFO [2026-12-23 17:28:46] Merging the metadata (manifest and treatment files)
#> WARN [2026-12-23 17:28:46] 4608 well loaded, 768 wells discarded for lack of annotation,
#>     3840 data point selected
#> INFO [2026-12-23 17:28:46] No annotation package: cell line names are the identifiers and the other annotations are filled in, unless the input data give them
#> INFO [2026-12-23 17:28:46] No annotation package: drug names are the identifiers and the other annotations are filled in, unless the input data give them
runDrugResponseProcessingPipeline(
  imported_data,
  data_dir = p_dir
)
#> Warning: 'Plate' nested confounder(s) is/are not present in the data.
#>     Switching into 'Barcode' nested confounder(s).
#> Processing combination
#> Warning: mapping original concentration '0.00457247142398638' to '0.00437'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> mapping original concentration '0.00457247142398638' to '0.00437'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> NaNs produced
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> mapping original concentration '0.00457247142398638' to '0.00437'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> NaNs produced
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> NaNs produced
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> NaNs produced
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> mapping original concentration '0.00457247142398638' to '0.00437'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> NaNs produced
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> mapping original concentration '0.00457247142398638' to '0.00437'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> NaNs produced
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> mapping original concentration '0.00457247142398638' to '0.00437'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> mapping original concentration '0.00457247142398638' to '0.00437'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> NaNs produced
#> NaNs produced
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> NaNs produced
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> mapping original concentration '0.00457247142398638' to '0.00437'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> NaNs produced
#> NaNs produced
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> NaNs produced
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> NaNs produced
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> NaNs produced
#> mapping original concentration '0.00457247142398638' to '0.00437'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> mapping original concentration '0.00457247142398638' to '0.00437'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> mapping original concentration '0.00457247142398638' to '0.00437'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> NaNs produced
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> NaNs produced
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> NaNs produced
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> mapping original concentration '0.00457247142398638' to '0.00437'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> mapping original concentration '0.00457247142398638' to '0.00437'
#> mapping original concentration '0.00457247142398638' to '0.00437'
#> mapping original concentration '0.00457247142398638' to '0.00437'
#> mapping original concentration '0.00457247142398638' to '0.00437'
#> mapping original concentration '0.00457247142398638' to '0.00437'
#> mapping original concentration '0.00457247142398638' to '0.00437'
#> mapping original concentration '0.00457247142398638' to '0.00437'
#> mapping original concentration '0.00457247142398638' to '0.00437'
#> mapping original concentration '0.00457247142398638' to '0.00437'
#> mapping original concentration '0.00457247142398638' to '0.00437'
#> mapping original concentration '0.00457247142398638' to '0.00437'
#> mapping original concentration '0.00457247142398638' to '0.00437'
#> mapping original concentration '0.00457247142398638' to '0.00437'
#> mapping original concentration '0.00457247142398638' to '0.00437'
#> mapping original concentration '0.00457247142398638' to '0.00437'
#> mapping original concentration '0.00457247142398638' to '0.00437'
#> mapping original concentration '0.00457247142398638' to '0.00437'
#> mapping original concentration '0.00457247142398638' to '0.00437'
#> mapping original concentration '0.00457247142398638' to '0.00437'
#> mapping original concentration '0.00457247142398638' to '0.00437'
#> mapping original concentration '0.00457247142398638' to '0.00437'
#> mapping original concentration '0.00457247142398638' to '0.00437'
#> mapping original concentration '0.00457247142398638' to '0.00437'
#> mapping original concentration '0.00457247142398638' to '0.00437'
#> mapping original concentration '0.00457247142398638' to '0.00437'
#> mapping original concentration '0.00457247142398638' to '0.00437'
#> mapping original concentration '0.00457247142398638' to '0.00437'
#> mapping original concentration '0.00457247142398638' to '0.00437'
#> mapping original concentration '0.00457247142398638' to '0.00437'
#> mapping original concentration '0.00457247142398638' to '0.00437'
#> mapping orig
#> Processing single-agent
#> Warning: method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> NaNs produced
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> NaNs produced
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
#> method L-BFGS-B uses 'factr' (and 'pgtol') instead of 'reltol' and 'abstol'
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
