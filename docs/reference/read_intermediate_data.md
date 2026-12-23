# Read the SummarizedExperiment saved after a pipeline step

Run with `data_dir`,
[`runDrugResponseProcessingPipeline`](https://gdrplatform.github.io/gDRcore/reference/runDrugResponseProcessingPipelineFxns.md)
saves the SummarizedExperiment of every experiment after every step as
`<data_dir>/<experiment>__<step>.qs2`. This reads one of them back.

## Usage

``` r
read_intermediate_data(path, step, experiment)
```

## Arguments

- path:

  string with the directory passed as `data_dir`

- step:

  string with the step name: `"create_SE"`, `"normalize_SE"`,
  `"average_SE"` or `"fit_SE"`

- experiment:

  string with the experiment name, e.g. `"single-agent"`

## Value

SummarizedExperiment

## Examples

``` r
p_dir <- file.path(tempdir(), "read_step")
dir.create(p_dir)
td <- gDRimport::get_test_data()
l_tbl <- gDRimport::load_data(
  manifest_file = gDRimport::manifest_path(td),
  df_template_files = gDRimport::template_path(td),
  results_file = gDRimport::result_path(td)
)
#> INFO [2026-12-23 17:28:39] Manifest loaded successfully
#> INFO [2026-12-23 17:28:39] Reading Template_7daytreated.xlsx with load_templates_xlsx
#> INFO [2026-12-23 17:28:39] Reading Template_Untreated.xlsx with load_templates_xlsx
#> INFO [2026-12-23 17:28:39] Loading Template_7daytreated.xlsx
#> INFO [2026-12-23 17:28:40] Loading Template_Untreated.xlsx
#> INFO [2026-12-23 17:28:40] Templates loaded successfully!
#> INFO [2026-12-23 17:28:40] Reading file /home/runner/work/_temp/Library/gDRimport/extdata/data1/RawData_day0.xlsx, sheet Readout_0077vs0068_day7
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
#> INFO [2026-12-23 17:28:40] Plate 201904190a read; 384 wells
#> INFO [2026-12-23 17:28:40] Plate 201904190b read; 384 wells
#> INFO [2026-12-23 17:28:40] Plate 201904190c read; 384 wells
#> INFO [2026-12-23 17:28:40] Plate 201904190d read; 384 wells
#> INFO [2026-12-23 17:28:40] Plate 201904190e read; 384 wells
#> INFO [2026-12-23 17:28:40] Plate 201904190f read; 384 wells
#> INFO [2026-12-23 17:28:40] File done
#> INFO [2026-12-23 17:28:40] Reading file /home/runner/work/_temp/Library/gDRimport/extdata/data1/RawData_day7.xlsx, sheet Readout_0077vs0068_day7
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
#> INFO [2026-12-23 17:28:40] Plate 201904197a read; 384 wells
#> INFO [2026-12-23 17:28:40] Plate 201904197b read; 384 wells
#> INFO [2026-12-23 17:28:40] Plate 201904197c read; 384 wells
#> INFO [2026-12-23 17:28:40] Plate 201904197d read; 384 wells
#> INFO [2026-12-23 17:28:40] Plate 201904197e read; 384 wells
#> INFO [2026-12-23 17:28:40] Plate 201904197f read; 384 wells
#> INFO [2026-12-23 17:28:40] File done
#> INFO [2026-12-23 17:28:40] Concentration units resolved for 3 drug(s)
imported_data <- merge_data(l_tbl$manifest, l_tbl$treatments, l_tbl$data)
#> INFO [2026-12-23 17:28:40] Merging data
#> INFO [2026-12-23 17:28:40] Merging the metadata (manifest and treatment files)
#> WARN [2026-12-23 17:28:40] 4608 well loaded, 768 wells discarded for lack of annotation,
#>     3840 data point selected
#> INFO [2026-12-23 17:28:40] No annotation package: cell line names are the identifiers and the other annotations are filled in, unless the input data give them
#> INFO [2026-12-23 17:28:40] No annotation package: drug names are the identifiers and the other annotations are filled in, unless the input data give them
mae <- runDrugResponseProcessingPipeline(imported_data, data_dir = p_dir)
#> Warning: 'Plate' nested confounder(s) is/are not present in the data.
#>     Switching into 'Barcode' nested confounder(s).
#> Processing combination
#> Loading required namespace: testthat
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
read_intermediate_data(p_dir, "normalize_SE", "single-agent")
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
```
