# Transform se into raw_data

The SE is first standardized, so the raw data uses the default
identifiers also when the SE was built with custom ones. The session
identifiers are the same after the call as before.

## Usage

``` r
convert_se_to_raw_data(se)
```

## Arguments

- se:

  SummarizedExperiment object with "RawTreated" and "Controls" assays

## Value

data.table with raw data

## Details

A reading that is both a treated well and a control comes back from both
assays: the vehicle wells of a time-course SE are rows of `"RawTreated"`
and are also stored in `"Controls"`, once for every row of the SE. Use
[`convert_mae_to_raw_data`](https://gdrplatform.github.io/gDRcore/reference/convert_mae_to_raw_data.md),
which keeps one record per `record_id`, to get each reading once.

The concentration units that the experiment records (see
[`set_import_units`](https://gdrplatform.github.io/gDRcore/reference/import_units.md))
are put into the `gDR_import` record of the returned table, so that
[`runDrugResponseProcessingPipeline`](https://gdrplatform.github.io/gDRcore/reference/runDrugResponseProcessingPipelineFxns.md)
on it stores them again. An object without a record, one stored before
units were recorded, gives a table without `units`.

## Examples

``` r
mae <- gDRutils::get_synthetic_data("finalMAE_small")
se <- mae[[1]]
convert_se_to_raw_data(se)
#>       Barcode Concentration BackgroundValue record_id ReadoutValue Gnumber
#>        <char>         <num>           <num>     <int>        <num>  <char>
#>    1: plate_1   0.001000000               0       601         93.5  G00002
#>    2: plate_2   0.001000000               0       701         92.0  G00002
#>    3: plate_3   0.001000000               0       801         91.2  G00002
#>    4: plate_1   0.003162278               0       901         74.8  G00002
#>    5: plate_2   0.003162278               0      1001         74.3  G00002
#>   ---                                                                     
#> 8696: plate_3   0.000000000               0       560        104.6 vehicle
#> 8697: plate_3   0.000000000               0       570        104.7 vehicle
#> 8698: plate_3   0.000000000               0       580         98.9 vehicle
#> 8699: plate_3   0.000000000               0       590         98.9 vehicle
#> 8700: plate_3   0.000000000               0       600        100.1 vehicle
#>       DrugName drug_moa Duration    clid CellLineName   Tissue
#>         <char>   <char>    <num>  <char>       <char>   <char>
#>    1: drug_002    moa_A       72 CL00011  cellline_BA tissue_x
#>    2: drug_002    moa_A       72 CL00011  cellline_BA tissue_x
#>    3: drug_002    moa_A       72 CL00011  cellline_BA tissue_x
#>    4: drug_002    moa_A       72 CL00011  cellline_BA tissue_x
#>    5: drug_002    moa_A       72 CL00011  cellline_BA tissue_x
#>   ---                                                         
#> 8696:  vehicle  vehicle       72 CL00020  cellline_KB tissue_z
#> 8697:  vehicle  vehicle       72 CL00020  cellline_KB tissue_z
#> 8698:  vehicle  vehicle       72 CL00020  cellline_KB tissue_z
#> 8699:  vehicle  vehicle       72 CL00020  cellline_KB tissue_z
#> 8700:  vehicle  vehicle       72 CL00020  cellline_KB tissue_z
#>       ReferenceDivisionTime
#>                       <num>
#>    1:                    26
#>    2:                    26
#>    3:                    26
#>    4:                    26
#>    5:                    26
#>   ---                      
#> 8696:                    62
#> 8697:                    62
#> 8698:                    62
#> 8699:                    62
#> 8700:                    62
```
