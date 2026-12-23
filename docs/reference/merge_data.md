# merge_data

Merge all the input data into a single data.table

## Usage

``` r
merge_data(
  manifest,
  treatments,
  data,
  cell_line_annotation = NULL,
  drug_annotation = NULL
)
```

## Arguments

- manifest:

  a data.table with a manifest info

- treatments:

  a data.table with a treaatments info

- data:

  a data.table with a raw data info

- cell_line_annotation:

  optional data.table with cell line annotations; if NULL (default),
  they are read with
  [`get_cell_line_annotation()`](https://gdrplatform.github.io/gDRcore/reference/get_cell_line_annotation.md)

- drug_annotation:

  optional data.table with drug annotations; if NULL (default), they are
  read with
  [`get_drug_annotation()`](https://gdrplatform.github.io/gDRcore/reference/get_drug_annotation.md)

## Value

a data.table with merged data and metadata.

## Examples

``` r
td <- gDRimport::get_test_data()
l_tbl <- gDRimport::load_data(
  manifest_file = gDRimport::manifest_path(td),
  df_template_files = gDRimport::template_path(td),
  results_file = gDRimport::result_path(td)
)
#> INFO [2026-12-23 17:28:33] Manifest loaded successfully
#> INFO [2026-12-23 17:28:33] Reading Template_7daytreated.xlsx with load_templates_xlsx
#> INFO [2026-12-23 17:28:33] Reading Template_Untreated.xlsx with load_templates_xlsx
#> INFO [2026-12-23 17:28:33] Loading Template_7daytreated.xlsx
#> INFO [2026-12-23 17:28:33] Loading Template_Untreated.xlsx
#> INFO [2026-12-23 17:28:33] Templates loaded successfully!
#> INFO [2026-12-23 17:28:33] Reading file /home/runner/work/_temp/Library/gDRimport/extdata/data1/RawData_day0.xlsx, sheet Readout_0077vs0068_day7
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
#> INFO [2026-12-23 17:28:33] Plate 201904190a read; 384 wells
#> INFO [2026-12-23 17:28:33] Plate 201904190b read; 384 wells
#> INFO [2026-12-23 17:28:33] Plate 201904190c read; 384 wells
#> INFO [2026-12-23 17:28:33] Plate 201904190d read; 384 wells
#> INFO [2026-12-23 17:28:33] Plate 201904190e read; 384 wells
#> INFO [2026-12-23 17:28:33] Plate 201904190f read; 384 wells
#> INFO [2026-12-23 17:28:33] File done
#> INFO [2026-12-23 17:28:33] Reading file /home/runner/work/_temp/Library/gDRimport/extdata/data1/RawData_day7.xlsx, sheet Readout_0077vs0068_day7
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
#> INFO [2026-12-23 17:28:33] Plate 201904197a read; 384 wells
#> INFO [2026-12-23 17:28:33] Plate 201904197b read; 384 wells
#> INFO [2026-12-23 17:28:33] Plate 201904197c read; 384 wells
#> INFO [2026-12-23 17:28:33] Plate 201904197d read; 384 wells
#> INFO [2026-12-23 17:28:33] Plate 201904197e read; 384 wells
#> INFO [2026-12-23 17:28:33] Plate 201904197f read; 384 wells
#> INFO [2026-12-23 17:28:33] File done
#> INFO [2026-12-23 17:28:33] Concentration units resolved for 3 drug(s)
merge_data(
  l_tbl$manifest,
  l_tbl$treatments,
  l_tbl$data
)
#> INFO [2026-12-23 17:28:33] Merging data
#> INFO [2026-12-23 17:28:33] Merging the metadata (manifest and treatment files)
#> WARN [2026-12-23 17:28:33] 4608 well loaded, 768 wells discarded for lack of annotation,
#>     3840 data point selected
#> INFO [2026-12-23 17:28:33] No annotation package: cell line names are the identifiers and the other annotations are filled in, unless the input data give them
#> INFO [2026-12-23 17:28:33] No annotation package: drug names are the identifiers and the other annotations are filled in, unless the input data give them
#>       CellLineName  Tissue Duration DrugName Concentration DrugName_2
#>             <char>  <char>    <num>   <char>         <num>     <char>
#>    1:      CL00011 unknown        0  vehicle             0    vehicle
#>    2:      CL00011 unknown        0  vehicle             0    vehicle
#>    3:      CL00011 unknown        0  vehicle             0    vehicle
#>    4:      CL00011 unknown        0  vehicle             0    vehicle
#>    5:      CL00011 unknown        0  vehicle             0    vehicle
#>   ---                                                                
#> 3836:      CL00018 unknown      168  vehicle             0    vehicle
#> 3837:      CL00018 unknown      168  vehicle             0    vehicle
#> 3838:      CL00018 unknown      168  vehicle             0    vehicle
#> 3839:      CL00018 unknown      168  vehicle             0    vehicle
#> 3840:      CL00018 unknown      168  vehicle             0    vehicle
#>       Concentration_2 drug_moa drug_moa_2 parental_identifier subtype
#>                 <num>   <char>     <char>              <char>  <char>
#>    1:               0  vehicle    vehicle             unknown unknown
#>    2:               0  vehicle    vehicle             unknown unknown
#>    3:               0  vehicle    vehicle             unknown unknown
#>    4:               0  vehicle    vehicle             unknown unknown
#>    5:               0  vehicle    vehicle             unknown unknown
#>   ---                                                                
#> 3836:               0  vehicle    vehicle             unknown unknown
#> 3837:               0  vehicle    vehicle             unknown unknown
#> 3838:               0  vehicle    vehicle             unknown unknown
#> 3839:               0  vehicle    vehicle             unknown unknown
#> 3840:               0  vehicle    vehicle             unknown unknown
#>          Barcode                  Template ReadoutValue BackgroundValue
#>           <char>                    <char>        <num>           <num>
#>    1: 201904190a   Template_Untreated.xlsx        91452             570
#>    2: 201904190a   Template_Untreated.xlsx       126448             570
#>    3: 201904190a   Template_Untreated.xlsx        91461             570
#>    4: 201904190a   Template_Untreated.xlsx       126449             570
#>    5: 201904190a   Template_Untreated.xlsx        91459             570
#>   ---                                                                  
#> 3836: 201904197f Template_7daytreated.xlsx       788743             395
#> 3837: 201904197f Template_7daytreated.xlsx       359748             395
#> 3838: 201904197f Template_7daytreated.xlsx       405491             395
#> 3839: 201904197f Template_7daytreated.xlsx       575063             395
#> 3840: 201904197f Template_7daytreated.xlsx       854686             395
#>       ReferenceDivisionTime    clid Gnumber Gnumber_2 WellRow WellColumn
#>                       <num>  <char>  <char>    <char>  <char>     <char>
#>    1:                    NA CL00011 vehicle   vehicle       A          3
#>    2:                    NA CL00011 vehicle   vehicle       B          3
#>    3:                    NA CL00011 vehicle   vehicle       C          3
#>    4:                    NA CL00011 vehicle   vehicle       D          3
#>    5:                    NA CL00011 vehicle   vehicle       E          3
#>   ---                                                                   
#> 3836:                    NA CL00018 vehicle   vehicle       D         22
#> 3837:                    NA CL00018 vehicle   vehicle       I         22
#> 3838:                    NA CL00018 vehicle   vehicle       J         22
#> 3839:                    NA CL00018 vehicle   vehicle       K         22
#> 3840:                    NA CL00018 vehicle   vehicle       L         22
```
