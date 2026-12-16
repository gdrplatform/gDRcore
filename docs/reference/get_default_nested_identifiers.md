# Get default nested identifiers

Get default nested identifiers

## Usage

``` r
get_default_nested_identifiers(x, data_model = NULL)

# S3 method for class 'data.table'
get_default_nested_identifiers(x, data_model = NULL)

# S3 method for class 'SummarizedExperiment'
get_default_nested_identifiers(x, data_model = NULL)
```

## Arguments

- x:

  data.table with raw data or `SummarizedExperiment` object with gDR
  assays

- data_model:

  data model (experiment group), for example single-agent vs combination

## Value

vector of nested identifiers

## Details

The nested identifiers of a data model are the nested roles of its
record in the experiment-type registry
([`gDRutils::get_experiment_type()`](https://gdrplatform.github.io/gDRutils/reference/get_experiment_type.html)),
resolved to column names: those of the session for a `data.table`, those
stored in the object for a `SummarizedExperiment`.

## Examples

``` r
get_default_nested_identifiers(data.table::data.table())
#> $`single-agent`
#> [1] "Concentration"
#> 
#> $combination
#> [1] "Concentration"   "Concentration_2"
#> 
#> $`time-course`
#> [1] "Concentration" "Duration"     
#> 
```
