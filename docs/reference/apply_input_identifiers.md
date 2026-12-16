# Rename the identifier columns of an input table to the gDR defaults

Takes a long table whose identifier columns carry the user's own names
and renames them to the default gDR names (see
[`get_default_identifiers`](https://gdrplatform.github.io/gDRutils/reference/get_default_identifiers.html)),
so that the pipeline and every object it creates use one set of column
names. The mapping is kept as the `"gDR_input_identifiers"` attribute of
the table, from which
[`create_SE()`](https://gdrplatform.github.io/gDRcore/reference/runDrugResponseProcessingPipelineFxns.md)
stores it in `metadata(se)$input_identifiers`, so that the results can
later be exported or labelled under the user's names; nothing reads it
yet.

## Usage

``` r
apply_input_identifiers(x, input_identifiers)
```

## Arguments

- x:

  data.table with drug response data.

- input_identifiers:

  named character vector; the names are the columns of `x`, the values
  the gDR identifiers they hold, e.g.
  `c(Compound = "drug_name", Hours = "duration")`.

## Value

`x` with the mapped columns renamed to the default gDR names and the
mapping in the `"gDR_input_identifiers"` attribute.

## Details

`barcode` and `template`, which accept several column names, are renamed
to the first of them (`"Barcode"`, `"Template"`). The well position
columns and the untreated tags (values, not columns) are not mapped:
name the columns `WellRow` and `WellColumn`, and set custom untreated
tags with
[`set_env_identifier`](https://gdrplatform.github.io/gDRutils/reference/identifiers.html).

Custom column names set in the session with
[`set_env_identifier`](https://gdrplatform.github.io/gDRutils/reference/identifiers.html)
still work but are the legacy route. An identifier cannot be given both
ways: the function stops if the session holds a custom name for an
identifier it maps.

## Examples

``` r
dt <- data.table::data.table(Compound = "drug_001", Hours = 72)
dt <- apply_input_identifiers(dt, c(Compound = "drug", Hours = "duration"))
names(dt)
#> [1] "Gnumber"  "Duration"
attr(dt, "gDR_input_identifiers")
#> $Compound
#> [1] "drug"
#> 
#> $Hours
#> [1] "duration"
#> 
```
