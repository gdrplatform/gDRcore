# Put the annotation of the input data over an annotation table

For each cell line or drug, a value that the input data give replaces
the value of the annotation table, and an identifier the table lacks
gets a row with the input values, its identifier as name and `fill` for
the other annotations. A name that differs from the one in the
annotation table is logged.

## Usage

``` r
prefer_input_annotation(annotation, input, type, fill = "unknown")
```

## Arguments

- annotation:

  data.table with cell line or drug annotations

- input:

  data.table returned by
  [`input_annotation()`](https://gdrplatform.github.io/gDRcore/reference/input_annotation.md),
  or `NULL`

- type:

  string, `"cell_line"` or `"drug"`

- fill:

  string indicating how unknown annotations are filled

## Value

data.table with the annotation
