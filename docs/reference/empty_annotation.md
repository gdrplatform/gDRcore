# Empty annotation table

Empty annotation table

## Usage

``` r
empty_annotation(type)
```

## Arguments

- type:

  string, `"cell_line"` or `"drug"`

## Value

data.table with no rows and the annotation columns, in the order used by
[`get_cell_line_annotation()`](https://gdrplatform.github.io/gDRcore/reference/get_cell_line_annotation.md)
and
[`get_drug_annotation()`](https://gdrplatform.github.io/gDRcore/reference/get_drug_annotation.md)
