# Annotation given in the input data

Collects the annotation that the input data carry for each cell line or
drug: the annotation columns present in the data, without empty values
(`NA`, `""` or `fill`). Drugs are collected from every drug position
(`Gnumber`, `Gnumber_2`, `Gnumber_3`) without the batch, and the
untreated tags are left out. When an identifier has more than one value
in a column, the first is kept with a warning.

## Usage

``` r
input_annotation(data, type, fill = "unknown")
```

## Arguments

- data:

  data.table with the input data

- type:

  string, `"cell_line"` or `"drug"`

- fill:

  string used for unknown annotation, which counts as empty

## Value

data.table with the identifier and the annotation columns found in the
data, one row per identifier, or `NULL` if the data carry no annotation
