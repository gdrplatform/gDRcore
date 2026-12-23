# Resolve the normalizations a step works on

`NULL` stands for the normalizations that the record of `data_type`
declares. A value that the record does not declare stops with its name,
so a typo or a normalization of another type is not dropped without a
word.

## Usage

``` r
.resolve_normalizations(
  normalization_types,
  data_type,
  arg = "normalization_types"
)
```

## Arguments

- normalization_types:

  character vector, or `NULL` for the declared ones

- data_type:

  string; the name or key of the experiment type

- arg:

  string; the name of the argument, for the message

## Value

character vector of normalization ids
