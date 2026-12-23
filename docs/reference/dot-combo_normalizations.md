# Keep the normalizations that the combination steps can compute

Warns, naming them, about the normalizations that a combination step has
no formula for (see `.COMBO_NORMALIZATIONS`); they are not computed.
When none of the requested ones is left, it stops with a message that
names them and the experiment type, instead of passing an empty
selection to the step.

## Usage

``` r
.combo_normalizations(normalization_types, step, experiment_type = NULL)
```

## Arguments

- normalization_types:

  character vector of normalization ids

- step:

  string; the step, for the message

- experiment_type:

  string with the experiment type the normalizations come from, for the
  message, or `NULL`

## Value

`normalization_types` without the ones the step cannot compute
