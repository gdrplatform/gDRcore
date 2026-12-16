# Detect model of data from experiment name

The data model is the group of the record of the experiment type in the
experiment-type registry, see
[`gDRutils::get_experiment_type()`](https://gdrplatform.github.io/gDRutils/reference/get_experiment_type.html):
the co-dilution experiment, for example, follows the single-agent data
model.

## Usage

``` r
# S3 method for class 'character'
data_model(x)
```

## Arguments

- x:

  string with experiment name

## Value

string with the data model (the experiment group) of the experiment:
single-agent, combination or time-course for the built-in experiments
