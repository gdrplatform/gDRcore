# Layout of one drug pair and cell line

Layout of one drug pair and cell line

## Usage

``` r
.pair_layout(conc_1, conc_2)
```

## Arguments

- conc_1:

  numeric vector with the concentrations of drug 1 in the wells with
  both drugs

- conc_2:

  numeric vector with the concentrations of drug 2 in the same wells

## Value

string with the layout of
[`gDRutils::get_combo_layout()`](https://gdrplatform.github.io/gDRutils/reference/get_combo_layout.html):
`"matrix"`, `"cotreatment"` or `"codilution"`; `NA` without wells with
both drugs
