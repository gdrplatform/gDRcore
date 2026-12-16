# Default annotation package

Returns the option `gDRcore.annotation_package` if set, otherwise the
optional default annotation package if installed, otherwise `NULL`,
which means no annotation package.

## Usage

``` r
get_default_annotation_package()
```

## Value

string with the package name or `NULL`
