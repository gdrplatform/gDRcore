# Read the annotation

Reads the cell line or drug annotation from an annotation package. The
optional default annotation package provides the functions
`get_cell_line_annotations()` and `get_drug_annotations()`; any other
package provides the file `fname` in its `annotation_data` directory.
Without a package, returns an empty table with the annotation columns,
which the callers fill from the identifiers in the data.

## Usage

``` r
read_annotation(annotation_package, type, fname, ids = NULL)
```

## Arguments

- annotation_package:

  string with the package name, or `NULL` for no package

- type:

  string, `"cell_line"` or `"drug"`

- fname:

  string with the name of the annotation file

- ids:

  character vector of cell line identifiers, passed to the optional
  default annotation package

## Value

data.table with the annotation
