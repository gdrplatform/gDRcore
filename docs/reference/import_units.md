# Carry the concentration units of an import in its record

The unit of each drug is resolved at import (see
[`gDRimport::resolve_concentration_units()`](https://gdrplatform.github.io/gDRimport/reference/resolve_concentration_units.html))
and travels with the table in the import record, the `gDR_import`
attribute that
[`merge_data()`](https://gdrplatform.github.io/gDRcore/reference/merge_data.md)
and the annotation functions keep. `set_import_units()` puts the units
into that record, in the element `units`, and `warn_assumed_units()`
warns once for the drugs whose unit was assumed.
[`create_SE()`](https://gdrplatform.github.io/gDRcore/reference/runDrugResponseProcessingPipelineFxns.md)
stores the units in each experiment with
[`gDRutils::set_drug_units()`](https://gdrplatform.github.io/gDRutils/reference/drug_units.html),
and the import step of the provenance of the experiment
(`provenance$steps$import`) keeps the table, with the level at which
each unit was given. A drug without an entry is stored as uM with the
source `assumed`. A table without `units` stores no record: the object
is read like one stored before units were recorded, and
[`gDRutils::get_drug_units()`](https://gdrplatform.github.io/gDRutils/reference/drug_units.html)
warns that the unit is assumed.

## Usage

``` r
set_import_units(x, units)

warn_assumed_units(x)
```

## Arguments

- x:

  a `data.table` with a `gDR_import` record (a table that
  [`merge_data()`](https://gdrplatform.github.io/gDRcore/reference/merge_data.md)
  or `gDR::import_data()` returned), or any `data.table` (the record is
  then created).

- units:

  `NULL` (the table keeps no units) or a table with one row per drug and
  the columns `drug` (the value of the drug identifier), `unit`,
  `source` (`declared`, `read`, `converted` or `assumed`) and `level`
  (where the unit was given, for example `well`, `drug_table`, `plate`,
  `run` or `assumed`), and optionally `converted_from`; as returned in
  the element `units` of
  [`gDRimport::load_data()`](https://gdrplatform.github.io/gDRimport/reference/load_data.html).

## Value

`set_import_units()`: `x`, with the record updated. The table is changed
by reference, as
[`data.table::setattr()`](https://rdrr.io/pkg/data.table/man/setattr.html)
does. `warn_assumed_units()`: `x`, with the record marked as warned,
invisibly.

## Details

`warn_assumed_units()` gives one warning of the class
`gDR_units_assumed`, which names the drugs (at most ten, then the number
of the others), says what was assumed and how to silence the warning:
give the unit per well, per drug, per plate or by argument. A table
whose units are all declared or read gives no warning. The warning is
given once for an import: the record is marked, and neither a second
call nor
[`runDrugResponseProcessingPipeline`](https://gdrplatform.github.io/gDRcore/reference/runDrugResponseProcessingPipelineFxns.md)
warns again for a marked record. A table without `units` in its record
is not warned about (the data does not say how it was imported), and
neither is a table that has been marked.

## Examples

``` r
dt <- data.table::data.table(Gnumber = "G1", Concentration = 1)
units <- data.frame(drug = "G1", unit = "nM", source = "declared", level = "run")
dt <- set_import_units(dt, units)
attr(dt, "gDR_import")$units
#>   drug unit   source level
#> 1   G1   nM declared   run
dt <- warn_assumed_units(dt)
```
