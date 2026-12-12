# Two checks of the experiment-type registry, each returning one sentence per disagreement, so that a
# failing test says which copy to fix. They read their inputs as arguments, so that a test can hand them
# a broken copy and check that they notice.
#
# Mirrored in the other package: gDRutils and gDRcore carry the same file,
# tests/testthat/helper-experiment_type_consistency.R; change both together.
#
# A type is described in several places: the record of the registry (get_experiment_types()), the
# fit-profile registry, the identifier list that names the roles a record nests by, and the experiment
# names that the MAE JSON schema accepts.
#
# The structural check, experiment_type_violations, is always on. For every record: the nested roles are
# identifier roles; the required assays are declared; the fit profiles it names exist, nest by identifier
# roles that the record nests by, read an assay the record declares and slice only by normalizations it
# declares; the schema enum lists the type. The two assay rules have an exception that a record names in
# invariant_exceptions. It reads no object and names no type: what to expect comes from the records.
#   records       the records to check, as get_experiment_types() returns them
#   profiles      the fit profiles, as get_fit_profiles() returns them
#   roles         the valid identifier roles: the keys of the identifier list
#   schema_enum   the experiment names the MAE JSON schema accepts
#
# The check against objects, experiment_object_violations, is opt-in because it needs data outside the
# package (see helper-regression_gate.R for how to switch the opt-in tests on). The objects hold the
# declared assays (all the required ones and no undeclared one), the declared Metrics columns and the
# declared normalizations.
#   observed      what the objects hold, by experiment name: a list with one entry per object, each
#                 holding assays (the assay names), metrics (the column names of the Metrics assay, or NULL)
#                 and normalizations (the normalization_type values of the object, or NULL)
#   unobserved    the types that no object shows and that are not checked here (a type that is neither
#                 observed nor named here is a violation: every type needs an object that shows it)

# a character vector that a closure can append to (the linter does not allow a superassignment)
.violations_collector <- function() {
  found <- new.env(parent = emptyenv())
  found$out <- character(0)
  list(add = function(nm, ...) found$out <- c(found$out, paste0(nm, ": ", paste0(...))),
       get = function() found$out)
}

.declared_assays <- function(rec) unlist(rec[["assays"]], use.names = FALSE)

experiment_type_violations <- function(records, profiles, roles, schema_enum) {
  v <- .violations_collector()
  for (nm in names(records)) {
    rec <- records[[nm]]
    nested <- as.character(rec[["nested_roles"]])
    declared <- .declared_assays(rec)
    declared_norms <- vapply(rec[["normalizations"]], function(n) n[["id"]], character(1))
    excused <- as.character(rec[["invariant_exceptions"]])

    bad <- setdiff(nested, roles)
    if (length(bad)) v$add(nm, "the nested roles ", toString(bad), " are not identifier roles")

    lost <- setdiff(as.character(rec[["required_assays"]]), declared)
    if (length(lost) && !"required_assays_subset_of_assays" %in% excused) {
      v$add(nm, "the record requires ", toString(lost), ", which it does not declare as assays")
    }

    for (p in rec[["fit_profiles"]]) {
      if (!p %in% names(profiles)) {
        v$add(nm, "the fit profile '", p, "' does not exist (fit profiles: ", toString(names(profiles)), ")")
        next
      }
      prof <- profiles[[p]]
      cols <- as.character(prof[["nested_cols"]])
      # the profile nests by roles, and by roles that the record nests by
      bad <- setdiff(cols, roles)
      if (length(bad)) {
        v$add(nm, "the fit profile '", p, "' nests by ", toString(bad), ", which is not an identifier role")
      }
      lost <- setdiff(setdiff(cols, bad), nested)
      if (length(lost)) {
        v$add(nm, "the fit profile '", p, "' nests by ", toString(lost), ", which the record does not nest by (",
              toString(nested), ")")
      }
      # the profile reads an assay of the record
      input <- as.character(prof[["input_assay"]])
      if (length(input) && !input %in% declared && !"fit_profile_input_assays_declared" %in% excused) {
        v$add(nm, "the fit profile '", p, "' reads the assay ", input, ", which the record does not declare")
      }
      # every slicing value of a profile that slices by normalization_type is a declared normalization
      if ("normalization_type" %in% prof[["slicing_cols"]]) {
        miss <- setdiff(as.character(unlist(prof[["slicing_values"]])), declared_norms)
        if (length(miss)) {
          v$add(nm, "the fit profile '", p, "' slices by ", toString(miss),
                ", which the record does not declare as a normalization")
        }
      }
    }

    if (!nm %in% schema_enum) v$add(nm, "the schema enum (", toString(schema_enum), ") does not list the type")
  }
  v$get()
}

experiment_object_violations <- function(records, observed, unobserved = character(0)) {
  v <- .violations_collector()
  for (nm in names(records)) {
    rec <- records[[nm]]
    declared <- .declared_assays(rec)
    declared_metrics <- vapply(rec[["metrics"]], function(m) m[["name"]], character(1))
    declared_norms <- vapply(rec[["normalizations"]], function(n) n[["id"]], character(1))
    objs <- observed[[nm]]
    if (!length(objs)) {
      if (!nm %in% unobserved) v$add(nm, "no object holds the type, so its assays are not checked against anything")
      next
    }
    for (i in seq_along(objs)) {
      o <- objs[[i]]
      where <- if (is.null(o$label)) paste("object", i) else o$label
      lost <- setdiff(rec[["required_assays"]], o$assays)
      if (length(lost)) v$add(nm, where, " lacks the required assays ", toString(lost))
      lost <- setdiff(declared, o$assays)
      if (length(lost)) v$add(nm, where, " lacks the declared assays ", toString(lost))
      extra <- setdiff(o$assays, declared)
      if (length(extra)) v$add(nm, where, " holds the assays ", toString(extra), ", which the record does not declare")
      if (!is.null(o$metrics)) {
        lost <- setdiff(declared_metrics, o$metrics)
        if (length(lost)) v$add(nm, where, " has no Metrics column for the declared metrics ", toString(lost))
      }
      if (!is.null(o$normalizations) && !setequal(o$normalizations, declared_norms)) {
        v$add(nm, where, " holds the normalizations ", toString(sort(o$normalizations)),
              " but the record declares ", toString(sort(declared_norms)))
      }
    }
  }
  v$get()
}

# What an experiment of an object holds, in the form experiment_object_violations() reads.
summarize_experiment <- function(se, label = NULL) {
  assays <- SummarizedExperiment::assayNames(se)
  cols <- function(a) if (a %in% assays) names(gDRutils::convert_se_assay_to_dt(se, a)) else NULL
  norms <- unique(unlist(lapply(intersect(c("Normalized", "Averaged", "Metrics"), assays), function(a) {
    as.character(gDRutils::convert_se_assay_to_dt(se, a)$normalization_type)
  })))
  list(label = label, assays = assays, metrics = cols("Metrics"), normalizations = norms)
}
