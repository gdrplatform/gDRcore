# The consistency check of the experiment-type registry: one function that reads the copies of what a
# type says about itself and returns every place where they disagree.
#
# A type is described in several places. The registry holds one record per type; the fit-profile
# registry holds the profile(s) the record names; the identifier list holds the roles the record
# nests by; the MAE JSON schema keeps its own list of experiment names; and the objects the pipeline
# writes (the golden objects of gDRtestData, a time-course plate) hold the assays and the Metrics
# columns the record declares. The function compares them for every built-in record and returns
# one sentence per disagreement, so that a failing test says which copy to fix. It reads its inputs
# as arguments, so that the tests can hand it a broken copy and check that it notices.
#
# This file is kept identical in gDRutils and gDRcore (tests/testthat/helper-experiment_type_consistency.R);
# change both together.
#
# records       the built-in records, as get_experiment_types() returns them
# profiles      the fit profiles, as get_fit_profiles() returns them
# roles         the valid identifier roles: the keys of the identifier list
# schema_enum   the experiment names the MAE JSON schema accepts
# observed      what the objects hold, by experiment name: a list with one entry per object, each
#               list(assays = <assay names>, metrics = <column names of the Metrics assay or NULL>,
#                    normalizations = <the normalization_type values of the object or NULL>)
# unobserved    the types for which no object is available in the caller's test suite and that are
#               not checked against objects here (a type that is neither observed nor named here
#               is a violation: every type needs an object that shows what it looks like)
experiment_type_violations <- function(records, profiles, roles, schema_enum, observed, unobserved = character(0)) {
  out <- character(0)
  add <- function(nm, ...) out <<- c(out, paste0(nm, ": ", paste0(...)))

  for (nm in names(records)) {
    rec <- records[[nm]]

    # 1. the fit profiles exist, and what they nest by is a role
    for (p in rec$fit_profiles) {
      if (!p %in% names(profiles)) {
        add(nm, "the fit profile '", p, "' does not exist (fit profiles: ", toString(names(profiles)), ")")
        next
      }
      bad <- setdiff(profiles[[p]]$nested_cols, roles)
      if (length(bad)) {
        add(nm, "the fit profile '", p, "' nests by ", toString(bad), ", which is not an identifier role")
      }
    }

    # 2. the nested roles are valid identifier keys, and the first profile nests by the same roles
    bad <- setdiff(rec$nested_roles, roles)
    if (length(bad)) add(nm, "the nested roles ", toString(bad), " are not identifier roles")
    first <- rec$fit_profiles[[1]]
    first_cols <- as.character(profiles[[first]]$nested_cols)
    if (first %in% names(profiles) && !identical(as.character(rec$nested_roles), first_cols)) {
      add(nm, "the nested roles (", toString(rec$nested_roles), ") differ from the nested columns of the fit profile '",
          first, "' (", toString(first_cols), ")")
    }

    # 3. the schema enum lists the type
    if (!nm %in% schema_enum) add(nm, "the schema enum (", toString(schema_enum), ") does not list the type")

    # 4. every slicing value of a profile that slices by normalization_type is a declared normalization
    declared_norms <- vapply(rec$normalizations, function(n) n$id, character(1))
    for (p in intersect(rec$fit_profiles, names(profiles))) {
      if ("normalization_type" %in% profiles[[p]]$slicing_cols) {
        miss <- setdiff(profiles[[p]]$slicing_values, declared_norms)
        if (length(miss)) {
          add(nm, "the fit profile '", p, "' slices by ", toString(miss),
              ", which the record does not declare as a normalization")
        }
      }
    }

    # 5. the objects hold the declared assays, the declared metrics and the declared normalizations
    declared_assays <- unlist(rec$assays, use.names = FALSE)
    declared_metrics <- vapply(rec$metrics, function(m) m$name, character(1))
    objs <- observed[[nm]]
    if (!length(objs)) {
      if (!nm %in% unobserved) add(nm, "no object holds the type, so its assays are not checked against anything")
      next
    }
    for (i in seq_along(objs)) {
      o <- objs[[i]]
      where <- if (is.null(o$label)) paste("object", i) else o$label
      lost <- setdiff(rec$required_assays, o$assays)
      if (length(lost)) add(nm, where, " lacks the required assays ", toString(lost))
      lost <- setdiff(declared_assays, o$assays)
      if (length(lost)) add(nm, where, " lacks the declared assays ", toString(lost))
      extra <- setdiff(o$assays, declared_assays)
      if (length(extra)) add(nm, where, " holds the assays ", toString(extra), ", which the record does not declare")
      if (!is.null(o$metrics)) {
        lost <- setdiff(declared_metrics, o$metrics)
        if (length(lost)) add(nm, where, " has no Metrics column for the declared metrics ", toString(lost))
      }
      if (!is.null(o$normalizations) && !setequal(o$normalizations, declared_norms)) {
        add(nm, where, " holds the normalizations ", toString(sort(o$normalizations)),
            " but the record declares ", toString(sort(declared_norms)))
      }
    }
  }
  out
}

# What an experiment of an object holds, in the form experiment_type_violations() reads.
summarize_experiment <- function(se, label = NULL) {
  assays <- SummarizedExperiment::assayNames(se)
  cols <- function(a) if (a %in% assays) names(gDRutils::convert_se_assay_to_dt(se, a)) else NULL
  norms <- unique(unlist(lapply(intersect(c("Normalized", "Averaged", "Metrics"), assays), function(a) {
    as.character(gDRutils::convert_se_assay_to_dt(se, a)$normalization_type)
  })))
  list(label = label, assays = assays, metrics = cols("Metrics"), normalizations = norms)
}
