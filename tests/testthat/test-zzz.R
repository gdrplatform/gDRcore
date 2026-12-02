test_that(".onLoad() does not bake the session identifiers into the namespace", {
  # These regular expressions were computed at load time from the identifiers active then,
  # went stale as soon as the session changed, and were read by no function.
  ns_objects <- ls(asNamespace("gDRcore"), all.names = TRUE)
  expect_false(any(c(".drugNameRegex", ".untreated_tag_patterns", ".untreatedDrugNameRegex") %in% ns_objects))
  # `patterns` is data.table's helper, assigned at load time and used by add_annotation.R
  expect_true(is.function(get("patterns", envir = asNamespace("gDRcore"))))
})
