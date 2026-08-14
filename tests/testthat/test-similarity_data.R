test_that("list_similarity_matrices returns a well-formed data frame", {
  df <- list_similarity_matrices()
  expect_s3_class(df, "data.frame")
  expect_true(all(c("distance_method", "functional_profile") %in% names(df)))
  expect_equal(nrow(df), 6)
})

test_that("all 6 expected distance_method x functional_profile combinations exist", {
  combos <- list_similarity_matrices()
  expected <- expand.grid(
    distance_method = c("correlation", "Sorensen", "wJaccard"),
    functional_profile = c("ec", "ko"),
    stringsAsFactors = FALSE
  )
  actual_keys   <- paste(combos$distance_method, combos$functional_profile)
  expected_keys <- paste(expected$distance_method, expected$functional_profile)
  expect_setequal(actual_keys, expected_keys)
})

test_that("get_similarity_matrix returns a valid, symmetric matrix", {
  combos <- list_similarity_matrices()
  for (i in seq_len(nrow(combos))) {
    dd <- get_similarity_matrix(combos$distance_method[i], combos$functional_profile[i])
    label <- paste(combos$distance_method[i], combos$functional_profile[i], sep = "/")

    expect_true(is.matrix(dd), info = label)
    expect_equal(nrow(dd), ncol(dd), info = label)
    expect_true(isSymmetric(unname(dd)), info = label)
    expect_true(all(diag(dd) == 1), info = label)
    expect_true(all(dd >= 0 & dd <= 1), info = label)
    expect_identical(rownames(dd), colnames(dd), info = label)
  }
})

test_that("get_similarity_matrix is case-insensitive", {
  dd1 <- get_similarity_matrix("Sorensen", "ec")
  dd2 <- get_similarity_matrix("sorensen", "EC")
  expect_identical(dd1, dd2)
})

test_that("get_similarity_matrix errors informatively for unknown combination", {
  expect_error(
    get_similarity_matrix("not_a_method", "not_a_profile"),
    "Available combinations:"
  )
})

test_that("check_similarity_coverage warns on missing taxa", {
  dd_partial <- matrix(
    1, 2, 2,
    dimnames = list(c("fake_taxon1", "fake_taxon2"), c("fake_taxon1", "fake_taxon2"))
  )
  toy <- make_toy_physeq()  # from tests/testthat/helper-toy_physeq.R
  expect_warning(check_similarity_coverage(dd_partial, toy), "not present")
})
