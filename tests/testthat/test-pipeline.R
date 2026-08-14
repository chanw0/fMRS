test_that("run_fmrs_pipeline validates input types", {
  toy <- make_toy_physeq()
  expect_error(run_fmrs_pipeline("not_a_physeq", toy, "correlation", "ko"))
  expect_error(run_fmrs_pipeline(toy, "not_a_physeq", "correlation", "ko"))
})

test_that("phyloseq itself rejects pruning to zero samples", {
  # documents that empty phyloseq objects cannot be constructed via
  # prune_samples(); run_fmrs_pipeline()'s own nsamples()==0 guard is
  # therefore a defensive check against other empty-construction paths,
  # not this one.
  toy <- make_toy_physeq()
  expect_error(
    phyloseq::prune_samples(rep(FALSE, phyloseq::nsamples(toy)), toy),
    "non-zero dimensions"
  )
})

test_that("run_fmrs_pipeline errors if group_status missing on either input", {
  toy_ok <- make_toy_physeq()
  toy_bad <- make_toy_physeq()
  meta <- as(phyloseq::sample_data(toy_bad), "data.frame")
  meta$group_status <- NULL
  phyloseq::sample_data(toy_bad) <- phyloseq::sample_data(meta)

  expect_error(run_fmrs_pipeline(toy_bad, toy_ok, "correlation", "ko"),
               "must contain a `group_status`")
})
