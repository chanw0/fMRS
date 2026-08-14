test_that("bootstrap_physeq resamples subjects, not just samples, without replacement", {
  toy <- make_toy_physeq(n_samples = 20)
  toy <- validate_physeq(toy)  # fills subject_id = sample names
  meta <- as(phyloseq::sample_data(toy), "data.frame")
  # simulate 2 samples per subject (10 subjects x 2 samples)
  meta$subject_id <- rep(paste0("subj", 1:10), each = 2)
  phyloseq::sample_data(toy) <- phyloseq::sample_data(meta)

  boot <- bootstrap_physeq(toy, prop = 0.9)
  boot_meta <- as(phyloseq::sample_data(boot), "data.frame")

  retained_subjects <- unique(boot_meta$subject_id)
  for (s in retained_subjects) {
    expect_equal(sum(meta$subject_id == s), sum(boot_meta$subject_id == s))
  }
  expect_equal(length(retained_subjects), round(10 * 0.9))
})

test_that("bootstrap_physeq works with default (sample-name) subject_id", {
  toy <- make_toy_physeq(n_samples = 20)
  toy <- validate_physeq(toy)
  boot <- bootstrap_physeq(toy, prop = 0.9)
  expect_equal(phyloseq::nsamples(boot), round(20 * 0.9))
})
