test_that("validate_physeq errors if group_status is missing", {
  toy <- make_toy_physeq()
  meta <- as(phyloseq::sample_data(toy), "data.frame")
  meta$group_status <- NULL
  phyloseq::sample_data(toy) <- phyloseq::sample_data(meta)
  expect_error(validate_physeq(toy), "must contain a `group_status`")
})

test_that("validate_physeq errors if group_status has missing values", {
  toy <- make_toy_physeq()
  meta <- as(phyloseq::sample_data(toy), "data.frame")
  meta$group_status[1] <- NA
  phyloseq::sample_data(toy) <- phyloseq::sample_data(meta)
  expect_error(validate_physeq(toy), "missing values")
})

test_that("validate_physeq errors if group_status has != 2 levels", {
  toy <- make_toy_physeq()
  meta <- as(phyloseq::sample_data(toy), "data.frame")
  meta$group_status <- sample(c("a", "b", "c"), nrow(meta), replace = TRUE)
  phyloseq::sample_data(toy) <- phyloseq::sample_data(meta)
  expect_error(validate_physeq(toy), "exactly 2 levels")
})

test_that("validate_physeq fills subject_id with sample names when missing", {
  toy <- make_toy_physeq()
  out <- validate_physeq(toy)
  meta <- as(phyloseq::sample_data(out), "data.frame")
  expect_true("subject_id" %in% colnames(meta))
  expect_identical(meta$subject_id, phyloseq::sample_names(toy))
})

test_that("validate_physeq emits a message (not error/warning) when defaulting subject_id", {
  toy <- make_toy_physeq()
  expect_message(validate_physeq(toy), "No `subject_id` column found")
})

test_that("validate_physeq passes through unchanged when subject_id already present", {
  toy <- make_toy_physeq()
  meta <- as(phyloseq::sample_data(toy), "data.frame")
  meta$subject_id <- paste0("subj_", seq_len(nrow(meta)))
  phyloseq::sample_data(toy) <- phyloseq::sample_data(meta)

  out <- validate_physeq(toy)
  meta_out <- as(phyloseq::sample_data(out), "data.frame")
  expect_identical(meta_out$subject_id, meta$subject_id)
})

test_that("validate_physeq errors if subject_id has missing values", {
  toy <- make_toy_physeq()
  meta <- as(phyloseq::sample_data(toy), "data.frame")
  meta$subject_id <- paste0("subj_", seq_len(nrow(meta)))
  meta$subject_id[1] <- NA
  phyloseq::sample_data(toy) <- phyloseq::sample_data(meta)
  expect_error(validate_physeq(toy), "missing values")
})
