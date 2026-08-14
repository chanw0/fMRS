test_that("safe_cbind pads mismatched names with NA", {
  a <- c(x = 1, y = 2)
  b <- c(y = 3, z = 4)
  out <- safe_cbind(list(a, b))
  expect_equal(dim(out), c(3, 2))
  expect_true(is.na(out["x", 2]))
  expect_true(is.na(out["z", 1]))
})

test_that(".safe_scale returns zeros for a constant vector instead of NaN", {
  x <- rep(5, 10)
  out <- .safe_scale(x)
  expect_true(all(out == 0))
  expect_false(any(is.na(out)))
})

test_that(".safe_scale matches base::scale for non-constant input", {
  x <- c(1, 2, 3, 4, 5)
  expect_equal(as.numeric(.safe_scale(x)), as.numeric(scale(x)))
})

test_that(".safe_scale handles a single non-NA value without error", {
  x <- c(NA, NA, 5)
  expect_no_error(.safe_scale(x))
  expect_true(all(.safe_scale(x) == 0))
})
