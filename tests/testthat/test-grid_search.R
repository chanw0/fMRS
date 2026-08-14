test_that("FMRS_grid_search and MRS_grid_search run on toy data with synthetic dd", {
  n_taxa <- 15
  toy <- make_toy_physeq(n_taxa = n_taxa, n_samples = 20)
  toy <- validate_physeq(toy)

  # synthetic symmetric similarity matrix matching toy taxon names
  taxa <- phyloseq::taxa_names(toy)
  set.seed(42)
  m <- matrix(runif(n_taxa^2), n_taxa, n_taxa)
  dd <- (m + t(m)) / 2
  diag(dd) <- 1
  rownames(dd) <- colnames(dd) <- taxa

  de_prank <- data.frame(taxon = taxa, mean_lfc = rnorm(n_taxa),
                         mean_prank = sample(seq_len(n_taxa)))
  train_id <- 1:15

  result <- FMRS_grid_search(
    range.p = 2:5, range.similarity = c(0.3, 0.5),
    DE.prank = de_prank, physeq = toy,
    trainning.ID = train_id, dd = dd, weight_index = FALSE
  )
  expect_length(result, 2)
  expect_true(all(c("Shannon", "Simpson", "Observed", "wMRS") %in% names(result[[2]])))
  expect_true("group_status" %in% colnames(result[[2]]$Shannon))

  mrs_result <- MRS_grid_search(range.p = 2:5, DE.prank = de_prank,
                                physeq = toy, trainning.ID = train_id)
  expect_length(mrs_result, 2)
})
