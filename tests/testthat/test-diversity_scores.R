test_that("Community_diversity_v2 returns expected columns (unweighted)", {
  toy <- make_toy_physeq(n_taxa = 10, n_samples = 10)
  toy <- validate_physeq(toy)

  de_prank <- data.frame(taxon = phyloseq::taxa_names(toy),
                         mean_lfc = rnorm(10), mean_prank = 1:10)
  scores <- Community_diversity_v2(toy, de_prank, weight_index = FALSE)

  expect_setequal(colnames(scores), c("Shannon", "Simpson", "Observed", "wMRS"))
  expect_equal(nrow(scores), phyloseq::nsamples(toy))
})

test_that("Community_diversity_v2 returns expected columns (weighted)", {
  toy <- make_toy_physeq(n_taxa = 10, n_samples = 10)
  toy <- validate_physeq(toy)

  taxa <- phyloseq::taxa_names(toy)
  de_prank <- data.frame(taxon = taxa, mean_lfc = rnorm(10), mean_prank = 1:10)
  weight <- setNames(runif(10), taxa)

  scores <- Community_diversity_v2(toy, de_prank, weight_index = TRUE, weight = weight)
  expect_setequal(colnames(scores), c("Shannon", "Simpson", "Observed", "wMRS"))
  expect_equal(nrow(scores), phyloseq::nsamples(toy))
})

test_that("Community_diversity_v2 handles zero-count samples without error", {
  toy <- make_toy_physeq(n_taxa = 5, n_samples = 3)
  otu <- as(phyloseq::otu_table(toy), "matrix")
  otu[, 1] <- 0  # force one all-zero sample
  phyloseq::otu_table(toy) <- phyloseq::otu_table(otu, taxa_are_rows = phyloseq::taxa_are_rows(toy))
  toy <- validate_physeq(toy)

  de_prank <- data.frame(taxon = phyloseq::taxa_names(toy),
                         mean_lfc = rnorm(5), mean_prank = 1:5)
  expect_no_error(Community_diversity_v2(toy, de_prank, weight_index = FALSE))
})
