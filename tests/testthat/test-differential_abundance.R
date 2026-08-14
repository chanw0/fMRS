test_that("DE_taxonomic dispatches to Maaslin2 by default and returns unified schema", {
  skip_if_not_installed("Maaslin2")
  toy <- make_toy_physeq(n_taxa = 15, n_samples = 20)
  res <- DE_taxonomic(toy, group_levels = c("control", "case"))
  expect_setequal(colnames(res), c("taxon", "lfc", "pval", "prank"))
  expect_equal(nrow(res), phyloseq::ntaxa(toy))
})

test_that(".relevel_group_status errors on wrong number of levels", {
  meta <- data.frame(group_status = c("a", "b", "c"))
  expect_error(.relevel_group_status(meta, c("a", "b", "c")), "exactly 2 levels")
})

test_that(".fill_untested_taxa fills missing taxa with worst rank and lfc=0", {
  toy <- make_toy_physeq(n_taxa = 5)
  res <- data.frame(taxon = phyloseq::taxa_names(toy)[1:3], lfc = c(0.1, 0.2, 0.3),
                    pval = c(0.01, 0.02, 0.03), prank = c(1, 2, 3))
  filled <- .fill_untested_taxa(res, toy)
  expect_equal(nrow(filled), 5)
  expect_true(all(filled$prank[4:5] == 5))
  expect_true(all(filled$lfc[4:5] == 0))
})

test_that("DE_taxonomic errors informatively when ancombc dependency missing", {
  skip_if(requireNamespace("ANCOMBC", quietly = TRUE), "ANCOMBC is installed")
  toy <- make_toy_physeq()
  expect_error(DE_taxonomic(toy, DA.method = "ancombc"), "BiocManager::install")
})
