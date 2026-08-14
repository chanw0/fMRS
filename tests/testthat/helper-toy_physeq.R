make_toy_physeq <- function(n_taxa = 20, n_samples = 30) {
  set.seed(1)
  otu <- matrix(rpois(n_taxa * n_samples, lambda = 5), nrow = n_taxa)
  rownames(otu) <- paste0("taxon", seq_len(n_taxa))
  colnames(otu) <- paste0("sample", seq_len(n_samples))
  meta <- data.frame(
    group_status = rep(c("control", "case"), length.out = n_samples),
    row_id = seq_len(n_samples),  # dummy column so removing group_status
    # still leaves a valid (non-zero-column)
    # sample_data object in tests
    row.names = colnames(otu)
  )
  phyloseq::phyloseq(
    phyloseq::otu_table(otu, taxa_are_rows = TRUE),
    phyloseq::sample_data(meta)
  )
}
