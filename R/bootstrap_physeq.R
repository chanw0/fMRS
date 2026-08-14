#' Bootstrap a phyloseq object without replacement (subject-level)
#'
#' Resamples a subset of subjects (via the \code{subject_id} column) from a
#' \code{phyloseq} object without replacement, then retains all samples
#' belonging to the sampled subjects. Assumes \code{physeq} has already
#' been processed by \code{\link{validate_physeq}} (i.e., \code{subject_id}
#' is guaranteed present).
#'
#' @param physeq A \code{phyloseq} object with a \code{subject_id} column
#'   in its sample data.
#' @param prop Proportion of subjects to retain (default 0.9).
#'
#' @return A pruned \code{phyloseq} object containing all samples belonging
#'   to the resampled subset of subjects.
#'
#' @references Detecting and mitigating doppelganger bias in microbiome
#'   data: impacts on machine learning and disease classification.
#'
#' @export
#' @importFrom phyloseq sample_data prune_samples sample_names
#'
#' @examples
#' \dontrun{
#' boot_physeq <- bootstrap_physeq(physeq_test)
#' }
bootstrap_physeq <- function(physeq, prop = 0.9) {
  meta <- as(phyloseq::sample_data(physeq), "data.frame")
  subject_ids <- setNames(as.character(meta$subject_id), phyloseq::sample_names(physeq))

  subjects <- unique(subject_ids)
  resampled_subjects <- sample(subjects, size = round(length(subjects) * prop))
  resampled_samples <- names(subject_ids)[subject_ids %in% resampled_subjects]

  phyloseq::prune_samples(resampled_samples, physeq)
}
