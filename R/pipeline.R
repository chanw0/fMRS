# ---------------------------------------------------------------------------
# End-to-end FMRS/MRS training and bootstrap validation pipeline
# ---------------------------------------------------------------------------

#' Run the full FMRS/MRS training and bootstrap validation pipeline
#'
#' Trains FMRS and baseline MRS models on \code{physeq_train}, then
#' validates on \code{physeq_test} across \code{n_bootstrap} resamples (the
#' first being the original, unresampled testing set) to assess robustness
#' of the resulting AUC estimates. Both inputs are validated via
#' \code{\link{validate_physeq}}: \code{group_status} is required, and
#' \code{subject_id} defaults to sample names if not otherwise supplied.
#'
#' @param physeq_train A \code{phyloseq} object containing the training
#'   samples only.
#' @param physeq_test A \code{phyloseq} object containing the held-out
#'   validation samples only.
#' @param distance_method,functional_profile Character; identify which
#'   bundled functional similarity matrix to use (see
#'   \code{\link{get_similarity_matrix}} and
#'   \code{\link{list_similarity_matrices}}).
#' @param num_cv Number of CV folds during training (default 2).
#' @param repeats Number of CV repeats during training (default 20).
#' @param weight_index Logical; whether FMRS scores are similarity-weighted.
#' @param n_bootstrap Number of validation resamples, including the
#'   original testing set as resample 0 (default 101).
#' @param bootstrap_prop Proportion of subjects in \code{physeq_test}
#'   retained in each bootstrap resample (default 0.9).
#' @param write_csv Logical; if \code{TRUE}, writes results to
#'   \code{out_dir} in addition to returning them.
#' @param out_dir Directory to write CSV output if \code{write_csv = TRUE}.
#' @param out_label Character; optional label used in the output filename
#'   (e.g., a cohort identifier) if \code{write_csv = TRUE}.
#' @param ... Additional arguments passed to \code{\link{Random_sen}} (and
#'   from there to \code{\link{DE_taxonomic}}), e.g. \code{DA.method},
#'   \code{group_levels}.
#'
#' @return A data frame with columns \code{resample}, \code{Shannon},
#'   \code{Simpson}, \code{Observed}, \code{wMRS}, \code{method}, with two
#'   rows (FMRS, MRSv1) per resample.
#'
#' @export
#' @importFrom phyloseq nsamples
#' @importFrom utils write.csv
#'
#' @examples
#' \dontrun{
#' res <- run_fmrs_pipeline(
#'   physeq_train = physeq_train,
#'   physeq_test  = physeq_test,
#'   distance_method = "correlation", functional_profile = "ko"
#' )
#' }
run_fmrs_pipeline <- function(physeq_train, physeq_test,
                              distance_method, functional_profile,
                              num_cv = 2, repeats = 20, weight_index = FALSE,
                              n_bootstrap = 101, bootstrap_prop = 0.9,
                              write_csv = FALSE, out_dir = ".", out_label = NULL,
                              ...) {

  # ---- validate & standardize inputs (once, here) ------------------------
  physeq_train <- validate_physeq(physeq_train)
  physeq_test  <- validate_physeq(physeq_test)

  if (phyloseq::nsamples(physeq_train) == 0) {
    stop("`physeq_train` contains no samples.")
  }
  if (phyloseq::nsamples(physeq_test) == 0) {
    stop("`physeq_test` contains no samples.")
  }

  dd <- get_similarity_matrix(distance_method, functional_profile)
  check_similarity_coverage(dd, physeq_train)

  # ---- training -----------------------------------------------------------
  Training_score <- FMRS_training_part1(
    physeq.t.one = physeq_train, num.cv = num_cv, repeats = repeats,
    dd = dd, weight_index = weight_index, ...
  )
  cutoffs <- FMRS_training_part2_refine(Training_score)
  DE.prank <- Random_sen(physeq = physeq_train, ...)

  # ---- bootstrap validation ------------------------------------------------
  Allres <- vector("list", n_bootstrap)
  for (tt in seq_len(n_bootstrap)) {
    boot_physeq <- if (tt == 1) {
      physeq_test
    } else {
      bootstrap_physeq(physeq_test, prop = bootstrap_prop)
    }
    AUC.single <- FMRS_validation_refined(boot_physeq, DE.prank, cutoffs, dd, weight_index)
    Allres[[tt]] <- data.frame(resample = tt - 1, AUC.single)
  }
  Allres <- do.call(rbind, Allres)

  # ---- optional output ------------------------------------------------------
  if (write_csv) {
    label_parts <- c(distance_method, functional_profile, out_label,
                     as.character(weight_index), "results.csv")
    fname <- file.path(out_dir, paste(label_parts[!is.na(label_parts) & label_parts != ""],
                                      collapse = "_"))
    utils::write.csv(Allres, file = fname, row.names = FALSE)
    message("Results written to: ", fname)
  }

  Allres
}
