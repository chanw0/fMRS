# ---------------------------------------------------------------------------
# FMRS/MRS training: repeated cross-validation and cutoff selection
#
# Assumes `physeq.t.one` has already been processed by `validate_physeq()`,
# i.e. `group_status` and `subject_id` are present in its sample data.
# ---------------------------------------------------------------------------

#' Repeated cross-validated grid search for FMRS and MRS (training part 1)
#'
#' Runs repeated k-fold cross-validation over the training set, splitting
#' by subject (\code{subject_id} column) so that repeated/related samples
#' from the same subject are never split across the training and held-out
#' CV fold. For each repeat and fold, re-estimates differential abundance
#' ranks on the training fold via \code{\link{Random_sen}}, then evaluates
#' FMRS (\code{\link{FMRS_grid_search}}) and baseline MRS
#' (\code{\link{MRS_grid_search}}) across a grid of rank cutoffs (bounded by
#' the 75th percentile of observed mean ranks) and, for FMRS, similarity
#' cutoffs from 0.2 to 0.7 in steps of 0.05.
#'
#' @param physeq.t.one A \code{phyloseq} object containing the training set,
#'   with \code{group_status} and \code{subject_id} in its sample data.
#' @param num.cv Number of cross-validation folds per repeat.
#' @param repeats Number of CV repeats.
#' @param dd A taxon-by-taxon functional similarity matrix.
#' @param weight_index Logical; whether FMRS scores are similarity-weighted.
#' @param ... Additional arguments passed to \code{\link{Random_sen}} (and
#'   from there to \code{\link{DE_taxonomic}}), e.g. \code{DA.method}.
#'
#' @return A list of length 2: \code{FMRS_lists} (one
#'   \code{\link{FMRS_grid_search}} result per repeat x fold) and
#'   \code{MRS_v1_lists} (one \code{\link{MRS_grid_search}} result per
#'   repeat x fold).
#'
#' @export
#' @importFrom phyloseq sample_data prune_samples
#' @importFrom caret createFolds
#' @importFrom stats quantile
FMRS_training_part1 <- function(physeq.t.one, num.cv, repeats, dd, weight_index, ...) {

  meta <- as(phyloseq::sample_data(physeq.t.one), "data.frame")
  subject_ids <- setNames(as.character(meta$subject_id), rownames(meta))
  subject_status <- tapply(meta$group_status, subject_ids, function(x) x[1])
  subject_id_list <- names(subject_status)

  n_samples <- nrow(meta)
  FMRS_lists <- MRS_v1_lists <- list()

  for (rr in seq_len(repeats)) {
    folds <- caret::createFolds(subject_status, k = num.cv,
                                list = TRUE, returnTrain = FALSE)

    for (kk in seq_len(num.cv)) {
      test_subjects <- subject_id_list[folds[[kk]]]
      trainning.ID <- which(!(subject_ids %in% test_subjects))

      physeq.t.one.train <- phyloseq::prune_samples(
        seq_len(n_samples) %in% trainning.ID, physeq.t.one
      )

      DE.prank <- Random_sen(physeq = physeq.t.one.train, ...)

      lower_boundary <- 2
      upper_boundary <- round(stats::quantile(DE.prank$mean_prank, probs = 0.75))
      range.p <- lower_boundary:upper_boundary
      range.similarity <- seq(0.2, 0.7, 0.05)

      idx <- (rr - 1) * num.cv + kk

      FMRS_lists[[idx]] <- FMRS_grid_search(
        range.p = range.p, range.similarity = range.similarity,
        DE.prank = DE.prank, physeq = physeq.t.one,
        trainning.ID = trainning.ID, dd = dd, weight_index = weight_index
      )

      MRS_v1_lists[[idx]] <- MRS_grid_search(
        range.p = range.p, DE.prank = DE.prank,
        physeq = physeq.t.one, trainning.ID = trainning.ID
      )
    }
  }

  list(FMRS_lists, MRS_v1_lists)
}

#' Select optimal cutoffs from cross-validated training results
#'
#' Given the repeated-CV results from \code{\link{FMRS_training_part1}},
#' determines, for each diversity score (Shannon, Simpson, Observed, wMRS),
#' the rank/similarity cutoff combination that maximizes testing-fold AUC in
#' each CV iteration, then summarizes how often each combination was
#' selected as optimal (used as ensemble weights in
#' \code{\link{FMRS_validation_refined}}).
#'
#' @param Training_score Output of \code{\link{FMRS_training_part1}}.
#'
#' @return A list of length 2: \code{FMRS_optimal_cutoff} and
#'   \code{MRSv1_optimal_cutoff}, each a matrix/list (by diversity score) of
#'   selection-frequency weights per cutoff combination.
#'
#' @export
#' @importFrom pROC roc
FMRS_training_part2_refine <- function(Training_score) {

  .optimal_cutoffs <- function(FMRS_lists, label_prefix) {
    AUC_optimal <- list()
    for (ii in c("Shannon", "Simpson", "Observed", "wMRS")) {
      AUC_FMRS <- list()
      for (kk in seq_along(FMRS_lists)) {
        score_matrices <- FMRS_lists[[kk]][[2]]
        score_df <- score_matrices[[ii]]
        score_df <- score_df[score_df$data == "Testing", , drop = FALSE]

        prank_cols <- grep("prank", colnames(score_df))
        AllAUCs <- apply(score_df[, prank_cols, drop = FALSE], 2,
                         function(x, status) {
                           tryCatch(
                             pROC::roc(status ~ as.numeric(x), quiet = TRUE)$auc,
                             error = function(e) NA
                           )
                         }, status = score_df$group_status)
        AUC_FMRS[[kk]] <- AllAUCs
      }

      AUC_matrix0 <- safe_cbind(AUC_FMRS)
      colnames(AUC_matrix0) <- paste0(label_prefix, seq_along(FMRS_lists))

      criterion1 <- table(apply(AUC_matrix0, 2, function(x) names(x)[which.max(x)]))
      criterion1 <- criterion1 / sum(criterion1)
      AUC_criterion1 <- apply(AUC_matrix0, 2, function(x) max(x, na.rm = TRUE))

      AUC_optimal[[ii]] <- list(criterion1, AUC_criterion1)
    }
    names(AUC_optimal) <- c("Shannon", "Simpson", "Observed", "wMRS")
    AUC_optimal
  }

  AUC_FMRS_optimal  <- .optimal_cutoffs(Training_score[[1]], "FMRS")
  AUC_MRSv1_optimal <- .optimal_cutoffs(Training_score[[2]], "MRS")

  list(
    FMRS_optimal_cutoff  = sapply(AUC_FMRS_optimal, function(x) x[[1]]),
    MRSv1_optimal_cutoff = sapply(AUC_MRSv1_optimal, function(x) x[[1]])
  )
}
