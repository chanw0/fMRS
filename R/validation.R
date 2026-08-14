# ---------------------------------------------------------------------------
# FMRS/MRS validation on held-out data using training-derived cutoffs
#
# Assumes `physeq.t.testing` has already been processed by
# `validate_physeq()`, i.e. `group_status` is present in its sample data.
# ---------------------------------------------------------------------------

#' Validate FMRS and MRS scores on held-out data using ensemble cutoffs
#'
#' Applies the ensemble of rank/similarity cutoff combinations selected
#' during training (\code{\link{FMRS_training_part2_refine}}) to a held-out
#' \code{phyloseq} object, producing a single ensembled score per sample
#' and reporting the resulting AUC for both FMRS and baseline MRS, across
#' all four diversity metrics. Score columns are standardized before
#' ensembling via \code{\link{.safe_scale}}, which returns zeros (rather
#' than \code{NaN}) for any constant (zero-variance) score column, so a
#' degenerate score cannot silently drop samples from the resulting AUC
#' calculation.
#'
#' @param physeq.t.testing A \code{phyloseq} object containing held-out
#'   validation samples, with \code{group_status} in its sample data.
#' @param DE.prank Data frame from \code{\link{Random_sen}}, typically
#'   computed on the full training set.
#' @param cutoffs Output of \code{\link{FMRS_training_part2_refine}}.
#' @param dd A taxon-by-taxon functional similarity matrix.
#' @param weight_index Logical; whether FMRS scores are similarity-weighted.
#'
#' @return A data frame with rows \code{"FMRS"} and \code{"MRSv1"}, columns
#'   \code{Shannon}, \code{Simpson}, \code{Observed}, \code{wMRS} (AUC
#'   values), and a \code{method} column.
#'
#' @export
#' @importFrom pROC roc
FMRS_validation_refined <- function(physeq.t.testing, DE.prank, cutoffs, dd, weight_index) {

  scores <- c("Shannon", "Simpson", "Observed", "wMRS")

  # ---- FMRS ----
  FMRS_cutoff <- cutoffs[[1]]
  AUC_FMRS <- NULL

  for (ii in scores) {
    FMRS_cutoff_v1 <- if (is.matrix(FMRS_cutoff)) FMRS_cutoff[, ii] else FMRS_cutoff[[ii]]

    criterion_used <- sapply(names(FMRS_cutoff_v1), function(x) {
      as.numeric(unlist(strsplit(x, "_"))[c(2, 4)])
    })
    range.p <- unique(criterion_used[1, ])
    range.similarity <- unique(criterion_used[2, ])

    score_matrices_FMRS <- FMRS_grid_search_validation(
      range.p = range.p, range.similarity = range.similarity,
      DE.prank = DE.prank, physeq = physeq.t.testing,
      dd = dd, weight_index = weight_index
    )
    score_df <- score_matrices_FMRS[[ii]]

    score.both <- intersect(colnames(score_df), names(FMRS_cutoff_v1))
    score_final_v1 <- as.numeric(
      apply(score_df[, score.both, drop = FALSE], 2, .safe_scale) %*%
        as.matrix(FMRS_cutoff_v1[score.both])
    )
    AUC_FMRS <- c(AUC_FMRS, pROC::roc(score_df$group_status ~ score_final_v1)$auc)
  }

  # ---- MRS v1 ----
  MRSv1_cutoff <- cutoffs[[2]]
  AUC_MRSv1 <- NULL

  for (ii in scores) {
    MRS_cutoff_v1 <- if (is.matrix(MRSv1_cutoff)) MRSv1_cutoff[, ii] else MRSv1_cutoff[[ii]]
    range.p <- unique(as.numeric(gsub("prank_", "", names(MRS_cutoff_v1))))

    score_matrices <- MRS_grid_search_validation(
      range.p = range.p, DE.prank = DE.prank, physeq = physeq.t.testing
    )
    score_df <- score_matrices[[ii]]

    score.both <- intersect(colnames(score_df), names(MRS_cutoff_v1))
    score_final_v1 <- as.numeric(
      apply(score_df[, score.both, drop = FALSE], 2, .safe_scale) %*%
        as.matrix(MRS_cutoff_v1[score.both])
    )
    AUC_MRSv1 <- c(AUC_MRSv1, pROC::roc(score_df$group_status ~ score_final_v1)$auc)
  }

  AUCs <- as.data.frame(rbind(AUC_FMRS, AUC_MRSv1))
  colnames(AUCs) <- scores
  rownames(AUCs) <- c("FMRS", "MRSv1")
  AUCs$method <- rownames(AUCs)
  AUCs
}
