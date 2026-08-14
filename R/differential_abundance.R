# ---------------------------------------------------------------------------
# Differential abundance analysis: MaAsLin2, ANCOM-BC2, ALDEx2
#
# All functions in this file assume `physeq` has already been processed by
# `validate_physeq()`, i.e. `group_status` and `subject_id` are present and
# valid in sample_data(physeq).
# ---------------------------------------------------------------------------

#' Check that an optional DA-method dependency is installed
#' @keywords internal
#' @noRd
.check_da_dependency <- function(pkg, method) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop(
      "Package '", pkg, "' is required for DA.method = '", method, "' ",
      "but is not installed. Install it with:\n",
      "  BiocManager::install('", pkg, "')",
      call. = FALSE
    )
  }
}

#' Prepare a taxa-are-rows OTU matrix and matching metadata data frame
#' @keywords internal
#' @noRd
.prep_otu_meta <- function(physeq) {
  otu_mat <- as(phyloseq::otu_table(physeq), "matrix")
  if (!phyloseq::taxa_are_rows(physeq)) {
    otu_mat <- t(otu_mat)  # ensure taxa are rows
  }

  meta_raw <- as(phyloseq::sample_data(physeq), "data.frame")
  meta_df <- data.frame(
    lapply(meta_raw, function(x) if (is.matrix(x) || is.data.frame(x)) x[, 1] else x),
    row.names = rownames(meta_raw),
    check.names = FALSE
  )

  list(otu_mat = otu_mat, meta_df = meta_df)
}

#' Relevel group_status to a binary factor with a defined reference level
#' @keywords internal
#' @noRd
.relevel_group_status <- function(meta_df, group_levels) {
  x <- meta_df$group_status
  if (is.null(group_levels)) {
    group_levels <- sort(unique(as.character(x)))
  }
  if (length(group_levels) != 2) {
    stop("`group_levels` must specify exactly 2 levels (reference first); got: ",
         paste(group_levels, collapse = ", "))
  }
  meta_df$group_status <- factor(as.character(x), levels = group_levels)
  if (any(is.na(meta_df$group_status))) {
    stop("`group_status` contains values not in `group_levels` = ",
         paste(group_levels, collapse = ", "))
  }
  meta_df
}

#' Fill in untested taxa with worst-rank p-value and zero lfc
#' @keywords internal
#' @noRd
.fill_untested_taxa <- function(res, physeq) {
  taxa_not_tested <- setdiff(phyloseq::taxa_names(physeq), res$taxon)
  if (length(taxa_not_tested) > 0) {
    res <- dplyr::bind_rows(res, data.frame(taxon = taxa_not_tested))
    res$prank[is.na(res$prank)] <- length(phyloseq::taxa_names(physeq))
    res$lfc[is.na(res$lfc)] <- 0
  }
  res
}

# ---------------------------------------------------------------------------
# Method-specific implementations
# ---------------------------------------------------------------------------

#' @keywords internal
#' @noRd
.da_maaslin2 <- function(physeq, output_dir, transform = "AST",
                         min_abundance = 0, min_prevalence = 0.1,
                         normalization = "TSS", analysis_method = "LM", ...) {
  .check_da_dependency("Maaslin2", "Maaslin2")

  prepped <- .prep_otu_meta(physeq)
  otu_df <- as.data.frame(t(prepped$otu_mat), check.names = FALSE)  # samples x taxa
  meta_df <- prepped$meta_df

  on.exit(unlink(output_dir, recursive = TRUE, force = TRUE), add = TRUE)

  out <- Maaslin2::Maaslin2(
    input_data      = otu_df,
    input_metadata  = meta_df,
    output          = output_dir,
    fixed_effects   = "group_status",
    transform       = transform,
    min_abundance   = min_abundance,
    min_prevalence  = min_prevalence,
    normalization   = normalization,
    analysis_method = analysis_method,
    plot_heatmap    = FALSE,
    plot_scatter    = FALSE,
    ...
  )

  res0 <- out$results[, c("feature", "coef", "pval")]
  res <- data.frame(
    taxon = res0$feature,
    lfc   = as.numeric(res0$coef),
    pval  = as.numeric(res0$pval)
  )
  res$prank <- rank(res$pval, ties.method = "min")
  res
}

#' @keywords internal
#' @noRd
.da_ancombc2 <- function(physeq, compute_lfc = TRUE, ...) {
  .check_da_dependency("ANCOMBC", "ancombc")

  out <- ANCOMBC::ancombc2(
    data        = physeq,
    fix_formula = "group_status",
    group       = "group_status",
    ...
  )
  res0 <- out$res

  p_cols <- grep("^p_.*group_status", colnames(res0))
  if (length(p_cols) == 0) p_cols <- grep("^p_", colnames(res0))
  if (length(p_cols) == 0) {
    stop("Could not locate a p-value column for 'group_status' in ",
         "ancombc2() output. Inspect `colnames(out$res)`.")
  }
  p_col <- p_cols[length(p_cols)]

  res <- data.frame(
    taxon = res0$taxon,
    pval  = as.numeric(res0[, p_col])
  )

  if (compute_lfc) {
    lfc_col_name <- sub("^p_", "lfc_", colnames(res0)[p_col])
    if (lfc_col_name %in% colnames(res0)) {
      res$lfc <- as.numeric(res0[, lfc_col_name])
    } else {
      warning("Could not locate matching lfc column ('", lfc_col_name,
              "') in ancombc2() output; setting lfc = 0.")
      res$lfc <- 0
    }
  } else {
    res$lfc <- 0
  }

  res$prank <- rank(res$pval, ties.method = "min")
  res[, c("taxon", "lfc", "pval", "prank")]
}

#' @keywords internal
#' @noRd
.da_aldex2 <- function(physeq, compute_lfc = FALSE,
                       test = c("welch", "wilcoxon"), ...) {
  .check_da_dependency("ALDEx2", "ALDEx2")
  test <- match.arg(test)

  prepped <- .prep_otu_meta(physeq)
  conds <- as.character(prepped$meta_df$group_status)

  clr <- ALDEx2::aldex.clr(reads = prepped$otu_mat, conds = conds, ...)
  res0 <- ALDEx2::aldex.ttest(clr)

  pval_col <- if (test == "welch") "we.ep" else "wi.ep"
  res <- data.frame(
    taxon = rownames(res0),
    pval  = as.numeric(res0[[pval_col]])
  )

  if (compute_lfc) {
    eff <- ALDEx2::aldex.effect(clr)
    eff <- eff[match(res$taxon, rownames(eff)), ]
    res$lfc <- as.numeric(eff$diff.btw)
  } else {
    res$lfc <- 0
    warning("ALDEx2 branch: lfc not computed (compute_lfc = FALSE); ",
            "wMRS scores based on this DA run will not reflect effect size.")
  }

  res$prank <- rank(res$pval, ties.method = "min")
  res[, c("taxon", "lfc", "pval", "prank")]
}

# ---------------------------------------------------------------------------
# Public dispatcher
# ---------------------------------------------------------------------------

#' Differential abundance analysis for a taxonomic profile
#'
#' Runs differential abundance testing comparing the two levels of
#' \code{group_status} in a \code{phyloseq} object, using one of three
#' supported methods, and returns per-taxon coefficients (where available),
#' p-values, and p-value ranks in a unified format. Taxa not tested by the
#' chosen method are assigned the worst possible rank and \code{lfc = 0}.
#'
#' @param physeq A \code{phyloseq} object with a \code{group_status} column
#'   in its sample data (see \code{\link{validate_physeq}}).
#' @param group_levels Character vector of length 2 giving the two
#'   \code{group_status} levels, reference level first (e.g.,
#'   \code{c("control", "case")}). If \code{NULL} (default), levels are
#'   inferred via \code{sort(unique(...))}, which may not put the intended
#'   reference level first — specify explicitly for reproducibility.
#' @param DA.method Character; one of \code{"Maaslin2"} (default),
#'   \code{"ancombc"}, or \code{"ALDEx2"}.
#' @param output_dir Directory for MaAsLin2 intermediate output (only used
#'   when \code{DA.method = "Maaslin2"}); defaults to a temp directory that
#'   is removed on exit.
#' @param compute_lfc Logical; for \code{"ancombc"} and \code{"ALDEx2"},
#'   whether to attempt extracting/computing an effect-size proxy for
#'   \code{lfc}. Ignored for \code{"Maaslin2"} (always extracted).
#' @param ... Additional arguments passed to the underlying method.
#'
#' @return A data frame with columns \code{taxon}, \code{lfc}, \code{pval},
#'   \code{prank}.
#'
#' @export
#' @importFrom phyloseq taxa_names sample_data
#' @importFrom dplyr bind_rows
#'
#' @examples
#' \dontrun{
#' res <- DE_taxonomic(my_physeq, group_levels = c("control", "case"))
#' }
DE_taxonomic <- function(physeq,
                         group_levels = NULL,
                         DA.method = c("Maaslin2", "ancombc", "ALDEx2"),
                         output_dir = tempfile("da_output_"),
                         compute_lfc = NULL,
                         ...) {
  DA.method <- match.arg(DA.method)

  meta_raw <- as(phyloseq::sample_data(physeq), "data.frame")
  meta_df <- .relevel_group_status(meta_raw, group_levels)
  phyloseq::sample_data(physeq) <- phyloseq::sample_data(meta_df)

  res <- switch(
    DA.method,
    "Maaslin2" = .da_maaslin2(physeq, output_dir = output_dir, ...),
    "ancombc"  = .da_ancombc2(physeq,
                              compute_lfc = if (is.null(compute_lfc)) TRUE else compute_lfc, ...),
    "ALDEx2"   = .da_aldex2(physeq,
                            compute_lfc = if (is.null(compute_lfc)) FALSE else compute_lfc, ...)
  )

  .fill_untested_taxa(res, physeq)
}

# ---------------------------------------------------------------------------
# Sensitivity analysis (repeated subsampling for robust ranks)
# ---------------------------------------------------------------------------

#' Sensitivity analysis for differential abundance ranking
#'
#' Repeatedly subsamples a \code{phyloseq} object at the subject level (via
#' the \code{subject_id} column) and re-runs \code{\link{DE_taxonomic}} to
#' obtain a robust, averaged p-value rank and log-fold-change estimate per
#' taxon.
#'
#' @param physeq A \code{phyloseq} object with \code{subject_id} in its
#'   sample data (see \code{\link{validate_physeq}}).
#' @param n_iter Number of successful DA runs to accumulate (default 20).
#' @param prop_keep Proportion of subjects retained in each subsample
#'   (default 0.95).
#' @param max_attempts Maximum subsampling attempts before aborting
#'   (default 200).
#' @param ... Additional arguments passed to \code{\link{DE_taxonomic}}
#'   (e.g., \code{group_levels}, \code{DA.method}).
#'
#' @return A data frame with columns \code{taxon}, \code{mean_prank},
#'   \code{mean_lfc}.
#'
#' @export
#' @importFrom phyloseq sample_data sample_names prune_samples
#' @importFrom dplyr group_by summarise
#'
#' @examples
#' \dontrun{
#' DE.prank <- Random_sen(physeq_train, DA.method = "Maaslin2")
#' }
Random_sen <- function(physeq, n_iter = 20, prop_keep = 0.95,
                       max_attempts = 200, ...) {
  meta <- as(phyloseq::sample_data(physeq), "data.frame")
  subject_ids <- setNames(as.character(meta$subject_id), phyloseq::sample_names(physeq))
  subjects <- unique(subject_ids)

  pranks <- NULL
  n_success <- 0
  n_total <- 0

  while (n_success < n_iter) {
    n_total <- n_total + 1
    if (n_total > max_attempts) {
      stop("Random_sen(): exceeded max_attempts (", max_attempts,
           ") without obtaining ", n_iter, " successful DA runs. ",
           "Only ", n_success, " succeeded.")
    }

    kept_subjects <- sample(subjects, size = round(length(subjects) * prop_keep, 0))
    kept_samples <- names(subject_ids)[subject_ids %in% kept_subjects]

    res_de <- tryCatch(
      DE_taxonomic(phyloseq::prune_samples(kept_samples, physeq), ...),
      error = function(e) NULL
    )

    if (!is.null(res_de)) {
      pranks <- rbind(pranks, res_de)
      n_success <- n_success + 1
    }
  }

  pranks$lfc <- as.numeric(pranks$lfc)
  pranks %>%
    dplyr::group_by(taxon) %>%
    dplyr::summarise(
      mean_prank = mean(prank, na.rm = TRUE),
      mean_lfc = mean(lfc, na.rm = TRUE),
      .groups = "drop"
    )
}
