#' Grid search over rank and similarity cutoffs for FMRS (training)
#'
#' For each candidate p-value rank cutoff in \code{range.p} and each
#' functional-similarity cutoff in \code{range.similarity}, selects a
#' candidate taxon set, expands it using functionally similar taxa (per
#' \code{dd}), computes community diversity/FMRS scores, and returns both
#' the resulting score matrices and the taxon sets used.
#'
#' @param range.p Integer vector of candidate p-value rank cutoffs.
#' @param range.similarity Numeric vector of candidate similarity cutoffs
#'   (values expected in \verb{[0, 1]}).
#' @param DE.prank Data frame from \code{\link{Random_sen}} with columns
#'   \code{taxon}, \code{mean_prank}, \code{mean_lfc}.
#' @param physeq A \code{phyloseq} object (full training set, i.e. both
#'   training and held-out CV fold samples), with \code{group_status} in
#'   its sample data.
#' @param trainning.ID Integer vector of sample indices (into
#'   \code{sample_data(physeq)}) belonging to the training fold; remaining
#'   samples are labeled \code{"Testing"}.
#' @param dd A taxon-by-taxon functional similarity matrix (e.g., from
#'   \code{\link{get_similarity_matrix}}).
#' @param weight_index Logical; whether to weight scores by similarity.
#'
#' @return A list of length 2:
#'   \describe{
#'     \item{Element 1 (taxa_list)}{Named list of taxon sets used per
#'       \verb{prank_<p>_Sim_<similarity>} combination.}
#'     \item{Element 2 (score_matrices)}{Named list (one per diversity
#'       score: Shannon, Simpson, Observed, wMRS) of sample-by-cutoff-
#'       combination score matrices (rows named by sample), including a
#'       \code{data} column (\code{"Training"}/\code{"Testing"}).}
#'   }
#'
#' @export
#' @importFrom phyloseq taxa_names prune_taxa sample_data
#' @importFrom dplyr bind_rows mutate select
#' @importFrom tidyr pivot_wider
#' @importFrom tibble column_to_rownames
#' @importFrom reshape2 melt
FMRS_grid_search <- function(range.p, range.similarity, DE.prank, physeq,
                             trainning.ID, dd, weight_index) {

  AUC_CV <- lapply(range.p, function(x, DE.prank, physeq, trainning.ID, dd,
                                     weight_index, range.similarity) {
    Alltaxa <- phyloseq::taxa_names(physeq)
    taxa.can <- DE.prank$taxon[DE.prank$mean_prank <= x]

    if (length(taxa.can) > 0) {
      dd1 <- dd[rownames(dd) %in% Alltaxa, colnames(dd) %in% Alltaxa, drop = FALSE]
      dd1 <- dd1[rownames(dd1) %in% taxa.can, !(colnames(dd1) %in% taxa.can), drop = FALSE]

      result_list <- vector("list", length(range.similarity))
      taxa_list <- vector("list", length(range.similarity))
      idx <- 1

      for (kk0 in range.similarity) {
        weight_taxa.can <- rep(1, length(taxa.can))
        names(weight_taxa.can) <- taxa.can
        dd2 <- dd1[, colSums(dd1 >= kk0) > 0, drop = FALSE]

        if (ncol(dd2) > 0) {
          taxa.additional <- colnames(dd2)
          weight_taxa.additional <- apply(dd2, 2, max)
        } else {
          taxa.additional <- weight_taxa.additional <- NULL
        }

        alltaxa_used <- c(taxa.can, taxa.additional)
        weight <- c(weight_taxa.can, weight_taxa.additional)
        physeq.t.pathogen <- phyloseq::prune_taxa(alltaxa_used, physeq)

        Scores <- Community_diversity_v2(
          phy = physeq.t.pathogen, DE.prank = DE.prank,
          weight_index = weight_index, weight = weight
        )
        Alphadiversity <- data.frame(Scores, phyloseq::sample_data(physeq),
                                     check.names = FALSE)
        Alphadiversity$sample_id <- rownames(Alphadiversity)
        Alphadiversity$data <- "Testing"
        Alphadiversity$data[trainning.ID] <- "Training"

        fig_data <- reshape2::melt(
          Alphadiversity,
          measure.vars = c("Shannon", "Simpson", "Observed", "wMRS"),
          variable.name = "score"
        )
        fig_data$similarity <- kk0

        result_list[[idx]] <- fig_data
        taxa_list[[idx]] <- alltaxa_used
        idx <- idx + 1
      }

      names(taxa_list) <- as.character(range.similarity)
      return(list(do.call(rbind, result_list), taxa_list))
    }
  }, DE.prank = DE.prank, physeq = physeq, trainning.ID = trainning.ID,
  dd = dd, weight_index = weight_index, range.similarity = range.similarity)

  names(AUC_CV) <- as.character(range.p)
  AUC_CV <- Filter(Negate(is.null), AUC_CV)

  AUC_CV_df <- dplyr::bind_rows(lapply(AUC_CV, `[[`, 1), .id = "prank")
  taxa_list <- lapply(AUC_CV, `[[`, 2)

  taxa_list <- lapply(names(taxa_list), function(main_name) {
    sublist <- taxa_list[[main_name]]
    setNames(sublist, paste0("prank_", main_name, "_Sim_", names(sublist)))
  }) %>% unlist(recursive = FALSE)

  score_matrices <- AUC_CV_df %>%
    dplyr::mutate(ColName = paste0("prank_", prank, "_Sim_", similarity)) %>%
    dplyr::select(sample_id, group_status, data, score, value, ColName) %>%
    split(.$score) %>%
    lapply(function(df) {
      df %>%
        dplyr::select(-score) %>%
        tidyr::pivot_wider(names_from = ColName, values_from = value) %>%
        tibble::column_to_rownames(var = "sample_id")
    })

  list(taxa_list, score_matrices)
}

#' Grid search over rank cutoffs for baseline MRS (training)
#'
#' Same purpose as \code{\link{FMRS_grid_search}} but for the baseline MRS
#' method, which uses only the differentially abundant taxon set directly
#' (no functional-similarity-based expansion).
#'
#' @inheritParams FMRS_grid_search
#'
#' @return A list of length 2: a named list of taxon sets per rank cutoff,
#'   and a named list of score matrices (one per diversity score).
#'
#' @export
#' @importFrom phyloseq taxa_names prune_taxa sample_data
#' @importFrom dplyr bind_rows mutate select
#' @importFrom tidyr pivot_wider
#' @importFrom tibble column_to_rownames
#' @importFrom reshape2 melt
MRS_grid_search <- function(range.p, DE.prank, physeq, trainning.ID) {

  AUC_CV <- lapply(range.p, function(x, DE.prank, physeq, trainning.ID) {
    Alltaxa <- phyloseq::taxa_names(physeq)
    taxa.can <- DE.prank$taxon[DE.prank$mean_prank <= x]

    if (length(taxa.can) > 0) {
      physeq.t.pathogen <- phyloseq::prune_taxa(taxa.can, physeq)
      Scores <- Community_diversity_v2(
        phy = physeq.t.pathogen, DE.prank = DE.prank,
        weight_index = FALSE, weight = NULL
      )
      Alphadiversity <- data.frame(Scores, phyloseq::sample_data(physeq),
                                   check.names = FALSE)
      Alphadiversity$sample_id <- rownames(Alphadiversity)
      Alphadiversity$data <- "Testing"
      Alphadiversity$data[trainning.ID] <- "Training"

      fig_data <- reshape2::melt(
        Alphadiversity,
        measure.vars = c("Shannon", "Simpson", "Observed", "wMRS"),
        variable.name = "score"
      )
      return(list(fig_data, taxa.can))
    }
  }, DE.prank = DE.prank, physeq = physeq, trainning.ID = trainning.ID)

  names(AUC_CV) <- as.character(range.p)
  AUC_CV <- Filter(Negate(is.null), AUC_CV)

  AUC_CV_df <- dplyr::bind_rows(lapply(AUC_CV, `[[`, 1), .id = "prank")
  taxa_list <- lapply(AUC_CV, `[[`, 2)
  names(taxa_list) <- paste0("prank_", names(taxa_list))

  score_matrices <- AUC_CV_df %>%
    dplyr::mutate(ColName = paste0("prank_", prank)) %>%
    dplyr::select(sample_id, group_status, data, score, value, ColName) %>%
    split(.$score) %>%
    lapply(function(df) {
      df %>%
        dplyr::select(-score) %>%
        tidyr::pivot_wider(names_from = ColName, values_from = value) %>%
        tibble::column_to_rownames(var = "sample_id")
    })

  list(taxa_list, score_matrices)
}

#' Grid search over rank and similarity cutoffs for FMRS (validation)
#'
#' Validation-time counterpart to \code{\link{FMRS_grid_search}}: computes
#' score matrices for a held-out/testing \code{phyloseq} object across all
#' rank/similarity cutoff combinations.
#'
#' @param range.p Integer vector of rank cutoffs (typically taken from the
#'   optimal cutoffs learned during training).
#' @param range.similarity Numeric vector of similarity cutoffs.
#' @param DE.prank Data frame from \code{\link{Random_sen}} (typically
#'   computed on the full training set, applied to new/held-out data).
#' @param physeq A \code{phyloseq} object (validation/testing samples), with
#'   \code{group_status} in its sample data.
#' @param dd A taxon-by-taxon functional similarity matrix.
#' @param weight_index Logical; whether to weight scores by similarity.
#'
#' @return A named list of score matrices, one per diversity score
#'   (Shannon, Simpson, Observed, wMRS).
#'
#' @export
#' @importFrom phyloseq taxa_names prune_taxa sample_data
#' @importFrom dplyr bind_rows mutate select
#' @importFrom tidyr pivot_wider
#' @importFrom tibble column_to_rownames
#' @importFrom reshape2 melt
FMRS_grid_search_validation <- function(range.p, range.similarity, DE.prank,
                                        physeq, dd, weight_index) {

  AUC_CV <- lapply(range.p, function(x, DE.prank, physeq, dd, weight_index,
                                     range.similarity) {
    Alltaxa <- phyloseq::taxa_names(physeq)
    taxa.can <- DE.prank$taxon[DE.prank$mean_prank <= x]

    if (length(taxa.can) > 0) {
      dd_sub <- dd[rownames(dd) %in% Alltaxa, colnames(dd) %in% Alltaxa, drop = FALSE]
      dd1 <- dd_sub[rownames(dd_sub) %in% taxa.can, !(colnames(dd_sub) %in% taxa.can), drop = FALSE]

      result_list <- vector("list", length(range.similarity))
      taxa_list <- vector("list", length(range.similarity))
      idx <- 1

      for (kk0 in range.similarity) {
        weight_taxa.can <- rep(1, length(taxa.can))
        names(weight_taxa.can) <- taxa.can
        dd2 <- dd1[, colSums(dd1 >= kk0) > 0, drop = FALSE]

        if (ncol(dd2) > 0) {
          taxa.additional <- colnames(dd2)
          weight_taxa.additional <- apply(dd2, 2, max)
        } else {
          taxa.additional <- weight_taxa.additional <- NULL
        }

        alltaxa_used <- c(taxa.can, taxa.additional)
        weight <- c(weight_taxa.can, weight_taxa.additional)
        physeq.t.pathogen <- phyloseq::prune_taxa(alltaxa_used, physeq)

        Scores <- Community_diversity_v2(
          phy = physeq.t.pathogen, DE.prank = DE.prank,
          weight_index = weight_index, weight = weight
        )
        Alphadiversity <- data.frame(Scores, phyloseq::sample_data(physeq),
                                     check.names = FALSE)
        Alphadiversity$sample_id <- rownames(Alphadiversity)

        fig_data <- reshape2::melt(
          Alphadiversity,
          measure.vars = c("Shannon", "Simpson", "Observed", "wMRS"),
          variable.name = "score"
        )
        fig_data$similarity <- kk0

        result_list[[idx]] <- fig_data
        taxa_list[[idx]] <- alltaxa_used
        idx <- idx + 1
      }

      names(taxa_list) <- as.character(range.similarity)
      return(list(do.call(rbind, result_list), taxa_list))
    }
  }, DE.prank = DE.prank, physeq = physeq, dd = dd,
  weight_index = weight_index, range.similarity = range.similarity)

  names(AUC_CV) <- as.character(range.p)
  AUC_CV <- Filter(Negate(is.null), AUC_CV)

  AUC_CV_df <- dplyr::bind_rows(lapply(AUC_CV, `[[`, 1), .id = "prank")
  taxa_list <- lapply(AUC_CV, `[[`, 2)

  taxa_list <- lapply(names(taxa_list), function(main_name) {
    sublist <- taxa_list[[main_name]]
    setNames(sublist, paste0("prank_", main_name, "_Sim_", names(sublist)))
  }) %>% unlist(recursive = FALSE)

  score_matrices <- AUC_CV_df %>%
    dplyr::mutate(ColName = paste0("prank_", prank, "_Sim_", similarity)) %>%
    dplyr::select(sample_id, group_status, score, value, ColName) %>%
    split(.$score) %>%
    lapply(function(df) {
      df %>%
        dplyr::select(-score) %>%
        tidyr::pivot_wider(names_from = ColName, values_from = value) %>%
        tibble::column_to_rownames(var = "sample_id")
    })

  score_matrices
}

#' Grid search over rank cutoffs for baseline MRS (validation)
#'
#' Validation-time counterpart to \code{\link{MRS_grid_search}}.
#'
#' @inheritParams FMRS_grid_search_validation
#'
#' @return A named list of score matrices, one per diversity score.
#'
#' @export
#' @importFrom phyloseq taxa_names prune_taxa sample_data
#' @importFrom dplyr bind_rows mutate select
#' @importFrom tidyr pivot_wider
#' @importFrom tibble column_to_rownames
#' @importFrom reshape2 melt
MRS_grid_search_validation <- function(range.p, DE.prank, physeq) {

  AUC_CV <- lapply(range.p, function(x, DE.prank, physeq) {
    Alltaxa <- phyloseq::taxa_names(physeq)
    taxa.can <- DE.prank$taxon[DE.prank$mean_prank <= x]

    if (length(taxa.can) > 0) {
      physeq.t.pathogen <- phyloseq::prune_taxa(taxa.can, physeq)
      Scores <- Community_diversity_v2(
        phy = physeq.t.pathogen, DE.prank = DE.prank,
        weight_index = FALSE, weight = NULL
      )
      Alphadiversity <- data.frame(Scores, phyloseq::sample_data(physeq),
                                   check.names = FALSE)
      Alphadiversity$sample_id <- rownames(Alphadiversity)

      fig_data <- reshape2::melt(
        Alphadiversity,
        measure.vars = c("Shannon", "Simpson", "Observed", "wMRS"),
        variable.name = "score"
      )
      return(list(fig_data, taxa.can))
    }
  }, DE.prank = DE.prank, physeq = physeq)

  names(AUC_CV) <- as.character(range.p)
  AUC_CV <- Filter(Negate(is.null), AUC_CV)

  AUC_CV_df <- dplyr::bind_rows(lapply(AUC_CV, `[[`, 1), .id = "prank")
  taxa_list <- lapply(AUC_CV, `[[`, 2)
  names(taxa_list) <- paste0("prank_", names(taxa_list))

  score_matrices <- AUC_CV_df %>%
    dplyr::mutate(ColName = paste0("prank_", prank)) %>%
    dplyr::select(sample_id, group_status, score, value, ColName) %>%
    split(.$score) %>%
    lapply(function(df) {
      df %>%
        dplyr::select(-score) %>%
        tidyr::pivot_wider(names_from = ColName, values_from = value) %>%
        tibble::column_to_rownames(var = "sample_id")
    })

  score_matrices
}
