# ---------------------------------------------------------------------------
# Community diversity / Microbiome Risk Score (MRS) calculation
# ---------------------------------------------------------------------------

#' Compute community diversity scores including weighted MRS (wMRS)
#'
#' Computes Shannon, Simpson, and Observed-richness scores from relative
#' abundances, plus a fourth score, \code{wMRS}, which incorporates
#' per-taxon differential abundance effect sizes (\code{mean_lfc} from
#' \code{\link{Random_sen}}) into the diversity calculation. Scores may
#' optionally be weighted by an external per-taxon weight vector (e.g.,
#' functional similarity-derived weights). This is the core Microbiome Risk
#' Score (MRS) / Functional MRS (FMRS) scoring function used throughout the
#' grid-search and validation pipeline.
#'
#' @param phy A \code{phyloseq} object.
#' @param DE.prank A data frame with columns \code{taxon} and \code{mean_lfc}
#'   (e.g., output of \code{\link{Random_sen}}).
#' @param weight_index Logical; if \code{TRUE}, weight scores by \code{weight}.
#' @param weight Named numeric vector of per-taxon weights, required if
#'   \code{weight_index = TRUE}. Names must include all taxa in \code{phy}.
#'
#' @return A data frame (samples x scores) with columns \code{Shannon},
#'   \code{Simpson}, \code{Observed}, \code{wMRS}.
#'
#' @export
#' @importFrom phyloseq transform_sample_counts otu_table taxa_are_rows taxa_names
#'
#' @examples
#' \dontrun{
#' scores <- Community_diversity_v2(my_physeq, DE.prank, weight_index = FALSE)
#' }
Community_diversity_v2 <- function(phy, DE.prank, weight_index = FALSE, weight = NULL) {
  physeq.ra <- phyloseq::transform_sample_counts(
    phy, function(x) if (sum(x) == 0) x else x / sum(x)
  )
  otu <- as(phyloseq::otu_table(physeq.ra), "matrix")
  if (!phyloseq::taxa_are_rows(physeq.ra)) {
    otu <- t(otu)
  }

  effectsize <- DE.prank$mean_lfc
  names(effectsize) <- DE.prank$taxon
  effectsize <- effectsize[phyloseq::taxa_names(physeq.ra)]

  if (weight_index) {
    weight <- weight[phyloseq::taxa_names(physeq.ra)]
    Scores <- apply(otu, 2, function(x, ww) {
      yy <- ifelse(x > 0, x * log(x), 0)
      yy2 <- ifelse(x > 0, log(x), 0)
      c(sum(ww * yy), sum(ww * x^2), sum((x > 0) * ww), sum(ww * effectsize * yy2))
    }, ww = weight)
  } else {
    Scores <- apply(otu, 2, function(x) {
      yy <- ifelse(x > 0, x * log(x), 0)
      yy2 <- ifelse(x > 0, log(x), 0)
      c(sum(yy), sum(x^2), sum(x > 0), sum(effectsize * yy2))
    })
  }

  Scores <- as.data.frame(t(Scores))
  colnames(Scores) <- c("Shannon", "Simpson", "Observed", "wMRS")
  Scores
}
