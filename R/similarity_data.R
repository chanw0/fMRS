# ---------------------------------------------------------------------------
# Functional similarity matrix data and accessors
# Matrices are keyed by distance_method x functional_profile combination:
#   distance_method:    correlation, Sorensen, wJaccard
#   functional_profile: ec, ko
# ---------------------------------------------------------------------------

#' Compact taxon-taxon functional similarity matrices
#'
#' A named list of compact-storage functional similarity matrices, one per
#' combination of \code{distance_method} (\code{"correlation"},
#' \code{"Sorensen"}, \code{"wJaccard"}) and \code{functional_profile}
#' (\code{"ec"}, \code{"ko"}) used to quantify pairwise functional similarity
#' between taxa. Higher values indicate greater functional similarity.
#' Matrices are symmetric with a unit diagonal and off-diagonal values in
#' \verb{[0, 1]}.
#'
#' Storage is compacted internally (upper-triangle only, integer-packed at
#' 4-decimal precision); this has no effect on downstream use since
#' \code{\link{get_similarity_matrix}} always returns a full, reconstructed
#' numeric matrix. A small fraction (<0.5%) of similarity values very close
#' to a 0.05-increment cutoff boundary may have their threshold membership
#' altered by rounding; this is an accepted precision/storage tradeoff with
#' negligible practical impact given the scale of these matrices and typical
#' pipeline usage. Each list element also stores its own
#' \code{distance_method} and \code{functional_profile} fields, which
#' \code{\link{get_similarity_matrix}} matches against directly
#' (independent of the list element's name).
#'
#' @format A named list of 6 internal \code{compact_similarity} objects. Do
#'   not access list elements directly; use
#'   \code{\link{get_similarity_matrix}} and
#'   \code{\link{list_similarity_matrices}} instead.
#' @source Generated in \code{data-raw/similarity_matrices.R} from source
#'   files listed in \code{data-raw/raw_similarity/manifest.csv}.
#' @examples
#' list_similarity_matrices()
#' dd <- get_similarity_matrix(distance_method = "correlation", functional_profile = "ko")
#' dim(dd)
"similarity_matrices_compact"

#' Reconstruct a full matrix from compact storage
#' @param x A \code{compact_similarity}-class list.
#' @return A full symmetric numeric matrix with taxon names as dimnames.
#' @keywords internal
#' @noRd
.decompress_similarity <- function(x) {
  m <- matrix(0L, x$n, x$n, dimnames = list(x$taxa, x$taxa))
  m[upper.tri(m)] <- x$values
  m <- m + t(m)
  m <- m / x$scale
  diag(m) <- 1
  m
}

#' Retrieve a functional similarity matrix by distance method and profile
#'
#' Reconstructs and returns the full taxon-by-taxon functional similarity
#' matrix for a given combination of distance/similarity method and
#' functional profiling approach, bundled with the package in compact
#' storage. Matching is case-insensitive and independent of the internal
#' naming convention used for list element names.
#'
#' @param distance_method Character; the distance/similarity metric used to
#'   build the matrix. One of \code{"correlation"}, \code{"Sorensen"},
#'   \code{"wJaccard"} (case-insensitive).
#' @param functional_profile Character; the functional profiling approach
#'   used. One of \code{"ec"}, \code{"ko"} (case-insensitive).
#'
#' @return A numeric taxon-by-taxon similarity matrix, symmetric with unit
#'   diagonal, suitable for use as the \code{dd} argument in
#'   \code{FMRS_grid_search()} and related functions.
#'
#' @export
#' @examples
#' dd <- get_similarity_matrix("correlation", "ko")
#' dim(dd)
get_similarity_matrix <- function(distance_method, functional_profile) {
  if (!exists("similarity_matrices_compact")) {
    stop("Package data `similarity_matrices_compact` not found. ",
         "Is the package installed correctly?")
  }

  has_metadata <- vapply(similarity_matrices_compact, function(x) {
    !is.null(x$distance_method) && !is.null(x$functional_profile) &&
      nzchar(x$distance_method) && nzchar(x$functional_profile)
  }, logical(1))

  if (!all(has_metadata)) {
    stop("`similarity_matrices_compact` is missing distance_method/",
         "functional_profile metadata on ", sum(!has_metadata), " of ",
         length(has_metadata), " entries. The bundled data may be stale; ",
         "re-run `data-raw/similarity_matrices.R` and reinstall the package.")
  }

  match_idx <- which(vapply(similarity_matrices_compact, function(x) {
    tolower(x$distance_method) == tolower(distance_method) &&
      tolower(x$functional_profile) == tolower(functional_profile)
  }, logical(1)))

  if (length(match_idx) == 0) {
    combos <- list_similarity_matrices()
    avail_str <- paste0(" - ", combos$distance_method, " / ", combos$functional_profile)
    stop("No similarity matrix for distance_method = '", distance_method,
         "', functional_profile = '", functional_profile, "'.\n",
         "Available combinations:\n", paste(avail_str, collapse = "\n"))
  }

  .decompress_similarity(similarity_matrices_compact[[match_idx[1]]])
}

#' List available functional similarity matrix combinations
#'
#' @return A data frame with columns \code{distance_method} and
#'   \code{functional_profile}, one row per matrix bundled with the package.
#' @export
#' @examples
#' list_similarity_matrices()
list_similarity_matrices <- function() {
  out <- do.call(rbind, lapply(similarity_matrices_compact, function(x) {
    data.frame(
      distance_method = x$distance_method,
      functional_profile = x$functional_profile,
      stringsAsFactors = FALSE
    )
  }))
  rownames(out) <- NULL
  out
}

#' Check a similarity matrix's taxon coverage against a phyloseq object
#'
#' Verifies how many taxa in a \code{phyloseq} object are present in a
#' given similarity matrix, and warns if coverage is incomplete before
#' running \code{FMRS_grid_search()}.
#'
#' @param dd A taxon-by-taxon similarity matrix (e.g., from
#'   \code{\link{get_similarity_matrix}}).
#' @param physeq A \code{phyloseq} object.
#'
#' @return Invisibly returns a list with \code{n_matched} and
#'   \code{missing_taxa}.
#' @export
#' @importFrom phyloseq taxa_names
check_similarity_coverage <- function(dd, physeq) {
  taxa <- phyloseq::taxa_names(physeq)
  matched <- intersect(taxa, rownames(dd))
  missing <- setdiff(taxa, rownames(dd))
  if (length(missing) > 0) {
    warning(length(missing), " of ", length(taxa),
            " taxa in `physeq` are not present in the similarity matrix.")
  }
  invisible(list(n_matched = length(matched), missing_taxa = missing))
}
