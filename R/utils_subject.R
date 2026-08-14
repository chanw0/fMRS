# ---------------------------------------------------------------------------
# Input validation and minimal defaulting for phyloseq objects used
# throughout the FMRS/MRS pipeline
# ---------------------------------------------------------------------------

#' Validate a phyloseq object for FMRS/MRS analysis
#'
#' Ensures a \code{phyloseq} object's sample data meets the requirements of
#' the FMRS/MRS pipeline:
#' \itemize{
#'   \item \strong{\code{group_status}}: \strong{required, never defaulted}.
#'     Must be present with exactly two non-missing levels (e.g.,
#'     \code{"control"}/\code{"case"}). An error is raised if missing,
#'     incomplete, or does not have exactly two levels, since group
#'     assignment cannot be inferred.
#'   \item \strong{\code{subject_id}}: if missing, sample names (row names
#'     of sample data) are used as subject IDs — the appropriate default for
#'     cross-sectional data with one sample per subject.
#' }
#'
#' Call this once per \code{phyloseq} object at the start of an analysis
#' (e.g., inside \code{\link{run_fmrs_pipeline}}); all other FMRS/MRS
#' functions assume \code{group_status} and \code{subject_id} are already
#' present and valid, and do not repeat this validation/defaulting logic.
#'
#' @param physeq A \code{phyloseq} object.
#'
#' @return The input \code{physeq} object, with a \code{subject_id} column
#'   added to its sample data if one was not already present.
#'
#' @export
#' @importFrom phyloseq sample_data sample_names
#'
#' @examples
#' \dontrun{
#' physeq_train <- validate_physeq(physeq_train)
#' physeq_test  <- validate_physeq(physeq_test)
#' }
validate_physeq <- function(physeq) {

  if (!inherits(physeq, "phyloseq")) {
    stop("`physeq` must be a phyloseq object.")
  }

  meta <- as(phyloseq::sample_data(physeq), "data.frame")
  sample_names_orig <- phyloseq::sample_names(physeq)

  # ---- group_status: required, never defaulted ---------------------------
  if (!"group_status" %in% colnames(meta)) {
    stop("`physeq` sample data must contain a `group_status` column ",
         "(e.g., \"control\"/\"case\").")
  }
  if (any(is.na(meta$group_status))) {
    stop("`group_status` contains missing values.")
  }
  n_levels <- length(unique(as.character(meta$group_status)))
  if (n_levels != 2) {
    stop("`group_status` must have exactly 2 levels; found ", n_levels, ": ",
         paste(unique(as.character(meta$group_status)), collapse = ", "))
  }

  # ---- subject_id: fallback to sample names -------------------------------
  if (!"subject_id" %in% colnames(meta)) {
    message("No `subject_id` column found; using sample names as ",
            "`subject_id` (appropriate for cross-sectional data with one ",
            "sample per subject).")
    meta$subject_id <- sample_names_orig
    rownames(meta) <- sample_names_orig
    phyloseq::sample_data(physeq) <- phyloseq::sample_data(meta)
  } else if (any(is.na(meta$subject_id))) {
    stop("`subject_id` contains missing values.")
  }

  physeq
}

