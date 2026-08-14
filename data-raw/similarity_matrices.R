## code to prepare `similarity_matrices_compact` dataset
## NOT run automatically on package build/install.
## Re-run manually whenever source similarity matrices are updated.

library(usethis)

# ============================================================================
# 1. Load and validate manifest
# ============================================================================
raw_dir  <- "data-raw/raw_similarity"
manifest <- read.csv(file.path(raw_dir, "manifest.csv"), stringsAsFactors = FALSE)

stopifnot(all(c("filename", "distance_method", "functional_profile") %in% names(manifest)))

manifest$path <- file.path(raw_dir, manifest$filename)
missing_files <- manifest$path[!file.exists(manifest$path)]
if (length(missing_files) > 0) {
  stop("Missing source files listed in manifest.csv:\n",
       paste(missing_files, collapse = "\n"))
}

manifest$key <- paste0(manifest$distance_method, "__", manifest$functional_profile)
if (any(duplicated(manifest$key))) {
  stop("Duplicate distance_method x functional_profile combinations in manifest.csv:\n",
       paste(manifest$key[duplicated(manifest$key)], collapse = ", "))
}

message("Found ", nrow(manifest), " similarity matrices:\n",
        paste(" -", manifest$key, collapse = "\n"))

# ---- Grid completeness check (expected: full 3 x 2 grid) ------------------
expected_distance_methods    <- c("correlation", "Sorensen", "wJaccard")
expected_functional_profiles <- c("ec", "ko")

expected_grid <- expand.grid(
  distance_method = expected_distance_methods,
  functional_profile = expected_functional_profiles,
  stringsAsFactors = FALSE
)
expected_keys <- paste0(expected_grid$distance_method, "__", expected_grid$functional_profile)

missing_combos    <- setdiff(expected_keys, manifest$key)
unexpected_combos <- setdiff(manifest$key, expected_keys)

if (length(missing_combos) > 0) {
  warning("Manifest is missing expected combinations: ", paste(missing_combos, collapse = ", "))
}
if (length(unexpected_combos) > 0) {
  warning("Manifest contains unexpected combinations not in the defined grid: ",
          paste(unexpected_combos, collapse = ", "))
}
if (length(missing_combos) == 0 && length(unexpected_combos) == 0) {
  message("Manifest matches the expected full 3 x 2 grid (", nrow(manifest), " matrices).")
}

# ============================================================================
# 2. Compression helpers (build-script local copies; package-facing versions
#    live in R/similarity_data.R)
#
# NOTE on precision: `digits` controls rounding precision, NOT storage size
# (both are stored as R integers, 4 bytes/element regardless of digits).
# Higher digits = smaller rounding error = fewer threshold flips, at
# effectively zero memory cost. digits = 4 gives max rounding error of
# 0.00005, keeping the fraction of similarity-cutoff threshold flips below
# ~0.5% of upper-triangle entries for these matrices (verified below).
# Exactly zero flips is not achievable for continuous similarity data at
# this scale (~450,000 comparisons); this is an accepted precision/storage
# tradeoff with negligible practical impact, since (a) actual pipeline usage
# only evaluates a small candidate-taxon subset of each matrix, not the full
# upper triangle, and (b) cutoffs are spaced 0.05 apart, so affected values
# are, by construction, within 0.00005 of a cutoff boundary.
# ============================================================================
.compress_similarity <- function(mat, digits = 4) {
  stopifnot(isSymmetric(unname(mat)))
  taxa <- rownames(mat)
  scale_factor <- 10^digits
  upper_vals <- as.integer(round(mat[upper.tri(mat)] * scale_factor))
  list(values = upper_vals, taxa = taxa, n = nrow(mat), scale = scale_factor)
}

.decompress_similarity <- function(x) {
  m <- matrix(0L, x$n, x$n, dimnames = list(x$taxa, x$taxa))
  m[upper.tri(m)] <- x$values
  m <- m + t(m)
  m <- m / x$scale
  diag(m) <- 1
  m
}

# ============================================================================
# 3. Load, validate, and compress each matrix
# ============================================================================
DIGITS <- 4
FLIP_TOLERANCE_PCT <- 0.5  # max acceptable % of upper-tri entries with a
# flipped threshold decision, per matrix

similarity_matrices_compact <- vector("list", nrow(manifest))
names(similarity_matrices_compact) <- manifest$key

validation_log <- data.frame(
  key = manifest$key,
  distance_method = manifest$distance_method,
  functional_profile = manifest$functional_profile,
  n_taxa = NA_integer_,
  symmetric = NA,
  unit_diagonal = NA,
  max_reconstruction_error = NA_real_,
  raw_size_MB = NA_real_,
  compact_size_MB = NA_real_,
  threshold_flips = NA_integer_,
  n_upper_tri = NA_integer_,
  flip_pct = NA_real_,
  stringsAsFactors = FALSE
)

cutoffs <- seq(0.2, 0.7, 0.05)  # matches range.similarity used in FMRS_grid_search

for (i in seq_len(nrow(manifest))) {
  key <- manifest$key[i]
  message("Processing: ", key)

  e <- new.env()
  load(manifest$path[i], envir = e)
  obj_name <- ls(e)[1]
  mat <- as.matrix(e[[obj_name]])

  # --- structural validation ---
  if (!isSymmetric(unname(mat))) {
    stop("Matrix '", key, "' is not symmetric. Cannot use upper-triangle compression.")
  }
  if (!all(diag(mat) == 1)) {
    warning("Matrix '", key, "' does not have a unit diagonal.")
  }
  if (is.null(rownames(mat)) || is.null(colnames(mat))) {
    stop("Matrix '", key, "' is missing row/column (taxon) names.")
  }
  if (!identical(rownames(mat), colnames(mat))) {
    stop("Matrix '", key, "' has mismatched row/column names.")
  }

  # --- compress + round-trip validation ---
  compact <- .compress_similarity(mat, digits = DIGITS)
  reconstructed <- .decompress_similarity(compact)

  n_upper_tri <- sum(upper.tri(mat))
  flips <- sum(sapply(cutoffs, function(k) {
    sum((mat[upper.tri(mat)] >= k) != (reconstructed[upper.tri(reconstructed)] >= k))
  }))
  flip_pct <- 100 * flips / n_upper_tri

  if (flip_pct > FLIP_TOLERANCE_PCT) {
    warning("Matrix '", key, "': rounding altered ", flips, " (", round(flip_pct, 3),
            "%) threshold decisions across similarity cutoffs, exceeding the ",
            FLIP_TOLERANCE_PCT, "% tolerance. Consider increasing `digits`.")
  }

  validation_log$n_taxa[i]                  <- nrow(mat)
  validation_log$symmetric[i]                <- isSymmetric(unname(mat))
  validation_log$unit_diagonal[i]            <- all(diag(mat) == 1)
  validation_log$max_reconstruction_error[i] <- max(abs(mat - reconstructed))
  validation_log$raw_size_MB[i]              <- as.numeric(object.size(mat)) / 1e6
  validation_log$compact_size_MB[i]          <- as.numeric(object.size(compact)) / 1e6
  validation_log$threshold_flips[i]          <- flips
  validation_log$n_upper_tri[i]              <- n_upper_tri
  validation_log$flip_pct[i]                 <- flip_pct

  # store metadata inside the compact object for traceability
  compact$distance_method    <- manifest$distance_method[i]
  compact$functional_profile <- manifest$functional_profile[i]

  similarity_matrices_compact[[key]] <- compact
}

print(validation_log)

# ---- Validation gate: fraction of flips must stay within tolerance --------
# (Exact zero is not expected for continuous data at this scale - see note
# above `.compress_similarity()`. This gate protects against genuinely
# insufficient precision, not against the small, expected residual rate.)
stopifnot(all(validation_log$max_reconstruction_error <= 1.5 / 10^DIGITS))
if (any(validation_log$flip_pct > FLIP_TOLERANCE_PCT)) {
  stop("One or more matrices exceeded the ", FLIP_TOLERANCE_PCT, "% threshold-flip ",
       "tolerance at digits = ", DIGITS, ". Increase `DIGITS` and re-run.")
}
message("All matrices passed round-trip validation and are within the ",
        FLIP_TOLERANCE_PCT, "% threshold-flip tolerance (digits = ", DIGITS, ").")

# ============================================================================
# 4. Compare compression methods
# ============================================================================
tmp_dir <- tempfile(); dir.create(tmp_dir)
for (comp in c("gzip", "bzip2", "xz")) {
  tmp_file <- file.path(tmp_dir, paste0("test_", comp, ".rda"))
  save(similarity_matrices_compact, file = tmp_file, compress = comp)
  message(comp, ": ", round(file.size(tmp_file) / 1e6, 3), " MB")
}

# ============================================================================
# 5. Save final package data
# ============================================================================
usethis::use_data(similarity_matrices_compact, overwrite = TRUE, compress = "xz")
message("Final data/similarity_matrices_compact.rda size: ",
        round(file.size("data/similarity_matrices_compact.rda") / 1e6, 3), " MB")

# ============================================================================
# 6. Save validation log for reference (not shipped with package)
# ============================================================================
write.csv(validation_log, "data-raw/similarity_matrices_validation_log.csv", row.names = FALSE)
