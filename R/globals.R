# ---------------------------------------------------------------------------
# Suppress R CMD check NOTEs for non-standard evaluation (NSE) variables
# ---------------------------------------------------------------------------
#
# The names below are column names referenced via non-standard evaluation
# inside dplyr::mutate()/select() calls (`prank`, `similarity`, `sample_id`,
# `group_status`, `data`, `score`, `value`, `ColName`, `taxon`, `lfc`), the
# placeholder `.` used in magrittr pipes, and `similarity_matrices_compact`,
# a lazy-loaded package dataset referenced directly by name. None of these
# are actually undefined; this declaration only silences R CMD check's
# static analysis, which cannot distinguish NSE column references from
# missing global variables.
utils::globalVariables(c(
  ".", "ColName", "data", "group_status", "lfc", "prank", "sample_id",
  "score", "similarity", "similarity_matrices_compact", "taxon", "value"
))
