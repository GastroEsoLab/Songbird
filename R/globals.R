# Declarations for R CMD check.

# Column names used inside data.table and ggplot2 expressions (non-standard evaluation)
utils::globalVariables(c(
  ".", "Chr", "Chr1", "Count.Over", "Count.Upstream", "End", "End1", "End2", "Length", "Name",
  "Norm.Count.Over", "Norm.Count.Upstream", "OlapCount", "R1_direction", "R2_direction",
  "Start", "Start1", "Start2", "Strandedness", "adj_reads", "binName", "bin_number", "doublet", "from",
  "bin", "tile", "N", "S", "C"
))

#' @importFrom stats aggregate density median quantile var
NULL
