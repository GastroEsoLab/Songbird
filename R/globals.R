# Declarations for R CMD check.

# Column names used inside data.table and ggplot2 expressions (non-standard evaluation)
utils::globalVariables(c(
  ".", "Chr", "Chr1", "Count.Over", "Count.Upstream", "End", "End1", "End2", "Length", "Name",
  "Norm.Count.Over", "Norm.Count.Upstream", "OlapCount", "R1_direction", "R2_direction",
  "Start", "Start1", "Start2", "Strandedness", "adj_reads", "binName", "bin_number", "doublet", "from",
  "bin", "tile", "N", "S", "C",
  "D_sig", "D_bg", "p1", "p2", "sA", "sB", "startA", "startB", "lo", "hi", "d",
  "x", "ok", "L", "E", "Ds", "Db", "hmm", "reads", "seg", "depth_cn", "overlap_roll", "adjacency_roll",
  "run", "x0", "x1", "overlap_cn", "label", "flagged", "X", "Y", "mid", "chr", "s2", "dex",
  "y", "state", "slope", "lx", "ly", "k", "intercept", "fit", "tx", "ty", "log10N", "log10reads"
))

#' @importFrom stats aggregate density median quantile var
NULL
