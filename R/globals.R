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
  "y", "state", "slope", "lx", "ly", "k", "intercept", "fit", "tx", "ty", "log10N", "log10reads",
  # split_merged_bam
  "cell_id", "mapped", "seqnames", "seqlength", "grp", "bam_i", "chunk", "orphans", "pairs", "duplicates",
  "fragments", "row", "r1", "width", "lead", "trail", "u5", "mrnm", "score", "n1", "n2", "qname", "u51", "u52",
  "rev1", "rev2", "k_lo", "k_lo_rev", "k_hi", "k_hi_rev", "n_key", "pscore", "chr1", "chr2", "pos1", "pos2",
  "width1", "width2", "mapq1", "mapq2", "start1", "start2", "cigar", "flag", "pos", "mapq", "contigs", "name",
  "r2", "qcfail", "qcfail1", "qcfail2", "kc_lo", "kc_hi", "qc_both", "nchr", "n", "i.mapped", "weight", "idx",
  "rank", "multi",
  # 1.8.0: chip contamination (chipContamination.R) and chip QC maps (plotChipQC.R)
  "a", "b", "w", "nw", "experiment", "control", "M", "s", "column", "tw", "tw_all", "sr", "sc", "cls", "na", "nb",
  "xa", "xb", "Ma", "Mb", "dr", "dc", "ep", "null_pairs", "null_twins", "chance_pairs", "own", "kchance", "expct",
  "D", "dbin", "region", "kap", "hop", "wt", "k_new", "i.k_new", "mu", "chi2", "df", "phi", "ha", "hb", "resid_line",
  "typ", "phi_p", "h_rec", "Md", "inr", "contam_hop", "contam_local", "contam_local_model", "contam_noindex",
  "exchange_share", "d_lo", "twins", "chance", "excess", "exposure", "o1", "o2", "kappa", "source",
  "chip_column", "chip_row", "fill", "xmin", "xmax", "ymin", "ymax", "vj", "c1", "c2", "v",
  # 1.18.0: crossings (crossings.R)
  "L1", "same", "odd", "obs", "r"
))

#' @importFrom stats aggregate density median quantile var
NULL
