# qc_overall (1.9.0, design R3): one QC verdict from cell_qc_score, overlap_qc and cell_offset_F, on songbird-like
# objects with constructed colData. Synthetic values only.

# object with the given colData columns (one row per cell), a dummy assay and optional metadata
qo_sce <- function(cd, md = NULL) {
  n <- nrow(cd)
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = matrix(0, 2, n)))
  colnames(sce) <- paste0("cell", seq_len(n))
  for (v in names(cd)) SummarizedExperiment::colData(sce)[[v]] <- cd[[v]]
  if (!is.null(md)) S4Vectors::metadata(sce) <- md
  sce
}

# a cell that every source has assessed and that passes every check, repeated n times
qo_cd <- function(n) {
  data.frame(qc_flags = rep("", n), qc_class = "pass", qc_top_state = FALSE, qc_karyotype = FALSE,
             qc_missing_chromosome = FALSE, qc_depth_vs_hmm = FALSE, qc_shallow = FALSE, qc_above_range = FALSE,
             qc_adjacency = FALSE, qc_pass = TRUE, ploidy_source = "hmm", F_status = "ok",
             stringsAsFactors = FALSE)
}

QO_FAIL <- c("contam_local", "contam_noindex", "above_range", "hmm_top_state", "missing_chromosome", "F_unreliable",
             "no_call")
# 1.18.0: two more warn checks in the defaults, low_depth and overlap_adjacency; 1.21.0: adjacency out of the defaults
QO_WARN_120 <- c("low_library", "S_phase", "hopping_high", "karyotype", "depth_vs_hmm", "adjacency", "scale_disagreement",
                 "off_mode", "scale_status", "low_depth", "overlap_adjacency")
QO_WARN <- setdiff(QO_WARN_120, "adjacency")
QO_OVERLAP <- c("qc_top_state", "qc_karyotype", "qc_missing_chromosome", "qc_depth_vs_hmm", "qc_shallow",
                "qc_above_range", "qc_adjacency")

test_that("the defaults are the fail and warn sets of the design", {
  f <- formals(qc_overall)
  expect_equal(eval(f$fail), QO_FAIL)
  expect_equal(eval(f$warn), QO_WARN)
})

test_that("scale_disagreement compares scale_ploidy with hmm_ploidy (1.12.0)", {
  cd <- qo_cd(8)
  cd$hmm_ploidy <-   c(2.00, 2.00, 2.00, 4.00, 2.00, NA,   2.00, 3.00)
  cd$scale_ploidy <- c(2.05, 2.75, 2.76, 3.10, NA,   2.00, 1.20, 3.00)
  out <- qc_overall(qo_sce(cd))
  # new minus old, in copies
  expect_equal(out$scale_agreement, cd$scale_ploidy - cd$hmm_ploidy)
  # fires above the limit only (0.75 itself does not fire), in both directions; warn by default
  fired <- grepl("scale_disagreement", out$qc_overall_flags)
  expect_equal(fired, c(FALSE, FALSE, TRUE, TRUE, FALSE, FALSE, TRUE, FALSE))
  expect_equal(out$qc_overall, c("pass", "pass", "warn", "warn", "pass", "pass", "warn", "pass"))
  expect_equal(out$qc_overall_score, c(0L, 0L, 1L, 1L, 0L, 0L, 1L, 0L))
  # a cell without one of the two numbers is marked, not counted
  expect_equal(out$qc_overall_flags[5:6], rep("scale_not_assessed", 2))
  expect_equal(out$qc_overall_flags[c(1, 2, 8)], rep("", 3))
  # the limit is an argument, and the check can fail the cell
  expect_equal(grepl("scale_disagreement", qc_overall(qo_sce(cd), max_scale_diff = 1)$qc_overall_flags),
               c(FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE))
  expect_true(grepl("scale_disagreement", qc_overall(qo_sce(cd), max_scale_diff = 0.7)$qc_overall_flags[2]))
  strict <- qc_overall(qo_sce(cd), fail = c(QO_FAIL, "scale_disagreement"))
  expect_equal(strict$qc_overall, c("pass", "pass", "fail", "fail", "pass", "pass", "fail", "pass"))
  expect_equal(S4Vectors::metadata(out)$qc_overall$max_scale_diff, 0.75)
  expect_error(qc_overall(qo_sce(cd), max_scale_diff = -1), "max_scale_diff")
  # another check wins over the warning, and both are listed
  cd$F_status[3] <- "unreliable"
  both <- qc_overall(qo_sce(cd))
  expect_equal(both$qc_overall[3], "fail")
  expect_equal(both$qc_overall_flags[3], "F_unreliable;scale_disagreement")
})

test_that("scale_disagreement: second runs, column types, non-finite values and ploidy_source (1.12.0)", {
  cd <- qo_cd(3); cd$hmm_ploidy <- c(2, 2, 2); cd$scale_ploidy <- c(2, 3, 4)
  o1 <- qc_overall(qo_sce(cd))
  expect_equal(o1$scale_agreement, c(0, 1, 2))
  # a second run gives the same object, and adds one column to the three of 1.9.0
  expect_identical(SummarizedExperiment::colData(qc_overall(o1)), SummarizedExperiment::colData(o1))
  expect_setequal(setdiff(names(SummarizedExperiment::colData(o1)), names(cd)),
                  c("qc_overall", "qc_overall_flags", "qc_overall_score", "scale_agreement"))
  # no stale column when one of the two estimates is gone at the second run
  a <- o1; a$hmm_ploidy <- NULL; a <- qc_overall(a)
  expect_false("scale_agreement" %in% names(SummarizedExperiment::colData(a)))
  # 1.15.0: without hmm_ploidy the old estimate was not run, so its checks are not marked (was "scale_not_assessed")
  expect_equal(a$qc_overall_flags, rep("", 3))
  b <- o1; b$scale_ploidy <- NULL; b <- qc_overall(b)
  expect_false("scale_agreement" %in% names(SummarizedExperiment::colData(b)))
  expect_equal(b$qc_overall_flags, rep("", 3))
  # the check taken out on an object that has both estimates: no flag, no marker, the difference is still written
  cd2 <- qo_cd(3); cd2$hmm_ploidy <- c(2, 2, NA); cd2$scale_ploidy <- c(2, 4, 2)
  off <- qc_overall(qo_sce(cd2), warn = setdiff(QO_WARN, "scale_disagreement"))
  expect_equal(off$qc_overall_flags, rep("", 3))
  expect_equal(off$qc_overall_score, rep(0L, 3))
  expect_equal(off$scale_agreement, c(0, 2, NA))
  # a factor is read by its values, not by its level codes; a logical column is an error
  cf <- qo_cd(3); cf$hmm_ploidy <- c(2, 2, 2); cf$scale_ploidy <- factor(c("2.1", "3.9", "2.0"))
  of <- qc_overall(qo_sce(cf))
  expect_equal(of$scale_agreement, c(0.1, 1.9, 0))
  expect_equal(grepl("scale_disagreement", of$qc_overall_flags), c(FALSE, TRUE, FALSE))
  cf$scale_ploidy <- c(TRUE, FALSE, NA)
  expect_error(qc_overall(qo_sce(cf)), "scale_ploidy")
  # non-finite values: not assessed, marked, NA in the column
  ci <- qo_cd(4); ci$hmm_ploidy <- c(2, 2, Inf, 2); ci$scale_ploidy <- c(Inf, NaN, 2, 2)
  oi <- qc_overall(qo_sce(ci))
  expect_equal(oi$scale_agreement, c(NA, NA, NA, 0))
  expect_equal(oi$qc_overall_flags, c(rep("scale_not_assessed", 3), ""))
  expect_equal(oi$qc_overall, rep("pass", 4))
  # hmm_ploidy is compared only where it is the ploidy of the cell
  cs <- qo_cd(4); cs$hmm_ploidy <- c(3.2, 3.5, 9, 3); cs$scale_ploidy <- c(2, 2, 6, 2)
  cs$ploidy_source <- c("pooled_ratio", "too_shallow", "above_range", "hmm")
  cs$qc_shallow[2] <- TRUE; cs$qc_above_range[3] <- TRUE
  os <- qc_overall(qo_sce(cs))
  expect_equal(grepl("scale_disagreement", os$qc_overall_flags), c(FALSE, FALSE, FALSE, TRUE))
  expect_equal(os$scale_agreement, c(NA, NA, NA, -1))
  expect_equal(os$qc_overall_score, c(0L, 1L, 1L, 1L))
  # the limit must be one positive number
  for (bad in list(0, NA, c(1, 2), TRUE, "a")) expect_error(qc_overall(qo_sce(cd), max_scale_diff = bad), "max_scale_diff")
})

test_that("scale_disagreement and the rule 'NA when nothing is assessed' (1.12.0)", {
  two <- data.frame(hmm_ploidy = c(2, 2, NA), scale_ploidy = c(2, 4, 2))
  out <- qc_overall(qo_sce(two), fail = character(0), warn = "scale_disagreement")
  expect_equal(out$qc_overall, c("pass", "warn", NA))
  expect_equal(out$qc_overall_flags, c("", "scale_disagreement", "scale_not_assessed"))
  only_old <- qc_overall(qo_sce(data.frame(hmm_ploidy = c(2, 2))), fail = character(0), warn = "scale_disagreement")
  expect_true(all(is.na(only_old$qc_overall)))
  expect_equal(only_old$qc_overall_flags, c("", ""))
})

test_that("off_mode is read from qc_off_mode of ploidy_mode_qc (1.13.0)", {
  cd <- qo_cd(4); cd$qc_off_mode <- c(FALSE, TRUE, NA, TRUE)
  cd$F_status[4] <- "unreliable"
  out <- qc_overall(qo_sce(cd))
  expect_equal(out$qc_overall, c("pass", "warn", "pass", "fail"))
  expect_equal(out$qc_overall_flags, c("", "off_mode", "off_mode_not_assessed", "F_unreliable;off_mode"))
  expect_equal(out$qc_overall_score, c(0L, 1L, 0L, 2L))
  # the check can fail the cell, or be left out (then no flag and no marker)
  expect_equal(qc_overall(qo_sce(cd), fail = c(QO_FAIL, "off_mode"))$qc_overall, c("pass", "fail", "pass", "fail"))
  off <- qc_overall(qo_sce(cd), warn = setdiff(QO_WARN, "off_mode"))
  expect_equal(off$qc_overall_flags, c("", "", "", "F_unreliable"))
  # the column must be logical; off_mode as the only check follows the rule "NA when nothing is assessed"
  bad <- cd; bad$qc_off_mode <- c(0, 1, NA, 2)
  expect_error(qc_overall(qo_sce(bad)), "qc_off_mode")
  only <- qc_overall(qo_sce(data.frame(qc_off_mode = c(FALSE, TRUE, NA))), fail = character(0), warn = "off_mode")
  expect_equal(only$qc_overall, c("pass", "warn", NA))
  expect_equal(only$qc_overall_flags, c("", "off_mode", "off_mode_not_assessed"))
  # an object on which ploidy_mode_qc has not run: no flag, no marker
  plain <- qc_overall(qo_sce(qo_cd(2)))
  expect_equal(plain$qc_overall_flags, c("", ""))
  # together with ploidy_mode_qc
  set.seed(42); x <- c(stats::rnorm(60, 2, 0.02), stats::rnorm(20, 4, 0.05), 3)
  cd2 <- qo_cd(81); cd2$hmm_ploidy <- x
  both <- qc_overall(ploidy_mode_qc(qo_sce(cd2)))
  expect_equal(both$qc_overall, c(rep("pass", 80), "warn"))
  expect_equal(both$qc_overall_flags[81], "off_mode")
})

test_that("an object without cell_excess_A keeps the output of 1.11.1", {
  cd <- qo_cd(4); cd$hmm_ploidy <- c(2, 2, 4, NA)
  cd$qc_flags[2] <- "S_phase"; cd$qc_class[2] <- "warn"
  out <- qc_overall(qo_sce(cd))
  expect_false("scale_agreement" %in% names(SummarizedExperiment::colData(out)))
  expect_false(any(grepl("scale", out$qc_overall_flags)))
  expect_equal(out$qc_overall, c("pass", "warn", "pass", "pass"))
  expect_equal(out$qc_overall_flags, c("", "S_phase", "", ""))
  # with the check taken out the same object gives the same three columns
  off <- qc_overall(qo_sce(cd), warn = setdiff(QO_WARN, "scale_disagreement"))
  expect_equal(off$qc_overall, out$qc_overall)
  expect_equal(off$qc_overall_flags, out$qc_overall_flags)
  expect_equal(off$qc_overall_score, out$qc_overall_score)
  # scale_ploidy present, hmm_ploidy absent: the old estimate was not run. From 1.15.0 no marker (before, every
  # cell was marked "scale_not_assessed"); no agreement column
  cd2 <- qo_cd(2); cd2$scale_ploidy <- c(2, 4)
  o2 <- qc_overall(qo_sce(cd2))
  expect_equal(o2$qc_overall_flags, rep("", 2))
  expect_false("scale_agreement" %in% names(SummarizedExperiment::colData(o2)))
  expect_equal(o2$qc_overall, c("pass", "pass"))
})

test_that("each check is read from its source and gets its default class", {
  cd <- qo_cd(16)
  cd$qc_flags[2] <- "contam_local"; cd$qc_class[2] <- "fail"
  cd$qc_flags[3] <- "contam_noindex"; cd$qc_class[3] <- "fail"
  cd$qc_above_range[4] <- TRUE; cd$ploidy_source[4] <- "above_range"
  cd$ploidy_source[5] <- "above_range"                  # ploidy_source alone (overlap_qc run earlier)
  cd$qc_top_state[6] <- TRUE
  cd$qc_missing_chromosome[7] <- TRUE
  cd$F_status[8] <- "unreliable"
  cd$qc_flags[9] <- "low_library"; cd$qc_class[9] <- "warn"
  cd$qc_shallow[10] <- TRUE; cd$ploidy_source[10] <- "too_shallow"
  cd$qc_flags[11] <- "S_phase"; cd$qc_class[11] <- "warn"
  cd$qc_flags[12] <- "hopping_high"; cd$qc_class[12] <- "warn"
  cd$qc_karyotype[13] <- TRUE
  cd$qc_depth_vs_hmm[14] <- TRUE
  cd$qc_adjacency[15] <- TRUE
  cd$F_status[16] <- "no_estimate"                      # not assessed, not counted
  out <- qc_overall(qo_sce(cd), warn = QO_WARN_120)      # 1.21.0: adjacency given explicitly
  expect_equal(out$qc_overall, c("pass", rep("fail", 7), rep("warn", 7), "pass"))
  expect_equal(out$qc_overall_flags,
               c("", "contam_local", "contam_noindex", "above_range", "above_range", "hmm_top_state",
                 "missing_chromosome", "F_unreliable", "low_library", "low_library", "S_phase", "hopping_high",
                 "karyotype", "depth_vs_hmm", "adjacency", "F_not_assessed"))
  expect_equal(out$qc_overall_score, c(0L, rep(1L, 14), 0L))
  # with the default sets of 1.21.0 the adjacency cell passes; nothing else changes
  def <- qc_overall(qo_sce(cd))
  expect_equal(def$qc_overall, replace(out$qc_overall, 15, "pass"))
  expect_equal(def$qc_overall_flags, replace(out$qc_overall_flags, 15, ""))
})

test_that("low_library and qc_shallow give one flag, as do qc_above_range and ploidy_source", {
  cd <- qo_cd(5)
  cd$qc_flags[1] <- "low_library"; cd$qc_shallow[1] <- TRUE; cd$ploidy_source[1] <- "too_shallow"
  cd$qc_above_range[2] <- TRUE; cd$ploidy_source[2] <- "above_range"
  cd$qc_flags[3] <- "library_not_assessed"; cd$qc_shallow[3] <- TRUE   # library assessed by qc_shallow
  cd$qc_flags[4] <- "library_not_assessed"                             # qc_shallow FALSE: assessed, clean
  cd$qc_flags[5] <- "low_library"; cd$qc_shallow[5] <- FALSE           # either source fires
  out <- qc_overall(qo_sce(cd))
  expect_equal(out$qc_overall_flags, c("low_library", "above_range", "low_library", "", "low_library"))
  expect_equal(out$qc_overall_score, c(1L, 1L, 1L, 0L, 1L))
  expect_equal(out$qc_overall, c("warn", "fail", "warn", "pass", "warn"))

  # without overlap_qc the library marker of cell_qc_score is kept
  only <- qo_sce(data.frame(qc_flags = c("library_not_assessed", "low_library"), stringsAsFactors = FALSE))
  out <- qc_overall(only)
  expect_equal(out$qc_overall_flags, c("library_not_assessed;overlap_qc_not_assessed;F_not_assessed",
                                       "low_library;overlap_qc_not_assessed;F_not_assessed"))
})

test_that("a fail check beats any number of warn checks; warn beats pass; nothing assessed is NA", {
  cd <- qo_cd(6)
  cd$qc_flags[1] <- "S_phase;hopping_high"; cd$qc_karyotype[1] <- TRUE; cd$qc_missing_chromosome[1] <- TRUE
  cd$qc_flags[2] <- "S_phase"; cd$qc_depth_vs_hmm[2] <- TRUE; cd$qc_adjacency[2] <- TRUE
  cd$qc_flags[3] <- "contam_local"; cd$F_status[3] <- "unreliable"
  cd$qc_flags[4] <- "contam_noindex;S_not_assessed"; cd$F_status[4] <- NA
  cd[6, c("qc_flags", "qc_class", QO_OVERLAP, "ploidy_source", "F_status")] <- NA
  out <- qc_overall(qo_sce(cd), warn = QO_WARN_120)      # 1.21.0: adjacency given explicitly
  expect_equal(out$qc_overall, c("fail", "warn", "fail", "fail", "pass", NA))
  expect_equal(out$qc_overall_score, c(4L, 3L, 2L, 1L, 0L, 0L))
  # fired checks in the order of c(fail, warn), then the markers
  expect_equal(out$qc_overall_flags,
               c("missing_chromosome;S_phase;hopping_high;karyotype", "S_phase;depth_vs_hmm;adjacency",
                 "contam_local;F_unreliable", "contam_noindex;S_not_assessed;F_not_assessed", "",
                 "cell_qc_not_assessed;overlap_qc_not_assessed;F_not_assessed"))
})

test_that("missing sources give not-assessed markers that are listed last and not counted", {
  # overlap_qc only: cell_qc_score and cell_offset_F not run
  cd <- qo_cd(2)[, c(QO_OVERLAP, "ploidy_source")]
  cd$qc_shallow[2] <- TRUE
  out <- qc_overall(qo_sce(cd))
  expect_equal(out$qc_overall_flags, c("cell_qc_not_assessed;F_not_assessed",
                                       "low_library;cell_qc_not_assessed;F_not_assessed"))
  expect_equal(out$qc_overall, c("pass", "warn"))
  expect_equal(out$qc_overall_score, c(0L, 1L))

  # cell_qc_score only: its markers are carried over
  cq <- data.frame(qc_flags = c("", "S_phase", "contamination_not_assessed;S_not_assessed",
                                "hopping_high;contam_local_not_assessed;contam_noindex_not_assessed"),
                   stringsAsFactors = FALSE)
  out <- qc_overall(qo_sce(cq))
  expect_equal(out$qc_overall_flags,
               c("overlap_qc_not_assessed;F_not_assessed", "S_phase;overlap_qc_not_assessed;F_not_assessed",
                 "contamination_not_assessed;S_not_assessed;overlap_qc_not_assessed;F_not_assessed",
                 paste0("hopping_high;contam_local_not_assessed;contam_noindex_not_assessed;",
                        "overlap_qc_not_assessed;F_not_assessed")))
  expect_equal(out$qc_overall, c("pass", "warn", "pass", "warn"))
  expect_equal(out$qc_overall_score, c(0L, 1L, 0L, 1L))

  # qc_flags NA in one cell only
  cd <- qo_cd(2); cd$qc_flags[2] <- NA
  expect_equal(qc_overall(qo_sce(cd))$qc_overall_flags, c("", "cell_qc_not_assessed"))

  # no adjacency assays (column absent), or the adjacency line does not hold (NA); adjacency given explicitly
  cd <- qo_cd(2); cd$qc_adjacency <- NULL
  expect_equal(qc_overall(qo_sce(cd), warn = QO_WARN_120)$qc_overall_flags, rep("adjacency_not_assessed", 2))
  cd <- qo_cd(2); cd$qc_adjacency <- c(NA, TRUE)
  out <- qc_overall(qo_sce(cd), warn = QO_WARN_120)
  expect_equal(out$qc_overall_flags, c("adjacency_not_assessed", "adjacency"))
  expect_equal(out$qc_overall, c("pass", "warn"))
  # 1.21.0: with the default sets the adjacency check is neither assessed nor marked
  def <- qc_overall(qo_sce(cd))
  expect_equal(def$qc_overall_flags, c("", ""))
  expect_equal(def$qc_overall, c("pass", "pass"))

  # single overlap_qc checks missing
  cd <- qo_cd(1); cd$qc_top_state <- NA; cd$qc_karyotype <- NULL; cd$qc_missing_chromosome <- NA
  cd$qc_depth_vs_hmm <- NA
  expect_equal(qc_overall(qo_sce(cd))$qc_overall_flags,
               paste0("hmm_top_state_not_assessed;missing_chromosome_not_assessed;karyotype_not_assessed;",
                      "depth_vs_hmm_not_assessed"))

  # above_range: from ploidy_source when overlap_qc has not run; marked when neither source is there
  ps <- data.frame(qc_flags = c("", ""), ploidy_source = c("hmm", "above_range"), stringsAsFactors = FALSE)
  out <- qc_overall(qo_sce(ps))
  expect_equal(out$qc_overall, c("pass", "fail"))
  expect_equal(out$qc_overall_flags, c("overlap_qc_not_assessed;F_not_assessed",
                                       "above_range;overlap_qc_not_assessed;F_not_assessed"))
  cd <- qo_cd(1); cd$qc_above_range <- NULL; cd$ploidy_source <- NULL
  expect_equal(qc_overall(qo_sce(cd))$qc_overall_flags, "above_range_not_assessed")

  # F_status absent, NA or no_estimate; an unknown value is not assessed either
  cd <- qo_cd(4); cd$F_status <- c("ok", NA, "no_estimate", "something_else")
  expect_equal(qc_overall(qo_sce(cd))$qc_overall_flags, c("", rep("F_not_assessed", 3)))
  cd <- qo_cd(1); cd$F_status <- NULL
  out <- qc_overall(qo_sce(cd))
  expect_equal(out$qc_overall_flags, "F_not_assessed")
  expect_equal(out$qc_overall, "pass")
  expect_equal(out$qc_overall_score, 0L)
})

test_that("the verdict is NA only when no check in use could be assessed", {
  none <- qc_overall(qo_sce(data.frame(other = 1:2)))
  expect_equal(none$qc_overall, c(NA_character_, NA_character_))
  expect_equal(none$qc_overall_score, c(0L, 0L))
  expect_equal(none$qc_overall_flags, rep("cell_qc_not_assessed;overlap_qc_not_assessed;F_not_assessed", 2))

  # cell_qc_score ran but could assess nothing (its class NA)
  cq <- data.frame(qc_flags = "contamination_not_assessed;library_not_assessed;S_not_assessed", qc_class = NA,
                   stringsAsFactors = FALSE)
  out <- qc_overall(qo_sce(cq))
  expect_equal(out$qc_overall, NA_character_)
  expect_equal(out$qc_overall_flags, paste0("contamination_not_assessed;library_not_assessed;S_not_assessed;",
                                            "overlap_qc_not_assessed;F_not_assessed"))

  # cell_qc_score with use_s_phase = FALSE: S phase not assessed and not marked (read from its metadata)
  cq <- data.frame(qc_flags = "contamination_not_assessed;library_not_assessed", stringsAsFactors = FALSE)
  out <- qc_overall(qo_sce(cq, md = list(cell_qc_score = list(use_s_phase = FALSE))))
  expect_equal(out$qc_overall, NA_character_)
  expect_equal(out$qc_overall_flags, paste0("contamination_not_assessed;library_not_assessed;",
                                            "overlap_qc_not_assessed;F_not_assessed"))
  # ... or from its class NA
  cq$qc_class <- NA_character_
  expect_equal(qc_overall(qo_sce(cq))$qc_overall, NA_character_)

  # one fired check is enough for a verdict
  fo <- data.frame(F_status = c("unreliable", "ok", "no_estimate"), stringsAsFactors = FALSE)
  out <- qc_overall(qo_sce(fo))
  expect_equal(out$qc_overall, c("fail", "pass", NA))
  expect_equal(out$qc_overall_flags, c("F_unreliable;cell_qc_not_assessed;overlap_qc_not_assessed",
                                       "cell_qc_not_assessed;overlap_qc_not_assessed",
                                       "cell_qc_not_assessed;overlap_qc_not_assessed;F_not_assessed"))
  expect_equal(out$qc_overall_score, c(1L, 0L, 0L))
})

test_that("the fail and warn sets can be overridden", {
  cd <- qo_cd(4)
  cd$qc_karyotype[1] <- TRUE
  cd$F_status[2] <- "unreliable"
  cd$qc_flags[3] <- "S_phase"
  cd$qc_flags[4] <- "S_not_assessed"
  sce <- qo_sce(cd)
  def <- qc_overall(sce)
  expect_equal(def$qc_overall, c("warn", "fail", "warn", "pass"))
  expect_equal(def$qc_overall_flags, c("karyotype", "F_unreliable", "S_phase", "S_not_assessed"))
  expect_equal(S4Vectors::metadata(def)$qc_overall, list(fail = QO_FAIL, warn = QO_WARN, max_scale_diff = 0.75))

  # karyotype moved to fail: added to fail, warn left at its default
  out <- qc_overall(sce, fail = c(QO_FAIL, "karyotype"))
  expect_equal(out$qc_overall, c("fail", "fail", "warn", "pass"))
  expect_equal(S4Vectors::metadata(out)$qc_overall,
               list(fail = c(QO_FAIL, "karyotype"), warn = setdiff(QO_WARN, "karyotype"), max_scale_diff = 0.75))
  # the same, both sets given
  out2 <- qc_overall(sce, fail = c(QO_FAIL, "karyotype"), warn = setdiff(QO_WARN, "karyotype"))
  expect_equal(out2$qc_overall, out$qc_overall)

  # F_unreliable demoted to warn: added to warn, fail left at its default
  out <- qc_overall(sce, warn = c(QO_WARN, "F_unreliable"))
  expect_equal(out$qc_overall, c("warn", "warn", "warn", "pass"))
  expect_equal(S4Vectors::metadata(out)$qc_overall$fail, setdiff(QO_FAIL, "F_unreliable"))

  # a check in neither set is ignored: not counted, not flagged, no marker
  out <- qc_overall(sce, warn = setdiff(QO_WARN, "S_phase"))
  expect_equal(out$qc_overall, c("warn", "fail", "pass", "pass"))
  expect_equal(out$qc_overall_flags, c("karyotype", "F_unreliable", "", ""))
  expect_equal(out$qc_overall_score, c(1L, 1L, 0L, 0L))
  out <- qc_overall(sce, fail = character(0))
  expect_equal(out$qc_overall, c("warn", "pass", "warn", "pass"))
  expect_equal(out$qc_overall_flags[2], "")

  # flags follow the order of c(fail, warn)
  cd$qc_missing_chromosome[1] <- TRUE
  out <- qc_overall(qo_sce(cd), fail = c("karyotype", QO_FAIL))
  expect_equal(out$qc_overall_flags[1], "karyotype;missing_chromosome")

  # a check given explicitly in both sets, or no check at all, is an error
  expect_error(qc_overall(sce, fail = QO_FAIL, warn = c(QO_WARN, "contam_local")), "both fail and warn")
  expect_error(qc_overall(sce, fail = NULL, warn = NULL), "no checks")
  expect_error(qc_overall(sce, fail = character(0), warn = character(0)), "no checks")
})

test_that("an unknown check name is an error", {
  sce <- qo_sce(qo_cd(2))
  expect_error(qc_overall(sce, fail = c("contam_lokal")), "unknown check name.*contam_lokal")
  expect_error(qc_overall(sce, warn = c("S_phase", "shallow")), "unknown check name.*shallow")
  expect_error(qc_overall(sce, fail = c(QO_FAIL, "qc_karyotype")), "unknown check name")
  expect_error(qc_overall(sce, fail = 1), "character vectors")
  expect_error(qc_overall(sce, warn = c("S_phase", NA)), "character vectors")

  # unknown entries in qc_flags are ignored with a warning
  cd <- qo_cd(2); cd$qc_flags <- c("S_phase;new_check", "")
  expect_warning(out <- qc_overall(qo_sce(cd)), "unknown entries in qc_flags ignored: new_check")
  expect_equal(out$qc_overall_flags, c("S_phase", ""))
})

test_that("existing columns, qc_class and qc_pass included, are unchanged", {
  cd <- qo_cd(3)
  cd$qc_flags <- c("", "contam_local", "S_phase")
  cd$qc_class <- c("pass", "fail", "warn")
  cd$qc_pass <- c(TRUE, FALSE, NA)
  cd$qc_karyotype[3] <- TRUE
  cd$F_status[1] <- "unreliable"
  sce <- qo_sce(cd, md = list(cell_qc_score = list(use_s_phase = TRUE), other = "kept"))
  out <- qc_overall(sce)
  before <- as.data.frame(SummarizedExperiment::colData(sce))
  after <- as.data.frame(SummarizedExperiment::colData(out))
  expect_identical(after[, names(before)], before)
  expect_identical(setdiff(names(after), names(before)), c("qc_overall", "qc_overall_flags", "qc_overall_score"))
  expect_type(out$qc_overall, "character")
  expect_type(out$qc_overall_flags, "character")
  expect_type(out$qc_overall_score, "integer")
  expect_equal(out$qc_overall, c("fail", "fail", "warn"))
  md <- S4Vectors::metadata(out)
  expect_equal(md$other, "kept")
  expect_equal(md$cell_qc_score, list(use_s_phase = TRUE))
  # a second run gives the same result
  expect_identical(SummarizedExperiment::colData(qc_overall(out)), SummarizedExperiment::colData(out))
})

test_that("qc_overall reads the columns that cell_qc_score writes", {
  cd <- data.frame(contam_local = c(0.001, 0.03, 0.001, 0.001, NA), contam_z_local = c(0.5, 5, 0.5, 0.5, NA),
                   contam_noindex = c(1e-4, 1e-4, 1e-4, 1e-4, NA), contam_z_noindex = c(0.2, 0.2, 0.2, 0.2, NA),
                   contam_line = c(0.01, 0.01, 0.04, 0.01, NA), contam_total = 0.012, contam_n = 5e5,
                   overlap_fragments = c(5e5, 5e5, 5e5, 1e5, 5e5), s_phase = c(FALSE, TRUE, FALSE, FALSE, NA),
                   wc_K = 2.2, stringsAsFactors = FALSE)
  cq <- cell_qc_score(qo_sce(cd))
  out <- qc_overall(cq)
  expect_equal(out$qc_overall, cq$qc_class)
  expect_equal(out$qc_overall, c("pass", "fail", "warn", "warn", "pass"))
  expect_equal(out$qc_overall_score, cq$qc_score)
  expect_equal(out$qc_overall_flags,
               paste0(c("", "contam_local;S_phase;", "hopping_high;", "low_library;",
                        "contamination_not_assessed;S_not_assessed;"), "overlap_qc_not_assessed;F_not_assessed"))
})

test_that("qc_overall reads the columns that overlap_qc writes", {
  # the overlap_qc scenario of test-overlap-qc.R: cell 6 has lost chromosome 4 and an odd depth profile
  cells <- lapply(1:5, function(i) flat(3, 500 + i))
  odd <- flat(3, 510)
  odd$cn <- c(rep(3, 150), rep(2, 150), rep(3, 150), rep(2, 150))
  cells <- c(cells, list(odd))
  sce <- ploidy_correction(qc_sce(cells), method = "overlap", n_cpu = 1)
  depth <- c(rep(3, 150), rep(1, 150), rep(3, 150), rep(0.05, 150))
  R <- SummarizedExperiment::assay(sce, "reads"); R[, 6] <- depth
  S <- SummarizedExperiment::assay(sce, "segmented"); S[, 6] <- depth
  SummarizedExperiment::assay(sce, "reads") <- R
  SummarizedExperiment::assay(sce, "segmented") <- S
  sce <- overlap_qc(sce)
  out <- qc_overall(sce)
  # no adjacency assays here; the adjacency check is not in the default sets (1.21.0), so it is not marked
  expect_equal(out$qc_overall, c(rep("pass", 5), "fail"))
  expect_equal(out$qc_overall_flags,
               c(rep("cell_qc_not_assessed;F_not_assessed", 5),
                 paste0("missing_chromosome;karyotype;depth_vs_hmm;",
                        "cell_qc_not_assessed;F_not_assessed")))
  expect_equal(out$qc_overall_score, c(rep(0L, 5), 3L))
  expect_identical(out$qc_pass, sce$qc_pass)
})

# ---- 1.15.0: the default estimate (cell_excess_A) makes the calls

# colData of an object of the default pipeline after overlap_qc and cell_qc_score: no hmm_ploidy, no F_status; the
# three HMM flags of overlap_qc are NA
qo_new <- function(n) {
  data.frame(qc_flags = rep("", n), qc_class = "pass", qc_top_state = NA, qc_karyotype = FALSE,
             qc_missing_chromosome = FALSE, qc_depth_vs_hmm = NA, qc_shallow = FALSE, qc_above_range = NA,
             qc_adjacency = FALSE, qc_pass = TRUE, ploidy_source = "excess", scale_ploidy = 2, corr.ploidy = 2,
             A_status = "ok", stringsAsFactors = FALSE)
}

test_that("no_call fails and scale_status warns on an object of the default pipeline (1.15.0)", {
  cd <- qo_new(8)
  cd$A_status[2:5] <- c("ambiguous", "no_low_state", "at_limit", "off_prior")
  cd$ploidy_source[6] <- "too_shallow"; cd$qc_shallow[6] <- TRUE; cd$A_status[6] <- "no_estimate"
  cd$ploidy_source[7] <- "no_estimate"; cd$qc_shallow[7] <- TRUE; cd$A_status[7] <- "no_estimate"
  cd$scale_ploidy[6:7] <- NA; cd$corr.ploidy[6:7] <- NA
  cd$A_status[8] <- NA                                    # status unknown: not assessed, no marker
  out <- qc_overall(qo_sce(cd))
  expect_equal(out$qc_overall, c("pass", rep("warn", 4), "fail", "fail", "pass"))
  expect_equal(out$qc_overall_flags, c("", rep("scale_status", 4), rep("no_call;low_library", 2), ""))
  expect_equal(out$qc_overall_score, c(0L, 1L, 1L, 1L, 1L, 2L, 2L, 0L))
  # no check and no marker of the old estimate, and no agreement column
  expect_false(any(grepl("above_range|hmm_top_state|F_|depth_vs_hmm|scale_disagreement|scale_not", out$qc_overall_flags)))
  expect_false("scale_agreement" %in% names(SummarizedExperiment::colData(out)))
  expect_equal(S4Vectors::metadata(out)$qc_overall$fail, QO_FAIL)
  expect_equal(S4Vectors::metadata(out)$qc_overall$warn, QO_WARN)
  # the classes can be changed, and a check left out is not reported
  expect_equal(qc_overall(qo_sce(cd), warn = c(QO_WARN, "no_call"))$qc_overall[6:7], c("warn", "warn"))
  expect_equal(qc_overall(qo_sce(cd), fail = c(QO_FAIL, "scale_status"))$qc_overall[2:5], rep("fail", 4))
  off <- qc_overall(qo_sce(cd), fail = setdiff(QO_FAIL, "no_call"), warn = setdiff(QO_WARN, "scale_status"))
  expect_equal(off$qc_overall_flags, c(rep("", 5), rep("low_library", 2), ""))
  # values of the old estimate that are on such an object by hand do not fire: it was not run (no hmm_ploidy)
  st <- cd; st$F_status <- "unreliable"; st$qc_top_state <- TRUE; st$qc_depth_vs_hmm <- TRUE; st$qc_above_range <- TRUE
  expect_equal(qc_overall(qo_sce(st))$qc_overall_flags, out$qc_overall_flags)
  # the calls are not changed
  expect_identical(out$corr.ploidy, cd$corr.ploidy); expect_identical(out$scale_ploidy, cd$scale_ploidy)
})

test_that("the default pipeline alone: only the markers of the functions that have not run (1.15.0)", {
  cd <- data.frame(ploidy_source = c("excess", "too_shallow"), scale_ploidy = c(2, NA),
                   A_status = c("ok", "no_estimate"), stringsAsFactors = FALSE)
  out <- qc_overall(qo_sce(cd))
  expect_equal(out$qc_overall, c("pass", "fail"))
  expect_equal(out$qc_overall_flags, c("cell_qc_not_assessed;overlap_qc_not_assessed",
                                       "no_call;cell_qc_not_assessed;overlap_qc_not_assessed"))
  # every cell too shallow: still an object of the default pipeline
  all_sh <- data.frame(ploidy_source = rep("too_shallow", 2), scale_ploidy = NA_real_, A_status = "no_estimate",
                       stringsAsFactors = FALSE)
  expect_equal(qc_overall(qo_sce(all_sh))$qc_overall, c("fail", "fail"))
  # only checks of the old estimate asked for: nothing is assessed, nothing is marked
  o2 <- qc_overall(qo_sce(cd), fail = c("above_range", "F_unreliable"), warn = "scale_disagreement")
  expect_true(all(is.na(o2$qc_overall)))
  expect_equal(o2$qc_overall_flags, c("", ""))
})

test_that("an object of the old estimate gets neither no_call nor scale_status (1.15.0)", {
  # shallow cells stay a warning (low_library), as in 1.14.0; a status of cell_excess_A run next to the HMM is not read
  cd <- qo_cd(4); cd$hmm_ploidy <- c(2, 2, NA, 2); cd$scale_ploidy <- c(2, 2, NA, 2)
  cd$ploidy_source[3] <- "too_shallow"; cd$qc_shallow[3] <- TRUE
  cd$A_status <- c("ok", "ambiguous", "no_estimate", "at_limit")
  out <- qc_overall(qo_sce(cd))
  expect_equal(out$qc_overall, c("pass", "pass", "warn", "pass"))
  expect_equal(out$qc_overall_flags, c("", "", "low_library;scale_not_assessed", ""))
  # without scale_ploidy the same object gives the flags of 1.14.0
  cd$scale_ploidy <- NULL
  expect_equal(qc_overall(qo_sce(cd))$qc_overall_flags, c("", "", "low_library", ""))
})

test_that("both estimates on one object: the HMM source is read from hmm_source (1.15.0)", {
  cd <- qo_cd(5)
  cd$hmm_source <- c("hmm", "hmm", "pooled_ratio", "above_range", "hmm")
  cd$ploidy_source <- c("excess", "excess", "excess", "excess", "too_shallow")
  cd$hmm_ploidy <- c(2, 2, 3, 9, 2); cd$scale_ploidy <- c(2.1, 3.2, 2, 6, NA)
  cd$A_status <- c("ok", "ok", "ambiguous", "ok", "no_estimate")
  cd$qc_shallow[5] <- TRUE
  out <- qc_overall(qo_sce(cd))
  # cell 2: the two estimates differ; cell 3: not compared (pooled ratio), status warns; cell 4: above the range of
  # the HMM (from hmm_source alone), which is a second opinion here: a marker, the cell passes (review of 1.15.0;
  # before, "fail" with the flag "above_range"); cell 5: no call
  expect_equal(out$scale_agreement, c(0.1, 1.2, NA, NA, NA))
  expect_equal(out$qc_overall, c("pass", "warn", "warn", "pass", "fail"))
  expect_equal(out$qc_overall_flags, c("", "scale_disagreement", "scale_status;scale_not_assessed",
                                       "above_range_hmm_only;scale_not_assessed",
                                       "no_call;low_library;scale_not_assessed"))
  expect_equal(out$qc_overall_score, c(0L, 1L, 1L, 0L, 2L))
})

test_that("no_call follows copy_anchor under any estimate (1.15.0, review Q1)", {
  # the overlap HMM makes the calls: a pooled-ratio cell, a shallow cell and an HMM cell without a scale have no
  # call; an above_range cell is left to its own check; a searched cell ("peak") has a call
  cd <- qo_cd(7)
  cd$ploidy_source <- c("hmm", "pooled_ratio", "too_shallow", "hmm", "above_range", "pooled_ratio", "hmm")
  cd$copy_anchor <- c("hmm", "none", "none", "none", "none", "peak", NA)
  cd$qc_shallow <- c(FALSE, TRUE, TRUE, FALSE, FALSE, TRUE, FALSE); cd$qc_above_range[5] <- TRUE
  out <- qc_overall(qo_sce(cd))
  expect_equal(out$qc_overall, c("pass", "fail", "fail", "fail", "fail", "warn", "pass"))
  expect_equal(out$qc_overall_flags, c("", "no_call;low_library", "no_call;low_library", "no_call", "above_range",
                                       "low_library", ""))
  # without copy_anchor (copyCall not run) the same object has the flags of 1.14.0
  cd0 <- cd; cd0$copy_anchor <- NULL
  expect_equal(qc_overall(qo_sce(cd0))$qc_overall_flags, c("", "low_library", "low_library", "", "above_range",
                                                           "low_library", ""))
  # an object made before 1.15.0 ("none" only for above_range cells): flags and verdicts as without the column
  old <- cd0; old$copy_anchor <- c("hmm", "peak", "peak", "hmm", "none", "peak", "hmm")
  expect_equal(qc_overall(qo_sce(old))$qc_overall_flags, qc_overall(qo_sce(cd0))$qc_overall_flags)
  expect_equal(qc_overall(qo_sce(old))$qc_overall, qc_overall(qo_sce(cd0))$qc_overall)
  # the default estimate: copy_anchor decides where it is known, the source where it is NA
  nw <- qo_new(4); nw$copy_anchor <- c("excess", "none", NA, NA)
  nw$ploidy_source[4] <- "too_shallow"
  on <- qc_overall(qo_sce(nw))
  expect_equal(on$qc_overall, c("pass", "fail", "pass", "fail"))
  expect_equal(on$qc_overall_flags, c("", "no_call", "", "no_call"))
  # the pipeline: ploidy_correction(method = "overlap") -> copyCall; the pooled-ratio cell has no call and fails
  sce <- ploidy_correction(default_sce(run = FALSE), method = "overlap", g = 0.97, min_fragments = 1e4,
                           min_fragments_pooled = 5e3, n_cpu = 1)
  sce <- copyCall(sce, n_cpu = 1)
  expect_equal(unname(sce$ploidy_source[5]), "pooled_ratio")
  expect_equal(unname(sce$copy_anchor[5]), "none")
  expect_false(any(is.finite(SummarizedExperiment::assay(sce, "copy")[, 5])))
  po <- qc_overall(sce)
  expect_equal(po$qc_overall[5], "fail")
  expect_true(grepl("^no_call", po$qc_overall_flags[5]))
  called <- sce$copy_anchor != "none"
  expect_false(any(grepl("no_call", po$qc_overall_flags[called])))
})

test_that("the checks of the HMM judge the calls only when the HMM makes them (1.15.0, review Q2)", {
  cd <- qo_cd(5)
  cd$hmm_source <- c("hmm", "above_range", "hmm", "hmm", "hmm")
  cd$ploidy_source <- "excess"
  cd$hmm_ploidy <- c(2, 9, 2, 2, 2); cd$scale_ploidy <- c(2, 2.1, 2, 2, 3.5); cd$A_status <- "ok"
  cd$qc_above_range[2] <- TRUE
  cd$qc_top_state[3] <- TRUE; cd$qc_depth_vs_hmm[3] <- TRUE
  cd$F_status[4] <- "unreliable"; cd$F_status[1] <- "no_estimate"
  # the default estimate makes the calls (recorded): markers only, no fail, no warn, no score, no F_not_assessed
  ex <- qc_overall(qo_sce(cd, md = list(ploidy_method = "excess")))
  expect_equal(ex$qc_overall, c("pass", "pass", "pass", "pass", "warn"))
  expect_equal(ex$qc_overall_flags, c("", "above_range_hmm_only;scale_not_assessed",
                                      "hmm_top_state_hmm_only;depth_vs_hmm_hmm_only", "F_unreliable_hmm_only",
                                      "scale_disagreement"))
  expect_equal(ex$qc_overall_score, c(0L, 0L, 0L, 0L, 1L))
  # the same without the record: read from ploidy_source
  expect_identical(qc_overall(qo_sce(cd))$qc_overall_flags, ex$qc_overall_flags)
  # method "window" makes the calls: the same rule
  wn <- cd; wn$ploidy_source <- "window"
  ow <- qc_overall(qo_sce(wn, md = list(ploidy_method = "window")))
  expect_equal(ow$qc_overall[1:4], rep("pass", 4))
  expect_true(grepl("above_range_hmm_only", ow$qc_overall_flags[2]))
  # a check that is not in use gives no marker
  nu <- qc_overall(qo_sce(cd), fail = setdiff(QO_FAIL, "F_unreliable"), warn = setdiff(QO_WARN, "depth_vs_hmm"))
  expect_equal(nu$qc_overall_flags[3:4], c("hmm_top_state_hmm_only", ""))
  # only HMM checks in use on such an object: nothing is assessed
  expect_true(all(is.na(qc_overall(qo_sce(cd), fail = "above_range", warn = "depth_vs_hmm")$qc_overall)))
  # the overlap HMM makes the calls (run again after the default estimate): the configured classes
  hm <- cd; hm$ploidy_source <- hm$hmm_source
  oh <- qc_overall(qo_sce(hm, md = list(ploidy_method = "overlap")))
  expect_equal(oh$qc_overall, c("pass", "fail", "fail", "fail", "warn"))
  expect_equal(oh$qc_overall_flags, c("F_not_assessed", "above_range;scale_not_assessed",
                                      "hmm_top_state;depth_vs_hmm", "F_unreliable", "scale_disagreement"))
  # the column hmm_source alone does not make an object one of the default estimate: no no_call
  ps <- qo_cd(2); ps$hmm_source <- c("hmm", "too_shallow"); ps$ploidy_source <- ps$hmm_source
  ps$hmm_ploidy <- c(2, NA); ps$qc_shallow[2] <- TRUE
  expect_equal(qc_overall(qo_sce(ps))$qc_overall_flags, c("", "low_library"))
  expect_equal(qc_overall(qo_sce(ps))$qc_overall, c("pass", "warn"))
})

test_that("overlap -> excess -> overlap -> copyCall: an above_range cell fails (1.15.0, review Q3)", {
  cells <- list(flat(2, 701), flat(6, 702), flat(3, 703), flat(3, 704))
  s <- ploidy_correction(qc_sce(cells), method = "overlap", n_cpu = 1)
  s <- ploidy_correction(s, method = "excess", g = 1, min_fragments = 1e4, n_cpu = 1)        # 1.18.0: by name
  s <- ploidy_correction(s, method = "overlap", max_identified_state = 3, n_cpu = 1)
  s <- copyCall(s, n_cpu = 1)
  ab <- which(s$ploidy_source %in% "above_range")
  expect_true(2 %in% ab)
  expect_equal(s$hmm_source, s$ploidy_source)
  expect_true(all(s$copy_anchor[ab] == "none"))
  q <- overlap_qc(s, adjacency = FALSE)
  expect_true(all(q$qc_above_range[ab]))
  expect_false(any(q$qc_pass[ab]))
  out <- qc_overall(q)
  expect_true(all(out$qc_overall[ab] == "fail"))
  expect_true(all(grepl("^above_range", out$qc_overall_flags[ab])))
  # without overlap_qc the verdict is the same
  expect_true(all(qc_overall(s)$qc_overall[ab] == "fail"))
})

test_that("qc_overall reads the columns of the default pipeline and of overlap_qc on it (1.15.0)", {
  sce <- default_sce()
  SummarizedExperiment::rowData(sce)$overlap_use <- TRUE
  out <- qc_overall(overlap_qc(sce))
  expect_equal(out$qc_overall, c(rep("pass", 4), "fail"))
  expect_equal(out$qc_overall_flags, c(rep("cell_qc_not_assessed", 4),
                                       "no_call;low_library;cell_qc_not_assessed"))
  expect_identical(out$corr.ploidy, sce$corr.ploidy)
  expect_identical(SummarizedExperiment::assay(out, "copy"), SummarizedExperiment::assay(sce, "copy"))
  # a status other than "ok" warns for a cell with a call
  st <- sce; st$A_status[2] <- "ambiguous"
  expect_equal(qc_overall(st)$qc_overall[2], "warn")
  expect_true(grepl("^scale_status", qc_overall(st)$qc_overall_flags[2]))
})
