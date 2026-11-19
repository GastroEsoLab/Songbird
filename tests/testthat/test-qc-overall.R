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

QO_FAIL <- c("contam_local", "contam_noindex", "above_range", "hmm_top_state", "missing_chromosome", "F_unreliable")
QO_WARN <- c("low_library", "S_phase", "hopping_high", "karyotype", "depth_vs_hmm", "adjacency")
QO_OVERLAP <- c("qc_top_state", "qc_karyotype", "qc_missing_chromosome", "qc_depth_vs_hmm", "qc_shallow",
                "qc_above_range", "qc_adjacency")

test_that("the defaults are the fail and warn sets of the design", {
  f <- formals(qc_overall)
  expect_equal(eval(f$fail), QO_FAIL)
  expect_equal(eval(f$warn), QO_WARN)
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
  out <- qc_overall(qo_sce(cd))
  expect_equal(out$qc_overall, c("pass", rep("fail", 7), rep("warn", 7), "pass"))
  expect_equal(out$qc_overall_flags,
               c("", "contam_local", "contam_noindex", "above_range", "above_range", "hmm_top_state",
                 "missing_chromosome", "F_unreliable", "low_library", "low_library", "S_phase", "hopping_high",
                 "karyotype", "depth_vs_hmm", "adjacency", "F_not_assessed"))
  expect_equal(out$qc_overall_score, c(0L, rep(1L, 14), 0L))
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
  out <- qc_overall(qo_sce(cd))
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

  # no adjacency assays (column absent), or the adjacency line does not hold (NA)
  cd <- qo_cd(2); cd$qc_adjacency <- NULL
  expect_equal(qc_overall(qo_sce(cd))$qc_overall_flags, rep("adjacency_not_assessed", 2))
  cd <- qo_cd(2); cd$qc_adjacency <- c(NA, TRUE)
  out <- qc_overall(qo_sce(cd))
  expect_equal(out$qc_overall_flags, c("adjacency_not_assessed", "adjacency"))
  expect_equal(out$qc_overall, c("pass", "warn"))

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
  expect_equal(S4Vectors::metadata(def)$qc_overall, list(fail = QO_FAIL, warn = QO_WARN))

  # karyotype moved to fail: added to fail, warn left at its default
  out <- qc_overall(sce, fail = c(QO_FAIL, "karyotype"))
  expect_equal(out$qc_overall, c("fail", "fail", "warn", "pass"))
  expect_equal(S4Vectors::metadata(out)$qc_overall,
               list(fail = c(QO_FAIL, "karyotype"), warn = setdiff(QO_WARN, "karyotype")))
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
  sce <- ploidy_correction(qc_sce(cells), n_cpu = 1)
  depth <- c(rep(3, 150), rep(1, 150), rep(3, 150), rep(0.05, 150))
  R <- SummarizedExperiment::assay(sce, "reads"); R[, 6] <- depth
  S <- SummarizedExperiment::assay(sce, "segmented"); S[, 6] <- depth
  SummarizedExperiment::assay(sce, "reads") <- R
  SummarizedExperiment::assay(sce, "segmented") <- S
  sce <- overlap_qc(sce)
  out <- qc_overall(sce)
  # no adjacency assays here, so the adjacency check is marked
  expect_equal(out$qc_overall, c(rep("pass", 5), "fail"))
  expect_equal(out$qc_overall_flags,
               c(rep("cell_qc_not_assessed;adjacency_not_assessed;F_not_assessed", 5),
                 paste0("missing_chromosome;karyotype;depth_vs_hmm;",
                        "cell_qc_not_assessed;adjacency_not_assessed;F_not_assessed")))
  expect_equal(out$qc_overall_score, c(rep(0L, 5), 3L))
  expect_identical(out$qc_pass, sce$qc_pass)
})
