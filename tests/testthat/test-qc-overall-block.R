# qc_overall, the additions of 1.18.0: the check S_phase also reads colData s_phase directly (before: only through
# qc_flags of cell_qc_score), and the two new checks low_depth (colData qc_low_depth of cell_block_model) and
# overlap_adjacency (colData qc_overlap_adjacency of overlap_adjacency_qc, marker overlap_adjacency_not_assessed).
# Objects with constructed colData, and the synthetic cells of helper-excess.R. Synthetic data only.

# object with the given colData columns (one row per cell), a dummy assay and optional metadata
q18_sce <- function(cd, md = NULL) {
  n <- nrow(cd)
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = matrix(0, 2, n)))
  colnames(sce) <- paste0("cell", seq_len(n))
  for (v in names(cd)) SummarizedExperiment::colData(sce)[[v]] <- cd[[v]]
  if (!is.null(md)) S4Vectors::metadata(sce) <- md
  sce
}
# n cells of the old estimate (overlap HMM) that every source of 1.17.0 has assessed and that pass every check
q18_old <- function(n) {
  data.frame(qc_flags = rep("", n), qc_class = "pass", qc_top_state = FALSE, qc_karyotype = FALSE,
             qc_missing_chromosome = FALSE, qc_depth_vs_hmm = FALSE, qc_shallow = FALSE, qc_above_range = FALSE,
             qc_adjacency = FALSE, qc_pass = TRUE, ploidy_source = "hmm", F_status = "ok", stringsAsFactors = FALSE)
}
# n cells of the default estimate after overlap_qc and cell_qc_score: no hmm_ploidy, no F_status; the three HMM
# flags of overlap_qc are NA
q18_new <- function(n) {
  data.frame(qc_flags = rep("", n), qc_class = "pass", qc_top_state = NA, qc_karyotype = FALSE,
             qc_missing_chromosome = FALSE, qc_depth_vs_hmm = NA, qc_shallow = FALSE, qc_above_range = NA,
             qc_adjacency = FALSE, qc_pass = TRUE, ploidy_source = "excess", scale_ploidy = 2, corr.ploidy = 2,
             A_status = "ok", stringsAsFactors = FALSE)
}
q18_three <- function(x) as.data.frame(SummarizedExperiment::colData(x))[, c("qc_overall", "qc_overall_flags", "qc_overall_score")]

Q18_FAIL <- c("contam_local", "contam_noindex", "above_range", "hmm_top_state", "missing_chromosome", "F_unreliable",
              "no_call")
# the warn set of 1.17.0, and that of 1.18.0
Q18_WARN_117 <- c("low_library", "S_phase", "hopping_high", "karyotype", "depth_vs_hmm", "adjacency",
                  "scale_disagreement", "off_mode", "scale_status")
Q18_WARN <- c(Q18_WARN_117, "low_depth", "overlap_adjacency")
# the default warn set from 1.21.0: adjacency out
Q21_WARN <- setdiff(Q18_WARN, "adjacency")
# what an object without cell_qc_score, overlap_qc and cell_offset_F is marked with
Q18_NONE <- "cell_qc_not_assessed;overlap_qc_not_assessed;F_not_assessed"

test_that("the two new checks are warnings by default, after the checks of 1.17.0 (1.18.0)", {
  f <- formals(qc_overall)
  expect_equal(eval(f$fail), Q18_FAIL)
  expect_equal(eval(f$warn), Q21_WARN)
  expect_equal(names(QC_OVERALL_CHECKS), c(Q18_FAIL, Q18_WARN))    # adjacency stays a known check
  expect_equal(unname(QC_OVERALL_CHECKS[c("low_depth", "overlap_adjacency")]), c("warn", "warn"))
  # one new marker, the last one; low_depth has none
  expect_equal(utils::tail(names(QC_OVERALL_MARKERS), 1), "overlap_adjacency_not_assessed")
  expect_equal(QC_OVERALL_MARKERS$overlap_adjacency_not_assessed, "overlap_adjacency")
  expect_false("low_depth" %in% unlist(QC_OVERALL_MARKERS))
  # the sets are recorded
  out <- qc_overall(q18_sce(q18_old(2)))
  expect_equal(S4Vectors::metadata(out)$qc_overall, list(fail = Q18_FAIL, warn = Q21_WARN, max_scale_diff = 0.75))
})

# ---- (1) S_phase read directly from colData s_phase

test_that("S_phase fires for s_phase TRUE without qc_flags, is assessed for FALSE and is silent for NA (1.18.0)", {
  sce <- q18_sce(data.frame(s_phase = c(TRUE, FALSE, NA)))
  out <- qc_overall(sce)
  expect_equal(out$qc_overall, c("warn", "pass", NA))
  expect_equal(out$qc_overall_flags, paste0(c("S_phase;", "", ""), Q18_NONE))
  expect_equal(out$qc_overall_score, c(1L, 0L, 0L))
  # the check alone: assessed where the column has a value; the marker of cell_qc_score only where it has none
  only <- qc_overall(sce, fail = character(0), warn = "S_phase")
  expect_equal(only$qc_overall, c("warn", "pass", NA))
  expect_equal(only$qc_overall_flags, c("S_phase", "", "cell_qc_not_assessed"))
  # it can fail the cell, or be left out (then the column is not read)
  expect_equal(qc_overall(sce, fail = c(Q18_FAIL, "S_phase"))$qc_overall, c("fail", "pass", NA))
  off <- qc_overall(sce, warn = setdiff(Q18_WARN, "S_phase"))
  expect_equal(off$qc_overall, rep(NA_character_, 3))
  expect_equal(off$qc_overall_flags, rep(Q18_NONE, 3))
  expect_equal(off$qc_overall_score, rep(0L, 3))
  # on an object of the default estimate without cell_qc_score
  nw <- q18_new(3)[, c("ploidy_source", "scale_ploidy", "A_status")]
  nw$s_phase <- c(TRUE, FALSE, NA)
  on <- qc_overall(q18_sce(nw))
  expect_equal(on$qc_overall, c("warn", "pass", "pass"))
  expect_equal(on$qc_overall_flags, paste0(c("S_phase;", "", ""), "cell_qc_not_assessed;overlap_qc_not_assessed"))
  # the column is not changed
  expect_identical(on$s_phase, nw$s_phase)
})

test_that("with qc_flags of cell_qc_score the two sources of S_phase are combined with OR (1.18.0)", {
  cd <- q18_old(9)
  cd$qc_flags <- c("", "S_phase", "", "S_phase", "S_not_assessed", "S_not_assessed", "S_not_assessed", "S_phase",
                   "contamination_not_assessed;library_not_assessed;S_not_assessed")
  cd$s_phase <- c(FALSE, TRUE, TRUE, FALSE, TRUE, FALSE, NA, NA, TRUE)
  cd$qc_class[9] <- NA                                    # cell_qc_score could assess nothing in cell 9
  out <- qc_overall(q18_sce(cd))
  # 1 neither; 2 both (counted once); 3 the column only; 4 qc_flags only; 5 the column fires and the marker of
  # cell_qc_score goes; 6 the column assesses the cell: no flag, no marker; 7 neither source has a value: the
  # marker stays; 8 qc_flags only (column NA); 9 the column fires although cell_qc_score assessed nothing
  expect_equal(out$qc_overall_flags, c("", "S_phase", "S_phase", "S_phase", "S_phase", "", "S_not_assessed", "S_phase",
                                       "S_phase;contamination_not_assessed"))
  expect_equal(out$qc_overall, c("pass", "warn", "warn", "warn", "warn", "pass", "pass", "warn", "warn"))
  expect_equal(out$qc_overall_score, c(0L, 1L, 1L, 1L, 1L, 0L, 0L, 1L, 1L))
  # the same object without the column: the flags of 1.17.0
  cd$s_phase <- NULL
  old <- qc_overall(q18_sce(cd))
  expect_equal(old$qc_overall_flags, c("", "S_phase", "", "S_phase", "S_not_assessed", "S_not_assessed", "S_not_assessed",
                                       "S_phase", "contamination_not_assessed;S_not_assessed"))
})

test_that("after cell_qc_score(use_s_phase = FALSE) the column s_phase is not read (1.18.0)", {
  cd <- q18_old(3); cd$s_phase <- c(TRUE, FALSE, NA)
  off <- q18_sce(cd, md = list(cell_qc_score = list(use_s_phase = FALSE)))
  out <- qc_overall(off)
  expect_equal(out$qc_overall, rep("pass", 3))
  expect_equal(out$qc_overall_flags, rep("", 3))
  expect_equal(out$qc_overall_score, rep(0L, 3))
  # S_phase alone: not assessed anywhere, and not marked
  only <- qc_overall(off, fail = character(0), warn = "S_phase")
  expect_equal(only$qc_overall, rep(NA_character_, 3))
  expect_equal(only$qc_overall_flags, rep("", 3))
  # also without qc_flags
  bare <- q18_sce(data.frame(s_phase = c(TRUE, FALSE, NA)), md = list(cell_qc_score = list(use_s_phase = FALSE)))
  expect_false(any(grepl("S_phase", qc_overall(bare)$qc_overall_flags)))
  expect_equal(qc_overall(bare)$qc_overall, rep(NA_character_, 3))
  # use_s_phase = TRUE, or no record: the column is read
  on <- qc_overall(q18_sce(cd, md = list(cell_qc_score = list(use_s_phase = TRUE))))
  expect_equal(on$qc_overall, c("warn", "pass", "pass"))
  expect_equal(on$qc_overall_flags, c("S_phase", "", ""))
  expect_identical(q18_three(qc_overall(q18_sce(cd))), q18_three(on))
})

test_that("an object without s_phase, or with NA in every cell, keeps the output of 1.17.0 (1.18.0)", {
  same <- function(cd, md = NULL) {
    with_na <- cd; with_na$s_phase <- NA
    a <- qc_overall(q18_sce(cd, md)); b <- qc_overall(q18_sce(with_na, md))
    expect_identical(q18_three(b), q18_three(a))
    a
  }
  # the old estimate, with flags and markers of cell_qc_score
  cd <- q18_old(4); cd$qc_flags <- c("", "S_phase", "S_not_assessed", NA)
  a <- same(cd)
  expect_equal(a$qc_overall_flags, c("", "S_phase", "S_not_assessed", "cell_qc_not_assessed"))
  expect_equal(a$qc_overall, c("pass", "warn", "pass", "pass"))
  # the default estimate
  nw <- q18_new(3); nw$qc_flags <- c("", "S_phase;hopping_high", "S_not_assessed"); nw$A_status[3] <- "ambiguous"
  b <- same(nw)
  expect_equal(b$qc_overall_flags, c("", "S_phase;hopping_high", "scale_status;S_not_assessed"))
  # neither qc_flags nor s_phase: nothing assessed
  d <- same(data.frame(other = 1:2))
  expect_equal(d$qc_overall, rep(NA_character_, 2))
  expect_equal(d$qc_overall_flags, rep(Q18_NONE, 2))
  expect_equal(d$qc_overall_score, rep(0L, 2))
  # cell_qc_score without the S-phase check
  e <- same(cd, md = list(cell_qc_score = list(use_s_phase = FALSE)))
  expect_equal(e$qc_overall_flags, c("", "", "S_not_assessed", "cell_qc_not_assessed"))
})

test_that("qc_overall reads s_phase before and after cell_qc_score with the same result for the check (1.18.0)", {
  cd <- data.frame(contam_local = c(0.001, 0.03, 0.001, 0.001, NA), contam_z_local = c(0.5, 5, 0.5, 0.5, NA),
                   contam_noindex = c(1e-4, 1e-4, 1e-4, 1e-4, NA), contam_z_noindex = c(0.2, 0.2, 0.2, 0.2, NA),
                   contam_line = c(0.01, 0.01, 0.04, 0.01, NA), contam_total = 0.012, contam_n = 5e5,
                   overlap_fragments = c(5e5, 5e5, 5e5, 1e5, 5e5), s_phase = c(FALSE, TRUE, FALSE, FALSE, NA),
                   wc_K = 2.2, stringsAsFactors = FALSE)
  # before cell_qc_score: the S-phase cell warns
  pre <- qc_overall(q18_sce(cd))
  expect_equal(pre$qc_overall, c("pass", "warn", "pass", "pass", NA))
  expect_equal(pre$qc_overall_flags, paste0(c("", "S_phase;", "", "", ""), Q18_NONE))
  # after cell_qc_score: the flags of 1.17.0 (both sources agree; cell 5 keeps the marker)
  cq <- cell_qc_score(q18_sce(cd))
  out <- qc_overall(cq)
  expect_equal(out$qc_overall, c("pass", "fail", "warn", "warn", "pass"))
  expect_equal(out$qc_overall_score, cq$qc_score)
  expect_equal(out$qc_overall_flags,
               paste0(c("", "contam_local;S_phase;", "hopping_high;", "low_library;",
                        "contamination_not_assessed;S_not_assessed;"), "overlap_qc_not_assessed;F_not_assessed"))
  # cell_qc_score(use_s_phase = FALSE): no S-phase flag and no marker, although the column is there
  no_s <- qc_overall(cell_qc_score(q18_sce(cd), use_s_phase = FALSE))
  expect_equal(no_s$qc_overall_flags,
               paste0(c("", "contam_local;", "hopping_high;", "low_library;", "contamination_not_assessed;"),
                      "overlap_qc_not_assessed;F_not_assessed"))
})

# ---- (2) low_depth

test_that("low_depth warns for qc_low_depth TRUE, is assessed for FALSE and has no marker (1.18.0)", {
  sce <- q18_sce(data.frame(qc_low_depth = c(TRUE, FALSE, NA)))
  only <- qc_overall(sce, fail = character(0), warn = "low_depth")
  expect_equal(only$qc_overall, c("warn", "pass", NA))
  expect_equal(only$qc_overall_flags, c("low_depth", "", ""))
  expect_equal(only$qc_overall_score, c(1L, 0L, 0L))
  def <- qc_overall(sce)
  expect_equal(def$qc_overall, c("warn", "pass", NA))
  expect_equal(def$qc_overall_flags, paste0(c("low_depth;", "", ""), Q18_NONE))
  # the column absent: not assessed, not marked
  none <- qc_overall(q18_sce(data.frame(other = 1:3)), fail = character(0), warn = "low_depth")
  expect_equal(none$qc_overall, rep(NA_character_, 3))
  expect_equal(none$qc_overall_flags, rep("", 3))
  # an object of the default estimate: a called cell below the depth of the block constants warns; a cell without
  # a call (NA in the column) fails by no_call and gets no marker; a second warning is listed after scale_status
  nw <- q18_new(4)
  nw$qc_low_depth <- c(FALSE, TRUE, NA, TRUE)
  nw$ploidy_source[3] <- "too_shallow"; nw$scale_ploidy[3] <- NA; nw$corr.ploidy[3] <- NA
  nw$A_status[3] <- "no_estimate"; nw$qc_shallow[3] <- TRUE
  nw$A_status[4] <- "ambiguous"
  out <- qc_overall(q18_sce(nw))
  expect_equal(out$qc_overall, c("pass", "warn", "fail", "warn"))
  expect_equal(out$qc_overall_flags, c("", "low_depth", "no_call;low_library", "scale_status;low_depth"))
  expect_equal(out$qc_overall_score, c(0L, 1L, 2L, 2L))
  # left out: not reported
  off <- qc_overall(q18_sce(nw), warn = setdiff(Q18_WARN, "low_depth"))
  expect_equal(off$qc_overall_flags, c("", "", "no_call;low_library", "scale_status"))
  expect_equal(off$qc_overall, c("pass", "pass", "fail", "warn"))
  # the column itself is not changed
  expect_identical(out$qc_low_depth, nw$qc_low_depth)
})

test_that("qc_overall reads the qc_low_depth that the block model writes (1.18.0)", {
  # the five synthetic cells of the default pipeline: about 147,000, 264,000, 147,000 and 204,000 fragments, and
  # one shallow cell. With deep_fragments = 180,000 the cells 1 and 3 are called below the depth of the constants
  raw <- default_sce(run = FALSE)
  sce <- suppressMessages(ploidy_correction(raw, g = 0.97, min_fragments = 1e4, n_cpu = 1,
                                            block_args = list(A = 0.1, phi_b = 0, deep_fragments = 1.8e5)))
  expect_equal(S4Vectors::metadata(sce)$ploidy_model, "block")
  expect_equal(sce$qc_low_depth, c(TRUE, FALSE, TRUE, FALSE, NA))
  out <- qc_overall(sce)
  expect_equal(grepl("low_depth", out$qc_overall_flags), c(TRUE, FALSE, TRUE, FALSE, FALSE))
  expect_true(all(out$qc_overall[c(1, 3)] == "warn"))
  expect_equal(out$qc_overall[5], "fail")
  expect_equal(out$qc_overall_flags[5], "no_call;cell_qc_not_assessed;overlap_qc_not_assessed")
  # a cell with the status "ok" and enough fragments passes
  ok <- which(sce$A_status == "ok" & !(sce$qc_low_depth %in% TRUE))
  expect_true(all(out$qc_overall[ok] == "pass"))
  # no marker of the QC that has not run
  expect_false(any(grepl("overlap_adjacency", out$qc_overall_flags)))
  # after copyCall the same verdicts
  cc <- qc_overall(suppressMessages(copyCall(sce, n_cpu = 1)))
  expect_equal(cc$qc_overall, out$qc_overall)
  expect_equal(cc$qc_overall_flags, out$qc_overall_flags)
  # the estimate of 1.17.0 run on the same object removes the column: the check is silent again, and the object
  # gets the three columns of an object that never saw the block model
  ex <- suppressMessages(ploidy_correction(sce, method = "excess", g = 0.97, min_fragments = 1e4, n_cpu = 1))
  expect_equal(S4Vectors::metadata(ex)$ploidy_model, "cell")
  expect_false("qc_low_depth" %in% names(SummarizedExperiment::colData(ex)))
  expect_false(any(grepl("low_depth", qc_overall(ex)$qc_overall_flags)))
  direct <- suppressMessages(ploidy_correction(raw, method = "excess", g = 0.97, min_fragments = 1e4, n_cpu = 1))
  expect_identical(q18_three(qc_overall(ex)), q18_three(qc_overall(direct)))
})

# ---- (3) overlap_adjacency

test_that("overlap_adjacency warns for qc_overlap_adjacency TRUE, and NA is marked when the column exists (1.18.0)", {
  sce <- q18_sce(data.frame(qc_overlap_adjacency = c(TRUE, FALSE, NA)))
  only <- qc_overall(sce, fail = character(0), warn = "overlap_adjacency")
  expect_equal(only$qc_overall, c("warn", "pass", NA))
  expect_equal(only$qc_overall_flags, c("overlap_adjacency", "", "overlap_adjacency_not_assessed"))
  expect_equal(only$qc_overall_score, c(1L, 0L, 0L))
  def <- qc_overall(sce)
  expect_equal(def$qc_overall, c("warn", "pass", NA))
  expect_equal(def$qc_overall_flags, paste0(c("overlap_adjacency;", "", ""), Q18_NONE, c("", "", ";overlap_adjacency_not_assessed")))
  # the column absent (overlap_adjacency_qc has not run): not assessed, not marked
  none <- qc_overall(q18_sce(data.frame(other = 1:3)), fail = character(0), warn = "overlap_adjacency")
  expect_equal(none$qc_overall, rep(NA_character_, 3))
  expect_equal(none$qc_overall_flags, rep("", 3))
  # NA in every cell (no cell above the depth limit of the QC): every cell is marked
  all_na <- qc_overall(q18_sce(data.frame(qc_overlap_adjacency = c(NA, NA))), fail = character(0), warn = "overlap_adjacency")
  expect_equal(all_na$qc_overall_flags, rep("overlap_adjacency_not_assessed", 2))
  expect_equal(all_na$qc_overall, rep(NA_character_, 2))
  # an object of the default estimate
  nw <- q18_new(3); nw$qc_overlap_adjacency <- c(FALSE, TRUE, NA)
  out <- qc_overall(q18_sce(nw))
  expect_equal(out$qc_overall, c("pass", "warn", "pass"))
  expect_equal(out$qc_overall_flags, c("", "overlap_adjacency", "overlap_adjacency_not_assessed"))
  expect_equal(out$qc_overall_score, c(0L, 1L, 0L))
  # left out: no flag and no marker
  off <- qc_overall(q18_sce(nw), warn = setdiff(Q18_WARN, "overlap_adjacency"))
  expect_equal(off$qc_overall_flags, rep("", 3))
  expect_equal(off$qc_overall, rep("pass", 3))
  # the marker comes after the marker of off_mode
  nw$qc_off_mode <- c(FALSE, FALSE, NA)
  expect_equal(qc_overall(q18_sce(nw))$qc_overall_flags[3], "off_mode_not_assessed;overlap_adjacency_not_assessed")
  expect_identical(out$qc_overlap_adjacency, c(FALSE, TRUE, NA))
})

test_that("a qc_overlap_adjacency column that is not logical is an error (1.18.0)", {
  expect_error(qc_overall(q18_sce(data.frame(qc_overlap_adjacency = c(1, 0, NA)))), "qc_overlap_adjacency must be logical")
  expect_error(qc_overall(q18_sce(data.frame(qc_overlap_adjacency = c("TRUE", "FALSE", NA), stringsAsFactors = FALSE))),
               "qc_overlap_adjacency must be logical")
  nw <- q18_new(2); nw$qc_overlap_adjacency <- c(0.2, 0.01)     # the share instead of the flag
  expect_error(qc_overall(q18_sce(nw)), "qc_overlap_adjacency must be logical")
})

# ---- (4) the fail and warn sets

test_that("fail and warn take the two new names, and an unknown name is still an error (1.18.0)", {
  nw <- q18_new(3)
  nw$qc_low_depth <- c(TRUE, FALSE, FALSE); nw$qc_overlap_adjacency <- c(FALSE, TRUE, FALSE)
  sce <- q18_sce(nw)
  def <- qc_overall(sce)
  expect_equal(def$qc_overall, c("warn", "warn", "pass"))
  expect_equal(def$qc_overall_flags, c("low_depth", "overlap_adjacency", ""))
  expect_equal(S4Vectors::metadata(def)$qc_overall, list(fail = Q18_FAIL, warn = Q21_WARN, max_scale_diff = 0.75))
  # low_depth moved to fail: the cell fails; warn is left at its default without the check
  strict <- qc_overall(sce, fail = c(Q18_FAIL, "low_depth"))
  expect_equal(strict$qc_overall, c("fail", "warn", "pass"))
  expect_equal(S4Vectors::metadata(strict)$qc_overall,
               list(fail = c(Q18_FAIL, "low_depth"), warn = setdiff(Q21_WARN, "low_depth"), max_scale_diff = 0.75))
  # both moved: the warn set is that of 1.17.0 (without adjacency, 1.21.0)
  both <- qc_overall(sce, fail = c(Q18_FAIL, "low_depth", "overlap_adjacency"))
  expect_equal(both$qc_overall, c("fail", "fail", "pass"))
  expect_equal(S4Vectors::metadata(both)$qc_overall$warn, setdiff(Q18_WARN_117, "adjacency"))
  # both sets given
  two <- qc_overall(sce, fail = c(Q18_FAIL, "overlap_adjacency"), warn = setdiff(Q18_WARN, "overlap_adjacency"))
  expect_equal(two$qc_overall, c("warn", "fail", "pass"))
  # the new checks alone
  alone <- qc_overall(sce, fail = "overlap_adjacency", warn = "low_depth")
  expect_equal(alone$qc_overall, c("warn", "fail", "pass"))
  expect_equal(alone$qc_overall_flags, c("low_depth", "overlap_adjacency", ""))
  expect_equal(S4Vectors::metadata(alone)$qc_overall, list(fail = "overlap_adjacency", warn = "low_depth", max_scale_diff = 0.75))
  # the sets of 1.17.0: the new checks are not counted and not reported
  old <- qc_overall(sce, fail = Q18_FAIL, warn = Q18_WARN_117)
  expect_equal(old$qc_overall, rep("pass", 3))
  expect_equal(old$qc_overall_flags, rep("", 3))
  expect_equal(old$qc_overall_score, rep(0L, 3))
  # a name in both sets, and unknown names
  expect_error(qc_overall(sce, fail = c(Q18_FAIL, "low_depth"), warn = Q18_WARN), "both fail and warn: low_depth")
  expect_error(qc_overall(sce, warn = c(Q18_WARN, "low_dept")), "unknown check name.*low_dept")
  expect_error(qc_overall(sce, fail = c(Q18_FAIL, "qc_low_depth")), "unknown check name.*qc_low_depth")
  expect_error(qc_overall(sce, warn = "overlap_adjacency_not_assessed"), "unknown check name")
  expect_error(qc_overall(sce, fail = "adjacency_overlap"), "known checks: .*low_depth, overlap_adjacency")
})

test_that("the flags are listed in the order of c(fail, warn), the new checks last, then the markers (1.18.0)", {
  # an object of the default estimate in which every check that can be assessed there fires
  nw <- q18_new(1)
  nw$qc_flags <- "contam_local;contam_noindex;low_library;S_phase;hopping_high"; nw$qc_class <- "fail"
  nw$qc_missing_chromosome <- TRUE; nw$qc_karyotype <- TRUE; nw$qc_adjacency <- TRUE
  nw$copy_anchor <- "none"; nw$qc_off_mode <- TRUE; nw$A_status <- "ambiguous"
  nw$s_phase <- TRUE; nw$qc_low_depth <- TRUE; nw$qc_overlap_adjacency <- TRUE
  out <- qc_overall(q18_sce(nw), warn = Q18_WARN)          # the set of 1.18.0, with adjacency (1.21.0: not default)
  expect_equal(qc_overall(q18_sce(nw))$qc_overall_flags, sub("adjacency;off_mode", "off_mode", out$qc_overall_flags))
  expect_equal(out$qc_overall_flags,
               paste0("contam_local;contam_noindex;missing_chromosome;no_call;low_library;S_phase;hopping_high;",
                      "karyotype;adjacency;off_mode;scale_status;low_depth;overlap_adjacency"))
  expect_equal(out$qc_overall_score, 13L)
  expect_equal(out$qc_overall, "fail")
  # an object of the old estimate: all checks but scale_status
  od <- q18_old(1)
  od$qc_flags <- "contam_local;contam_noindex;low_library;S_phase;hopping_high"; od$qc_class <- "fail"
  for (v in c("qc_top_state", "qc_karyotype", "qc_missing_chromosome", "qc_depth_vs_hmm", "qc_above_range", "qc_adjacency")) od[[v]] <- TRUE
  od$F_status <- "unreliable"; od$copy_anchor <- "none"; od$hmm_ploidy <- 2; od$scale_ploidy <- 4
  od$qc_off_mode <- TRUE; od$qc_low_depth <- TRUE; od$qc_overlap_adjacency <- TRUE
  oo <- qc_overall(q18_sce(od), warn = Q18_WARN)
  expect_equal(oo$qc_overall_flags,
               paste0("contam_local;contam_noindex;above_range;hmm_top_state;missing_chromosome;F_unreliable;no_call;",
                      "low_library;S_phase;hopping_high;karyotype;depth_vs_hmm;adjacency;scale_disagreement;off_mode;",
                      "low_depth;overlap_adjacency"))
  expect_equal(oo$qc_overall_score, 17L)
  # the order of the arguments decides
  first <- qc_overall(q18_sce(nw), fail = c("overlap_adjacency", "low_depth", Q18_FAIL))
  expect_true(grepl("^overlap_adjacency;low_depth;contam_local;", first$qc_overall_flags))
  expect_true(grepl(";off_mode;scale_status$", first$qc_overall_flags))
  # markers after the fired checks; overlap_adjacency_not_assessed is the last marker
  mk <- qc_overall(q18_sce(data.frame(qc_low_depth = c(TRUE, NA), qc_off_mode = NA, qc_overlap_adjacency = NA)))
  expect_equal(mk$qc_overall_flags,
               paste0(c("low_depth;", ""), Q18_NONE, ";off_mode_not_assessed;overlap_adjacency_not_assessed"))
  expect_equal(mk$qc_overall, c("warn", NA))
})

# ---- (5) the pipeline of 1.17.0

test_that("an object of the 1.17.0 pipeline (method excess, copyCall) gets the verdicts and flags of 1.17.0 (1.18.0)", {
  sce <- default_sce(run = FALSE)
  sce <- suppressMessages(ploidy_correction(sce, method = "excess", g = 0.97, min_fragments = 1e4, n_cpu = 1))
  sce <- suppressMessages(copyCall(sce, n_cpu = 1))
  expect_equal(S4Vectors::metadata(sce)$ploidy_method, "excess")
  # none of the three new sources is on such an object
  expect_false(any(c("s_phase", "qc_low_depth", "qc_overlap_adjacency") %in% names(SummarizedExperiment::colData(sce))))
  out <- qc_overall(sce)
  expect_equal(out$qc_overall, c(rep("pass", 4), "fail"))
  expect_equal(out$qc_overall_flags, c(rep("cell_qc_not_assessed;overlap_qc_not_assessed", 4),
                                       "no_call;cell_qc_not_assessed;overlap_qc_not_assessed"))
  expect_equal(out$qc_overall_score, c(0L, 0L, 0L, 0L, 1L))
  # no new token, and the same three columns as with the sets of 1.17.0
  expect_false(any(grepl("S_phase|S_not_assessed|low_depth|overlap_adjacency", out$qc_overall_flags)))
  expect_identical(q18_three(qc_overall(sce, fail = Q18_FAIL, warn = Q18_WARN_117)), q18_three(out))
  # with overlap_qc: the flags that test-qc-overall.R held for this object in 1.17.0
  SummarizedExperiment::rowData(sce)$overlap_use <- TRUE
  oq <- qc_overall(overlap_qc(sce))
  expect_equal(oq$qc_overall, c(rep("pass", 4), "fail"))
  # 1.21.0: adjacency is not in the default sets, so its marker is gone
  expect_equal(oq$qc_overall_flags, c(rep("cell_qc_not_assessed", 4), "no_call;low_library;cell_qc_not_assessed"))
  expect_false(any(grepl("S_phase|S_not_assessed|low_depth|overlap_adjacency", oq$qc_overall_flags)))
  expect_identical(q18_three(qc_overall(overlap_qc(sce), fail = Q18_FAIL, warn = setdiff(Q18_WARN_117, "adjacency"))),
                   q18_three(oq))
  # the sets of 1.17.0 still give its flags
  o117 <- qc_overall(overlap_qc(sce), fail = Q18_FAIL, warn = Q18_WARN_117)
  expect_equal(o117$qc_overall_flags, c(rep("cell_qc_not_assessed;adjacency_not_assessed", 4),
                                        "no_call;low_library;cell_qc_not_assessed;adjacency_not_assessed"))
  # the calls are not changed
  expect_identical(oq$corr.ploidy, sce$corr.ploidy)
  expect_identical(SummarizedExperiment::assay(oq, "copy"), SummarizedExperiment::assay(sce, "copy"))
})
