# QC plot printer (plot_cn_qc) and its per-bin data (cn_profile_data); profile_sce() is in helper-synthetic.R

cn1 <- c(rep(2, 100), rep(2, 40), rep(3, 60), rep(4, 100))

test_that("cn_profile_data puts read depth, overlaps and adjacency on the same copy-number scale", {
  sce <- profile_sce(list(cn1), g = 0.98)
  p <- cn_profile_data(sce, 1, g = 0.98, mu = 200)
  b <- p$bins
  inner <- c(20:80, 160:180, 220:280)              # away from changes and chromosome ends
  expect_equal(b$depth_cn[inner], cn1[inner])
  expect_lt(max(abs(b$overlap_roll[inner] - cn1[inner])), 1e-6)
  expect_lt(max(abs(b$adjacency_roll[inner] - cn1[inner])), 1e-6)
  expect_equal(nrow(p$segments), 4L)
  expect_equal(p$segments$overlap_cn, c(2, 2, 3, 4))
  # without mu' no adjacency estimate
  expect_true(all(is.na(cn_profile_data(sce, 1, g = 0.98)$bins$adjacency_roll)))
})

test_that("qc_page_note shows the 1.8.0 per-cell results that are present, and nothing otherwise", {
  sce <- profile_sce(list(cn1, rep(2, 300)))
  cd <- as.data.frame(SummarizedExperiment::colData(sce))
  expect_identical(qc_page_note(cd, 1), "")
  cd$qc_class <- c("warn", "pass"); cd$qc_flags <- c("S_phase;low_library", "")
  cd$s_phase <- c(TRUE, FALSE); cd$s_rt_slope <- c(0.042, -0.001); cd$s_rt_t <- c(6.1, -0.2); cd$s_power <- c("ok", "low")
  cd$s_uncalibrated <- c(FALSE, FALSE)
  cd$contam_line <- c(0.012, NA); cd$contam_local <- c(0.001, NA); cd$contam_scale <- "foreign"
  cd$ploidy_prior <- "248"; cd$ploidy_call <- c(NA, 2L); cd$ploidy_class <- c("S", "2")
  cd$ploidy_posterior <- c(NA, 0.99); cd$dna_content <- c(2.9, 2.03); cd$dna_content_lo <- c(2.7, 1.96); cd$dna_content_hi <- c(3.1, 2.1)
  n1 <- qc_page_note(cd, 1); n2 <- qc_page_note(cd, 2)
  expect_match(n1, "QC warn (S_phase, low_library)", fixed = TRUE)
  expect_match(n1, "S phase yes (slope +4.2%/SD, t 6.1), power ok", fixed = TRUE)
  expect_match(n1, "contamination 1.20% (local 0.10%)", fixed = TRUE)
  expect_match(n1, "prior 248: class S, DNA content 2.90 [2.70, 3.10]", fixed = TRUE)
  expect_match(n2, "QC pass; S phase no", fixed = TRUE)
  expect_match(n2, "prior 248: call 2 (posterior 0.99), DNA content 2.03 [1.96, 2.10]", fixed = TRUE)
  expect_false(grepl("contamination", n2))           # NA share: left out
  cd$s_uncalibrated <- c(TRUE, FALSE); cd$s_phase[1] <- NA
  expect_match(qc_page_note(cd, 1), "S phase uncalibrated (multi-cell well)", fixed = TRUE)
})

test_that("qc_page_note adds the 1.9.0 results (overall verdict, F_cell, unidentified bins) on a line of their own", {
  sce <- profile_sce(list(cn1, rep(2, 300), rep(4, 300)))
  cd <- as.data.frame(SummarizedExperiment::colData(sce))
  cd$qc_class <- c("warn", "pass", "fail"); cd$qc_flags <- c("S_phase", "", "contam_local")
  base <- vapply(1:3, function(j) qc_page_note(cd, j), "")
  expect_false(any(grepl("\n", base)))                        # without the 1.9.0 columns: one line, as in 1.8.0
  expect_identical(base[2], "QC pass")
  cd$qc_overall <- c("warn", NA, "fail")
  cd$qc_overall_flags <- c("S_phase;karyotype", "contamination_not_assessed", "F_unreliable")
  cd$F_cell <- c(0.0823, NA, 0.71); cd$F_cell_se <- c(0.0104, NA, NA)
  cd$F_status <- c("ok", "no_estimate", "unreliable")
  cd$hmm_unidentified_frac <- c(0.15, 0, NA)
  n <- vapply(1:3, function(j) qc_page_note(cd, j), "")
  expect_identical(n[1], paste0("overall warn (S_phase, karyotype); F_cell 0.082 +- 0.010 (ok); unidentified bins 15.0%\n",
                                base[1]))
  expect_identical(n[2], paste0("F_cell no_estimate; unidentified bins 0.0%\n", base[2]))  # qc_overall NA: left out
  expect_identical(n[3], paste0("overall fail (F_unreliable); F_cell 0.710 (unreliable)\n", base[3]))  # NA SE, NA share
  # 1.9.0 columns only: the 1.9.0 line alone; F_cell without SE or status column
  cd0 <- as.data.frame(SummarizedExperiment::colData(sce))
  cd0$F_cell <- c(0.1, -0.05, NA)
  expect_identical(qc_page_note(cd0, 1), "F_cell 0.100")
  expect_identical(qc_page_note(cd0, 2), "F_cell -0.050")
  expect_identical(qc_page_note(cd0, 3), "")
  cd0$F_cell <- NULL; cd0$qc_overall <- c("pass", "fail", NA); cd0$hmm_unidentified_frac <- c(NA, 0.02, NA)
  expect_identical(qc_page_note(cd0, 1), "overall pass")
  expect_identical(qc_page_note(cd0, 2), "overall fail; unidentified bins 2.0%")
  expect_identical(qc_page_note(cd0, 3), "")
})

test_that("plot_cn_qc writes one PDF with a summary and a page per cell", {
  sce <- profile_sce(list(cn1, rep(2, 300), rep(4, 300)))
  sce$cycle_label <- c("S", "G1", "G2")
  f <- withr::local_tempfile(fileext = ".pdf")
  expect_equal(plot_cn_qc(sce, f), f)
  expect_gt(file.size(f), 10000)
  f2 <- withr::local_tempfile(fileext = ".pdf")
  plot_cn_qc(sce, f2, cells = "cell2")
  expect_lt(file.size(f2), file.size(f))
  # with the 1.8.0 columns the pages get a second subtitle line
  sce$qc_class <- c("pass", "warn", "fail"); sce$qc_flags <- c("", "S_phase", "contam_local")
  sce$s_phase <- c(FALSE, TRUE, NA); sce$ploidy_prior <- "none"; sce$ploidy_class <- "continuous"; sce$dna_content <- c(3, 2, 4)
  f3 <- withr::local_tempfile(fileext = ".pdf")
  expect_equal(plot_cn_qc(sce, f3), f3)
  expect_gt(file.size(f3), 10000)
  # and with the 1.9.0 columns a third line
  sce$qc_overall <- c("pass", "warn", "fail"); sce$qc_overall_flags <- c("", "S_phase", "contam_local;F_unreliable")
  sce$F_cell <- c(0.02, 0.1, 0.7); sce$F_cell_se <- 0.01; sce$F_status <- c("ok", "ok", "unreliable")
  sce$hmm_unidentified_frac <- c(0, 0.15, 0.01)
  f4 <- withr::local_tempfile(fileext = ".pdf")
  expect_equal(plot_cn_qc(sce, f4), f4)
  expect_gt(file.size(f4), 10000)
})

# --- 1.15.0: the default object (new estimate; no hmm_cn, no hmm_ploidy); default_sce() is in helper-excess.R ---

test_that("plot_ploidy gives the ploidy that made the calls, and hmm_ploidy on an object of the overlap HMM", {
  new <- default_sce()
  pn <- plot_ploidy(new)
  expect_identical(pn$label, "ploidy")
  expect_true(pn$has)
  expect_equal(pn$ploidy, call_ploidy(new)$ploidy)
  expect_equal(pn$ploidy[1:4], new$corr.ploidy[1:4])
  expect_true(is.na(pn$ploidy[5]))
  expect_identical(pn$source, c(rep("excess", 4), "too_shallow"))
  # object of the overlap HMM: as in 1.14.0, also for a cell whose ploidy came from the pooled ratio
  old <- profile_sce(list(cn1, rep(2, 300)))
  old$ploidy_source <- c("hmm", "pooled_ratio")
  po <- plot_ploidy(old)
  expect_identical(po$label, "HMM ploidy")
  expect_identical(po$ploidy, old$hmm_ploidy)
  expect_identical(po$source, old$ploidy_source)
  # an object that holds both estimates shows the one that made the calls
  both <- new; both$hmm_ploidy <- c(2, 4, 2, 3, 2); both$hmm_source <- "hmm"
  expect_identical(plot_ploidy(both)$label, "ploidy")
  expect_equal(plot_ploidy(both)$ploidy, pn$ploidy)
  # no ploidy column at all: nothing to order by
  expect_false(plot_ploidy(default_sce(run = FALSE))$has)
})

test_that("cn_profile_data on the default object: scale_rpcn sets the depth scale, segments follow the copy call", {
  new <- default_sce()
  p <- cn_profile_data(new, 1, g = 0.97)
  expect_identical(p$state_source, "copy")
  expect_equal(p$rpcn, new$scale_rpcn[1])
  expect_true(all(is.na(p$bins$hmm)))
  expect_equal(p$bins$copy, SummarizedExperiment::assay(new, "copy")[, 1])
  expect_equal(round(p$bins$depth_cn), p$bins$copy)
  # runs of the delivered copy number inside the chromosomes; the overlaps read k / (1 - A), above the call
  expect_equal(p$segments$state, c(2, 3, 2, 2, 1, 2))
  expect_equal(p$segments$bins, c(300, 150, 150, 300, 100, 200))
  expect_true(all(p$segments$overlap_cn > p$segments$state))
  expect_equal(p$segments$overlap_cn, p$segments$state / 0.9, tolerance = 0.05)
  # the cell without a call: no scale, no copy line, no segments, and no warning
  expect_no_warning(p5 <- cn_profile_data(new, 5, g = 0.97))
  expect_true(is.na(p5$rpcn))
  expect_true(all(is.na(p5$bins$depth_cn)))
  expect_equal(nrow(p5$segments), 0L)
  expect_s3_class(plot_cn_profile(p5, "cell5"), "ggplot")
  # an object of the overlap HMM keeps the HMM segments and the HMM scale
  old <- cn_profile_data(profile_sce(list(cn1), g = 0.98), 1, g = 0.98)
  expect_identical(old$state_source, "hmm")
  expect_equal(old$rpcn, 1.7)
})

test_that("the profile of the default object has no HMM line; the object of the overlap HMM keeps it", {
  keys <- function(p) ggplot2::ggplot_build(p)$plot$scales$get_scales("colour")$get_breaks()
  new <- default_sce()
  kn <- keys(plot_cn_profile(cn_profile_data(new, 1, g = 0.97), "cell1"))
  expect_false(any(grepl("HMM", kn)))
  expect_true(all(c("copy call", "overlap, per copy-call segment", "overlap, rolling") %in% kn))
  ko <- keys(plot_cn_profile(cn_profile_data(profile_sce(list(cn1), g = 0.98), 1, g = 0.98), "cell1"))
  expect_true(all(c("overlap HMM state", "overlap, per HMM segment", "copy call (read depth)") %in% ko))
})

test_that("qc_page_note shows the excess A of the default estimate", {
  cd <- as.data.frame(SummarizedExperiment::colData(default_sce()))
  expect_match(qc_page_note(cd, 1), "^A_cell 0\\.[0-9]{3} \\+- 0\\.[0-9]{3} \\(ok\\)$")
  expect_identical(qc_page_note(cd, 5), "A_cell no_estimate")
})

test_that("plot_cn_qc runs on the default object, with and without a cell without a call", {
  new <- default_sce()
  f <- withr::local_tempfile(fileext = ".pdf")
  expect_no_warning(expect_equal(plot_cn_qc(new, f), f))
  expect_gt(file.size(f), 10000)
  f2 <- withr::local_tempfile(fileext = ".pdf")
  expect_equal(plot_cn_qc(new, f2, cells = "cell5"), f2)          # only the cell without a call
  expect_lt(file.size(f2), file.size(f))
  # an object with both estimates: the HMM state is drawn next to the calls of the new estimate
  both <- new
  SummarizedExperiment::assay(both, "hmm_cn", withDimnames = FALSE) <- do.call(cbind, default_profiles())
  both$hmm_ploidy <- colMeans(SummarizedExperiment::assay(both, "hmm_cn")); both$hmm_source <- "hmm"
  pb <- cn_profile_data(both, 1, g = 0.97)
  expect_identical(pb$state_source, "hmm")
  expect_equal(pb$rpcn, both$scale_rpcn[1])                       # the scale that made the calls
  f3 <- withr::local_tempfile(fileext = ".pdf")
  expect_equal(plot_cn_qc(both, f3), f3)
  expect_gt(file.size(f3), 10000)
})

# --- 1.15.0 review: the plots follow the estimate that makes the calls (ploidy_method) and what copyCall did
# (copy_anchor) ---

# the default estimate, then overlap_hmm on the same object: the HMM columns exist, but make no call
excess_then_hmm <- function() {
  ex <- ploidy_correction(default_sce(run = FALSE), method = "excess", g = 0.97, min_fragments = 1e4, n_cpu = 1)
  suppressMessages(overlap_hmm(ex, g = 0.97, min_fragments = 1e4, min_fragments_pooled = 5e3, n_cpu = 1))
}
legend_keys <- function(p) as.character(ggplot2::ggplot_build(p)$plot$scales$get_scales("colour")$get_breaks())

test_that("plot_ploidy decides by the estimate that makes the calls, not by the columns that exist", {
  b <- excess_then_hmm()
  expect_true(all(c("hmm_ploidy", "hmm_source") %in% names(SummarizedExperiment::colData(b))))
  pb <- plot_ploidy(b)
  expect_identical(pb$label, "ploidy")
  expect_identical(pb$source, c(rep("excess", 4), "too_shallow"))
  expect_equal(pb$ploidy[1:4], b$corr.ploidy[1:4])
  expect_true(is.na(pb$ploidy[5]))                           # hmm_ploidy of the shallow cell is not shown as its ploidy
  # a default object where every cell is too shallow, with HMM columns: still the default estimate
  sh <- b; sh$ploidy_source <- "too_shallow"
  expect_identical(plot_ploidy(sh)$label, "ploidy")
  expect_true(all(is.na(plot_ploidy(sh)$ploidy)))
  # the overlap HMM makes the calls: "HMM ploidy" with the source of the HMM, as in 1.14.0
  o <- suppressMessages(ploidy_correction(default_sce(run = FALSE), g = 0.97, min_fragments = 1e4,
                                          min_fragments_pooled = 5e3, n_cpu = 1, method = "overlap"))
  po <- plot_ploidy(o)
  expect_identical(po$label, "HMM ploidy")
  expect_identical(po$ploidy, o$hmm_ploidy)
  expect_identical(po$source, c(rep("hmm", 4), "pooled_ratio"))
  # method "window": its own label; the subtitle does not say "window" twice
  w <- profile_sce(list(cn1, rep(2, 300)))
  w$corr.ploidy <- c(2.9, 2); w$ploidy_source <- "window"
  S4Vectors::metadata(w)$ploidy_method <- "window"
  pw <- plot_ploidy(w)
  expect_identical(pw$label, "ploidy (window)")
  expect_equal(pw$ploidy, c(2.9, 2))
  expect_identical(ploidy_text(w, pw, 1), "ploidy 2.90 (window)")
  w$copy_anchor <- "peak"
  expect_identical(ploidy_text(w, pw, 1), "ploidy 2.90 (window; calls: peak)")
  f <- withr::local_tempfile(fileext = ".pdf")
  expect_equal(plot_cn_qc(w, f), f)
})

test_that("after copyCall(anchor = 'peak') the plots use the scale of the calls and say where the calls come from", {
  new <- default_sce()
  expect_equal(excess_rpcn(new, 1), new$scale_rpcn[1])
  expect_identical(ploidy_text(new, plot_ploidy(new), 1), sprintf("ploidy %.2f (excess)", new$corr.ploidy[1]))
  expect_identical(ploidy_text(new, plot_ploidy(new), 5), "ploidy NA (too_shallow)")
  pk <- suppressMessages(copyCall(new, n_cpu = 1, anchor = "peak"))
  expect_identical(pk$copy_anchor, rep("peak", 5))
  expect_true(all(is.na(vapply(1:5, function(j) excess_rpcn(pk, j), 1))))
  seg <- SummarizedExperiment::assay(pk, "segmented"); copy <- SummarizedExperiment::assay(pk, "copy")
  for (j in c(1, 2, 5)) {
    p <- cn_profile_data(pk, j, g = 0.97)
    expect_equal(p$rpcn, stats::median(seg[, j] / copy[, j]))
    expect_identical(p$copy_source, "copy")
  }
  expect_false(isTRUE(all.equal(cn_profile_data(pk, 1, g = 0.97)$rpcn, pk$scale_rpcn[1])))
  expect_identical(ploidy_text(pk, plot_ploidy(pk), 1), sprintf("ploidy %.2f (excess; calls: peak)", pk$corr.ploidy[1]))
  expect_identical(ploidy_text(pk, plot_ploidy(pk), 5), "ploidy NA (too_shallow; calls: peak)")
  # before copyCall (no copy_anchor): the scale of the estimate
  ex <- ploidy_correction(default_sce(run = FALSE), method = "excess", g = 0.97, min_fragments = 1e4, n_cpu = 1)
  expect_equal(excess_rpcn(ex, 2), ex$scale_rpcn[2])
  expect_true(is.na(excess_rpcn(ex, 5)))
  expect_true(is.na(excess_rpcn(profile_sce(list(cn1)), 1)))            # no scale_rpcn, no ploidy_source "excess"
  # the HMM makes the calls and a cell goes into the search: named in the text, scaled by its calls
  o <- suppressMessages(ploidy_correction(default_sce(run = FALSE), g = 0.97, min_fragments = 1e4,
                                          min_fragments_pooled = 5e3, n_cpu = 1, method = "overlap"))
  op <- suppressMessages(copyCall(o, n_cpu = 1, fallback = "peak"))
  expect_identical(op$copy_anchor, c(rep("hmm", 4), "peak"))
  expect_match(ploidy_text(op, plot_ploidy(op), 5), "^HMM ploidy [0-9.]+ \\(pooled_ratio; calls: peak\\)$")
  expect_match(ploidy_text(op, plot_ploidy(op), 1), "^HMM ploidy [0-9.]+ \\(hmm\\)$")
  s5 <- SummarizedExperiment::assay(op, "segmented")[, 5]; c5 <- SummarizedExperiment::assay(op, "copy")[, 5]
  expect_equal(cn_profile_data(op, 5, g = 0.97)$rpcn, stats::median(s5 / c5))
  h1 <- SummarizedExperiment::assay(op, "hmm_cn")[, 1]
  expect_equal(cn_profile_data(op, 1, g = 0.97)$rpcn, stats::median(SummarizedExperiment::assay(op, "segmented")[, 1] / h1))
})

test_that("a cell without a call has no read depth in copies, also when the object holds HMM states for it", {
  b <- copyCall(excess_then_hmm(), n_cpu = 1)
  expect_identical(b$copy_anchor, c(rep("excess", 4), "none"))
  expect_true(all(is.finite(SummarizedExperiment::assay(b, "hmm_cn")[, 5])))       # the HMM has states for the cell
  expect_no_warning(p5 <- cn_profile_data(b, 5, g = 0.97))
  expect_true(is.na(p5$rpcn))
  expect_true(all(is.na(p5$bins$depth_cn)))
  expect_true(all(is.na(p5$bins$copy)))
  expect_true(all(is.finite(p5$bins$hmm)))                                         # the HMM line is still drawn
  expect_s3_class(plot_cn_profile(p5, "cell5"), "ggplot")
  p1 <- cn_profile_data(b, 1, g = 0.97)
  expect_equal(p1$rpcn, b$scale_rpcn[1])
  # the old estimate: a cell of the pooled ratio has no call either
  o <- suppressMessages(ploidy_correction(default_sce(run = FALSE), g = 0.97, min_fragments = 1e4,
                                          min_fragments_pooled = 5e3, n_cpu = 1, method = "overlap"))
  oc <- suppressMessages(copyCall(o, n_cpu = 1))
  expect_identical(oc$copy_anchor[5], "none")
  expect_true(all(is.na(cn_profile_data(oc, 5, g = 0.97)$bins$depth_cn)))
  expect_true(all(is.finite(cn_profile_data(oc, 1, g = 0.97)$bins$depth_cn)))
  f <- withr::local_tempfile(fileext = ".pdf")
  expect_no_warning(expect_equal(plot_cn_qc(b, f), f))
  expect_gt(file.size(f), 10000)
})

test_that("the legend says 'copy call (read depth)' only when the call was anchored on the HMM states", {
  # both estimates, the calls are copy_A: plain "copy call"; the HMM state and the HMM segments stay
  b <- copyCall(excess_then_hmm(), n_cpu = 1)
  pb <- cn_profile_data(b, 1, g = 0.97)
  expect_identical(pb$state_source, "hmm"); expect_identical(pb$copy_source, "copy")
  kb <- legend_keys(plot_cn_profile(pb, "cell1"))
  expect_true(all(c("copy call", "overlap HMM state", "overlap, per HMM segment") %in% kb))
  expect_false("copy call (read depth)" %in% kb)
  # the HMM makes the calls: as in 1.14.0 for the anchored cells, plain for the cell without an HMM anchor
  o <- suppressMessages(ploidy_correction(default_sce(run = FALSE), g = 0.97, min_fragments = 1e4,
                                          min_fragments_pooled = 5e3, n_cpu = 1, method = "overlap"))
  oc <- suppressMessages(copyCall(o, n_cpu = 1, fallback = "peak"))
  p1 <- cn_profile_data(oc, 1, g = 0.97); p5 <- cn_profile_data(oc, 5, g = 0.97)
  expect_identical(p1$copy_source, "hmm"); expect_identical(p5$copy_source, "copy")
  expect_true("copy call (read depth)" %in% legend_keys(plot_cn_profile(p1, "cell1")))
  k5 <- legend_keys(plot_cn_profile(p5, "cell5"))
  expect_true("copy call" %in% k5); expect_false("copy call (read depth)" %in% k5)
  # an object of 1.14.0 (no copy_anchor, no record of the method): as before
  expect_identical(cn_profile_data(profile_sce(list(cn1), g = 0.98), 1, g = 0.98)$copy_source, "hmm")
  # a profile list without copy_source is read by the presence of the HMM states
  p1$copy_source <- NULL
  expect_true("copy call (read depth)" %in% legend_keys(plot_cn_profile(p1, "cell1")))
})
