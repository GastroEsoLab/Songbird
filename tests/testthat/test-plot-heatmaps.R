# Heatmap QC plot (plot_cn_heatmaps) and its matrices (cn_estimate_matrices); profile_sce() is in helper-synthetic.R

prof2 <- c(rep(2, 100), rep(2, 40), rep(3, 60), rep(4, 100))

test_that("the six matrices recover the copy-number profile from every signal", {
  sce <- profile_sce(list(prof2, rep(2, 300)), g = 0.98)
  est <- cn_estimate_matrices(sce)
  expect_equal(names(est$mats), c("depth_raw", "depth_seg", "overlap_raw", "overlap_seg", "adjacency_raw", "adjacency_seg"))
  for (m in names(est$mats)) {
    expect_lt(max(abs(est$mats[[m]][, 1] - prof2)), 1e-6, label = m)
    expect_lt(max(abs(est$mats[[m]][, 2] - 2)), 1e-6, label = m)
  }
  # HMM segmentation: the overlap panel shows the HMM states
  est_h <- cn_estimate_matrices(sce, segmentation = "hmm")
  expect_equal(est_h$mats$overlap_seg[, 1], prof2)
  # windows of bins give the same values on a flat exact profile
  expect_lt(max(abs(cn_estimate_matrices(sce, raw_window = 5)$mats$overlap_raw[, 2] - 2)), 1e-6)
  # no mu': no adjacency
  sce$adj_mu <- NA
  expect_true(all(is.na(cn_estimate_matrices(sce)$mats$adjacency_raw)))
})

test_that("plot_cn_heatmaps writes a PDF", {
  sce <- profile_sce(list(prof2, rep(2, 300), rep(4, 300)))
  sce$cycle_label <- c("S", "G1", "G2"); sce$qc_pass <- c(TRUE, TRUE, FALSE)
  f <- withr::local_tempfile(fileext = ".pdf")
  expect_equal(plot_cn_heatmaps(sce, f), f)
  expect_gt(file.size(f), 10000)
})

test_that("plot_cn_heatmaps colours every ploidy source, including above_range and unknown ones", {
  sce <- profile_sce(list(prof2, rep(2, 300), rep(4, 300)))
  sce$ploidy_source <- c("hmm", "above_range", "something_new")
  f <- withr::local_tempfile(fileext = ".pdf")
  expect_equal(plot_cn_heatmaps(sce, f), f)
  expect_gt(file.size(f), 10000)
})

# --- 1.15.0: the default object (new estimate; no hmm_cn, no hmm_ploidy); default_sce() is in helper-excess.R ---

test_that("cn_estimate_matrices on the default object: the delivered copy and the scale that made the calls", {
  new <- default_sce()
  est <- cn_estimate_matrices(new)
  copy <- unname(SummarizedExperiment::assay(new, "copy"))
  expect_equal(dim(est$mats$depth_seg), c(1200L, 5L))
  expect_equal(est$mats$depth_seg[, 1:4], copy[, 1:4])
  # read depth in copies uses scale_rpcn
  reads <- unname(SummarizedExperiment::assay(new, "reads"))
  expect_equal(est$mats$depth_raw[, 2], reads[, 2] / new$scale_rpcn[2])
  expect_equal(round(est$mats$depth_raw[, 1:4]), copy[, 1:4])
  # the cell without a call: nothing in the depth panels, the overlap panels are still there
  expect_true(all(is.na(est$mats$depth_seg[, 5])))
  expect_true(all(is.na(est$mats$depth_raw[, 5])))
  expect_true(any(is.finite(est$mats$overlap_seg[, 5])))
  # overlaps per read-depth segment read k / (1 - A): above the call, by about 10%
  r <- est$mats$overlap_seg[, 1] / copy[, 1]
  expect_gt(min(r), 1); expect_lt(max(r), 1.2)
  # the HMM segmentation needs the HMM states
  expect_error(cn_estimate_matrices(new, segmentation = "hmm"), "hmm_cn")
  # an object with both estimates: the scale of the estimate that made the calls
  both <- new
  SummarizedExperiment::assay(both, "hmm_cn", withDimnames = FALSE) <- do.call(cbind, default_profiles()) * 2
  expect_equal(cn_estimate_matrices(both)$mats$depth_raw[, 1:4], est$mats$depth_raw[, 1:4])
  expect_equal(cn_estimate_matrices(both, segmentation = "hmm")$mats$overlap_seg[, 1], default_profiles()[[1]] * 2)
})

test_that("plot_cn_heatmaps writes a PDF for the default object and orders by the ploidy that made the calls", {
  new <- default_sce()
  f <- withr::local_tempfile(fileext = ".pdf")
  expect_equal(plot_cn_heatmaps(new, f), f)
  expect_gt(file.size(f), 10000)
  f2 <- withr::local_tempfile(fileext = ".pdf")
  expect_equal(plot_cn_heatmaps(new, f2, cells = c("cell2", "cell5"), order = FALSE), f2)
  expect_gt(file.size(f2), 10000)
  expect_error(plot_cn_heatmaps(new, withr::local_tempfile(fileext = ".pdf"), segmentation = "hmm"), "hmm_cn")
  # the order: cells by ploidy, the cell without a call last
  expect_equal(base::order(plot_ploidy(new)$ploidy, na.last = TRUE), c(1, 3, 4, 2, 5))
})

# --- 1.15.0 review: no copy numbers for a cell without a call; the scale follows copy_anchor ---

test_that("a cell without a call has NA in both depth matrices, also when the object holds HMM states for it", {
  # the default estimate, then overlap_hmm, then copyCall: cell 5 has HMM states but no call
  ex <- ploidy_correction(default_sce(run = FALSE), method = "excess", g = 0.97, min_fragments = 1e4, n_cpu = 1)
  b <- suppressMessages(overlap_hmm(ex, g = 0.97, min_fragments = 1e4, min_fragments_pooled = 5e3, n_cpu = 1))
  b <- copyCall(b, n_cpu = 1)
  expect_identical(b$copy_anchor, c(rep("excess", 4), "none"))
  expect_true(all(is.finite(SummarizedExperiment::assay(b, "hmm_cn")[, 5])))
  est <- cn_estimate_matrices(b)
  copy <- unname(SummarizedExperiment::assay(b, "copy")); reads <- unname(SummarizedExperiment::assay(b, "reads"))
  expect_true(all(is.na(est$mats$depth_seg[, 5])))
  expect_true(all(is.na(est$mats$depth_raw[, 5])))
  expect_true(any(is.finite(est$mats$overlap_seg[, 5])))           # the overlap panels do not depend on a call
  expect_equal(est$mats$depth_seg[, 1:4], copy[, 1:4])
  expect_equal(est$mats$depth_raw[, 3], reads[, 3] / b$scale_rpcn[3])
  # the HMM segmentation still shows the HMM states of that cell in the overlap panel
  expect_true(all(is.finite(cn_estimate_matrices(b, segmentation = "hmm")$mats$overlap_seg[, 5])))
  f <- withr::local_tempfile(fileext = ".pdf")
  expect_equal(plot_cn_heatmaps(b, f), f)
  expect_gt(file.size(f), 10000)
  # the same for the old estimate: the cell of the pooled ratio has no call
  o <- suppressMessages(ploidy_correction(default_sce(run = FALSE), g = 0.97, min_fragments = 1e4,
                                          min_fragments_pooled = 5e3, n_cpu = 1, method = "overlap"))
  oc <- suppressMessages(copyCall(o, n_cpu = 1))
  eo <- cn_estimate_matrices(oc)
  expect_identical(oc$copy_anchor[5], "none")
  expect_true(all(is.na(eo$mats$depth_seg[, 5]))); expect_true(all(is.na(eo$mats$depth_raw[, 5])))
  expect_true(all(is.finite(eo$mats$depth_raw[, 1:4])))
})

test_that("depth_seg is the assay copy as delivered; segment levels are rounded only without the assay copy", {
  # object of 1.14.0 (no copy_anchor): one cell with an NA copy column keeps NA in depth_seg
  sce <- profile_sce(list(prof2, rep(2, 300)), g = 0.98)
  cp <- SummarizedExperiment::assay(sce, "copy"); cp[, 2] <- NA
  SummarizedExperiment::assay(sce, "copy") <- cp
  est <- cn_estimate_matrices(sce)
  expect_true(all(is.na(est$mats$depth_seg[, 2])))
  expect_equal(est$mats$depth_seg[, 1], prof2)
  expect_equal(est$mats$depth_raw[, 2], rep(2, 300))               # the HMM scale, as in 1.14.0 (no copy_anchor)
  # with copy_anchor "none" that cell has no scale either
  sce$copy_anchor <- c("hmm", "none")
  expect_true(all(is.na(cn_estimate_matrices(sce)$mats$depth_raw[, 2])))
  expect_equal(cn_estimate_matrices(sce)$mats$depth_raw[, 1], prof2)
  # no assay copy at all (copyCall not run): the rounded segment levels on the HMM scale
  raw <- profile_sce(list(prof2, rep(2, 300)), g = 0.98)
  SummarizedExperiment::assay(raw, "copy") <- NULL
  er <- cn_estimate_matrices(raw)
  expect_equal(er$mats$depth_seg[, 1], prof2)
  expect_equal(er$mats$depth_seg[, 2], rep(2, 300))
})

test_that("after copyCall(anchor = 'peak') read depth is scaled by the calls, not by scale_rpcn", {
  pk <- suppressMessages(copyCall(default_sce(), n_cpu = 1, anchor = "peak"))
  est <- cn_estimate_matrices(pk)
  seg <- unname(SummarizedExperiment::assay(pk, "segmented")); copy <- unname(SummarizedExperiment::assay(pk, "copy"))
  reads <- unname(SummarizedExperiment::assay(pk, "reads"))
  for (j in 1:5) expect_equal(est$mats$depth_raw[, j], reads[, j] / stats::median(seg[, j] / copy[, j]))
  expect_equal(est$mats$depth_seg, copy)
})

test_that("plot_cn_heatmaps orders by the calling estimate when overlap_hmm ran after the default estimate", {
  ex <- ploidy_correction(default_sce(run = FALSE), method = "excess", g = 0.97, min_fragments = 1e4, n_cpu = 1)
  b <- suppressMessages(overlap_hmm(ex, g = 0.97, min_fragments = 1e4, min_fragments_pooled = 5e3, n_cpu = 1))
  expect_identical(plot_ploidy(b)$label, "ploidy")
  expect_equal(base::order(plot_ploidy(b)$ploidy, na.last = TRUE), c(1, 3, 4, 2, 5))
  # a "window" object: its source gets a colour, the PDF is written
  w <- profile_sce(list(prof2, rep(2, 300), rep(4, 300)))
  w$corr.ploidy <- c(2.9, 2, 4); w$ploidy_source <- "window"
  S4Vectors::metadata(w)$ploidy_method <- "window"
  f <- withr::local_tempfile(fileext = ".pdf")
  expect_equal(plot_cn_heatmaps(w, f), f)
  expect_gt(file.size(f), 10000)
})
