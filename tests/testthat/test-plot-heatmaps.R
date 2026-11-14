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
