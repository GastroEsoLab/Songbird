# 1.8.0 step 0: above-range cells (r/g >= 1), plate positions and whole-cell summaries (R/cellSummary.R)

test_that("cells with r/g >= 1 are 'above_range', not NA or shallow, and get no copy calls", {
  cells <- list(flat(2, 601), flat(2, 602), flat(4, 603), flat(4, 604, n_per_copy = 50))
  sce <- qc_sce(cells)
  C <- SummarizedExperiment::assay(sce, "overlap_C"); E <- SummarizedExperiment::assay(sce, "overlap_E_panel")
  C[, 3] <- round(1.02 * E[, 3])           # deep cell (720k fragments) reading more than the model allows
  C[, 4] <- round(1.02 * E[, 4])           # pooled-ratio band (120k fragments)
  SummarizedExperiment::assay(sce, "overlap_C") <- C
  out <- ploidy_correction(sce, n_cpu = 1, method = "overlap")
  expect_equal(out$ploidy_source, c("hmm", "hmm", "above_range", "above_range"))
  expect_equal(out$pooled_ploidy[3:4], c(Inf, Inf))
  expect_true(all(is.na(out$corr.ploidy[3:4])))
  expect_true(all(is.finite(out$corr.ploidy[1:2])))
  out <- copyCall(out, n_cpu = 1)
  cp <- SummarizedExperiment::assay(out, "copy")
  expect_true(all(is.na(cp[, 3:4])))
  expect_true(all(is.finite(cp[, 1:2])))
  expect_equal(out$copy_anchor, c("hmm", "hmm", "none", "none"))
  q <- overlap_qc(out, adjacency = FALSE)
  expect_equal(q$qc_above_range, c(FALSE, FALSE, TRUE, TRUE))
  expect_false(any(q$qc_shallow))
  expect_equal(q$qc_pass[3:4], c(FALSE, FALSE))
})

test_that("the pooled ratio leaves out near-empty bins, as the HMM does", {
  x <- flat(3, 620, n_per_copy = 60)                  # 108k fragments: pooled-ratio cell
  sce <- qc_sce(list(x))
  N <- SummarizedExperiment::assay(sce, "overlap_N"); N[451:600, 1] <- 1
  SummarizedExperiment::assay(sce, "overlap_N") <- N
  C <- SummarizedExperiment::assay(sce, "overlap_C"); C[451:600, 1] <- 0    # lost chromosome: no overlaps
  SummarizedExperiment::assay(sce, "overlap_C") <- C
  out <- ploidy_correction(sce, n_cpu = 1, min_fragments_pooled = 5e4, method = "overlap")
  expect_equal(out$ploidy_source, "pooled_ratio")
  expect_lt(abs(out$pooled_ploidy - 3), 0.1)          # chromosome 4 (C = 0) would pull it to about 2
})

test_that("well_position reads row and column from DLP cell IDs", {
  wp <- well_position(c("SAMPLE-A123456A-R03-C07", "x-R12-C46", "no_position"))
  expect_equal(wp$row, c(3L, 12L, NA))
  expect_equal(wp$column, c(7L, 46L, NA))
})

test_that("cell_overlap_summary gives whole-cell K, v, flatness and the adjacency label", {
  sce <- profile_sce(c(rep(list(rep(2, 300)), 6), rep(list(rep(4, 300)), 3), list(c(rep(2, 150), rep(4, 150)))))
  out <- cell_overlap_summary(sce, g = 1, F = 0.2, km_min_fragments = 1)
  expect_equal(out$wc_K, c(rep(2, 6), rep(4, 3), out$wc_K[10]), tolerance = 1e-9)
  expect_gt(out$wc_K[10], 2.5); expect_lt(out$wc_K[10], 4)
  expect_equal(out$wc_v[1:9], c(rep(1.8, 6), rep(3.8, 3)), tolerance = 1e-9)
  expect_equal(out$flat_share[1:9], rep(1, 9))
  expect_lt(out$flat_share[10], 0.6)                 # half the genome at another level
  expect_equal(out$km_ratio[1:9], c(rep(1, 6), rep(2, 3)), tolerance = 1e-3)
  expect_equal(out$km_label[1:9], c(rep("G1", 6), rep("G2", 3)))
  # g from colData when not given; N per well as a column
  sce$n_cells <- 2
  out2 <- cell_overlap_summary(sce, F = 0.2, cells_per_well = "n_cells", km_min_fragments = 1)
  expect_equal(out2$wc_v[1], 2 - 0.4, tolerance = 1e-9)
  # r/g >= 1 gives Inf
  out3 <- cell_overlap_summary(sce, g = 0.4, km_min_fragments = 1)
  expect_true(all(is.infinite(out3$wc_K[7:9])))
})
