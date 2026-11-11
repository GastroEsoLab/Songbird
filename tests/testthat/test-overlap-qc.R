# Calibration (fit_overlap_g), near-empty bins in the HMM, cell-cycle labels and QC flags (R/overlapQC.R)

# songbird-like object with overlap assays for synthetic cells: 4 chromosomes x 150 bins
qc_sce <- function(cells, g_true = 1) {
  nb <- 600
  chr <- rep(as.character(1:4), each = 150)
  mk <- function(f) do.call(cbind, lapply(cells, f))
  E <- mk(function(x) x$e_per_copy2 * x$cn^2)
  C <- mk(function(x) withr::with_seed(x$seed, stats::rpois(nb, g_true * (x$cn - 1) / x$cn * x$e_per_copy2 * x$cn^2)))
  N <- mk(function(x) x$n_per_copy * x$cn)
  reads <- mk(function(x) x$cn * withr::with_seed(x$seed + 1, exp(stats::rnorm(nb, sd = 0.05))))
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(
    overlap_N = N, overlap_C = C, overlap_E_panel = E, overlap_E_mask = E, reads = reads, segmented = mk(function(x) x$cn)))
  SummarizedExperiment::rowData(sce)$chr <- chr
  SummarizedExperiment::rowData(sce)$overlap_bin_set <- TRUE
  SummarizedExperiment::rowData(sce)$overlap_use <- TRUE
  sce
}
flat <- function(k, seed, n_per_copy = 300, e_per_copy2 = 40) list(cn = rep(k, 600), seed = seed, n_per_copy = n_per_copy, e_per_copy2 = e_per_copy2)

test_that("fit_overlap_g recovers g from 4-copy cells and ignores the others", {
  cells <- c(lapply(1:6, function(i) flat(4, 100 + i)), lapply(1:6, function(i) flat(2, 200 + i)))
  sce <- ploidy_correction(qc_sce(cells, g_true = 0.98), n_cpu = 1)
  fit <- fit_overlap_g(sce, k = 4)
  expect_equal(fit$n_cells, 6L)
  expect_lt(abs(fit$g - 0.98), 0.01)
  expect_true(all(fit$cells <= 6))
  # restricted to some cells, and too few cells
  expect_equal(fit_overlap_g(sce, cells = 1:3, k = 4, min_cells = 3)$n_cells, 3L)
  expect_warning(f2 <- fit_overlap_g(sce, cells = 1:2, k = 4), "not fitted")
  expect_true(is.na(f2$g))
  # the g used is recorded
  expect_true(all(ploidy_correction(qc_sce(cells), g = 0.98, n_cpu = 1)$overlap_g == 0.98))
})

test_that("bins with almost no fragments are left out of the HMM", {
  x <- flat(3, 300)
  sce <- qc_sce(list(x))
  N <- SummarizedExperiment::assay(sce, "overlap_N"); N[451:600, 1] <- 20     # chromosome 4: ~2% of the median
  SummarizedExperiment::assay(sce, "overlap_N") <- N
  E <- SummarizedExperiment::assay(sce, "overlap_E_panel"); E[451:600, 1] <- 0.01
  SummarizedExperiment::assay(sce, "overlap_E_panel") <- E
  out <- ploidy_correction(sce, n_cpu = 1)
  h <- SummarizedExperiment::assay(out, "hmm_cn")[, 1]
  expect_true(all(is.na(h[451:600])))
  expect_equal(out$hmm_ploidy, 3)
  expect_equal(out$hmm_bins, 450)
})

test_that("lowest_peak takes the lowest clear peak, not single low cells", {
  p <- c(1.4, rep(c(3.9, 4.0, 4.1), 10), rep(c(5.8, 6, 6.2), 18), rep(8, 5))
  expect_lt(abs(lowest_peak(p) - 4), 0.05)
  expect_equal(lowest_peak(rep(2, 5)), 2)
})

test_that("cell_cycle_label finds G1, S and G2 relative to the G1 peak", {
  cells <- c(lapply(1:6, function(i) flat(2, 400 + i)),
             list(list(cn = c(rep(2, 300), rep(4, 300)), seed = 410, n_per_copy = 300, e_per_copy2 = 40)),   # S: 3.0
             lapply(1:3, function(i) flat(4, 420 + i)), list(flat(6, 430)))
  sce <- cell_cycle_label(ploidy_correction(qc_sce(cells), n_cpu = 1))
  expect_equal(unique(sce$cycle_base), 2)
  expect_equal(sce$cycle_label, c(rep("G1", 6), "S", rep("G2", 3), ">G2"))
  s <- ploidy_summary(sce, by = "cycle_label")
  expect_equal(s$cells[s$cycle_label == "G2"], 3L)
  expect_equal(s$hmm_ploidy_median[s$cycle_label == "G1"], 2)
})

test_that("overlap_qc flags a lost chromosome, an odd karyotype and depth that disagrees with the HMM", {
  cells <- lapply(1:5, function(i) flat(3, 500 + i))
  odd <- flat(3, 510)
  odd$cn <- c(rep(3, 150), rep(2, 150), rep(3, 150), rep(2, 150))    # what the overlaps say
  cells <- c(cells, list(odd))
  sce <- ploidy_correction(qc_sce(cells), n_cpu = 1)
  # like HEK-1 cell_069: read depth puts chromosome 2 at 1 copy (overlaps: 2) and has lost chromosome 4
  depth <- c(rep(3, 150), rep(1, 150), rep(3, 150), rep(0.05, 150))
  R <- SummarizedExperiment::assay(sce, "reads"); R[, 6] <- depth
  S <- SummarizedExperiment::assay(sce, "segmented"); S[, 6] <- depth
  SummarizedExperiment::assay(sce, "reads") <- R
  SummarizedExperiment::assay(sce, "segmented") <- S
  sce <- overlap_qc(sce)
  expect_equal(sce$qc_pass, c(rep(TRUE, 5), FALSE))
  expect_true(sce$qc_missing_chromosome[6])
  expect_true(sce$qc_karyotype[6])
  expect_true(sce$qc_depth_vs_hmm[6])
  expect_false(any(sce$qc_top_state))
})
