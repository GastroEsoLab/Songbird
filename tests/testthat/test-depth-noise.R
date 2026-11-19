# 1.10.0 (TODO R1, R2): segmentation without the filtered bins, and the depth noise columns. Synthetic data only.

test_that("segment_reads leaves the filtered bins out of the segmentation (R1)", {
  set.seed(101)
  x <- c(stats::rnorm(300, 2, 0.1), stats::rnorm(300, 3, 0.1))
  filtered <- rep(FALSE, 600); filtered[c(50:55, 200, 380:390)] <- TRUE
  reads <- x; reads[filtered] <- 0                       # as estimate.ploidy stores them
  seg <- segment_reads(reads, filtered)
  # the unfiltered bins get the segmentation of the profile without the filtered bins
  expect_equal(seg[!filtered], ubh_segment(x[!filtered]))
  expect_true(all(seg[filtered] == 0))
  # one true breakpoint; the old input (zeros inside the profile) makes more
  n_break <- function(v) sum(diff(v) != 0)
  expect_equal(n_break(seg[!filtered]), 1)
  expect_gt(n_break(ubh_segment(reads)[!filtered]), 1)
})

test_that("segment_reads without a filter, or with too few bins left, is ubh_segment", {
  set.seed(102)
  x <- stats::rnorm(400, 2, 0.1)
  expect_equal(segment_reads(x), ubh_segment(x))
  f <- rep(TRUE, 400); f[1:50] <- FALSE
  expect_equal(segment_reads(x, f), ubh_segment(x))
})

# cells x bins of fragment counts: 4 chromosomes x 300 bins, shared profile w, k copies with a per-copy
# log-normal factor (squared CV tau) and a factor shared by the copies between chromosomes (squared CV chr_cv2)
noise_sce <- function(n_cells = 24, tau = 0, chr_cv2 = 0, m = 60, k = 2, seed = 1, gain = FALSE) {
  set.seed(seed)
  nb <- 1200; chr <- rep(as.character(1:4), each = 300); w <- exp(stats::rnorm(nb, 0, 0.2))
  ln <- function(n, cv2) if (cv2 <= 0) rep(1, n) else { s2 <- log(1 + cv2); exp(stats::rnorm(n, -s2 / 2, sqrt(s2))) }
  N <- vapply(seq_len(n_cells), function(j) {
    lam <- rowSums(vapply(seq_len(k), function(i) m * w * ln(nb, tau), numeric(nb))) * ln(4, chr_cv2)[as.integer(chr)]
    if (gain && j == 1) lam[1:150] <- lam[1:150] * 1.5   # a gain on half of chromosome 1 in cell 1
    stats::rpois(nb, lam)
  }, numeric(nb))
  seg <- matrix(1, nb, n_cells); if (gain) seg[1:150, 1] <- 1.5
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(overlap_N = N, segmented = seg))
  SummarizedExperiment::rowData(sce)$chr <- chr
  SummarizedExperiment::rowData(sce)$overlap_bin_set <- TRUE
  colnames(sce) <- paste0("cell", seq_len(n_cells))
  sce
}

test_that("depth_cv2 is 0 for count noise and tau / k for a per-copy variance (R2)", {
  s0 <- depth_dispersion(noise_sce(tau = 0, seed = 11))
  expect_lt(abs(mean(s0$depth_cv2)), 0.002)
  expect_equal(mean(s0$depth_index), 1, tolerance = 0.15)
  s2 <- depth_dispersion(noise_sce(tau = 0.08, k = 2, seed = 12))
  expect_equal(mean(s2$depth_cv2), 0.04, tolerance = 0.15)
  s4 <- depth_dispersion(noise_sce(tau = 0.08, k = 4, seed = 13))
  expect_equal(mean(s4$depth_cv2), 0.02, tolerance = 0.15)
  expect_true(all(s2$depth_cv2_bins == 1200))
})

test_that("the normaliser per chromosome takes out the variance between chromosomes", {
  s <- depth_dispersion(noise_sce(tau = 0, chr_cv2 = 0.05, seed = 14))
  expect_lt(abs(mean(s$depth_cv2)), 0.003)
})

test_that("unit = 'segment' takes out a copy-number change inside a chromosome", {
  sce <- noise_sce(tau = 0, seed = 15, gain = TRUE)
  a <- depth_dispersion(sce, unit = "chromosome")
  b <- depth_dispersion(sce, unit = "segment")
  expect_gt(a$depth_cv2[1], 0.005)
  expect_lt(abs(b$depth_cv2[1]), 0.003)
  expect_lt(abs(mean(a$depth_cv2[-1])), 0.003)
})

test_that("depth_dispersion gives NA for cells with too few bins and checks its input", {
  sce <- noise_sce(seed = 16)
  N <- SummarizedExperiment::assay(sce, "overlap_N"); N[51:1200, 2] <- 0
  SummarizedExperiment::assay(sce, "overlap_N") <- N
  out <- depth_dispersion(sce, min_fragments = 1000)
  expect_true(is.na(out$depth_cv2[2]))
  expect_false(anyNA(out$depth_cv2[-2]))
  SummarizedExperiment::assays(sce)$segmented <- NULL
  expect_error(depth_dispersion(sce, unit = "segment"), "segmented")
})
