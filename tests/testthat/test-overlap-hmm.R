# Overlap HMM (R/overlapHMM.R), per-cell ploidy (ploidy_correction method = "overlap") and the anchored copy
# calls (fitMeans cn_anchor, copyCall anchor = "hmm")

sim_counts <- function(cn, E, g = 1, seed = 1) {
  withr::with_seed(seed, stats::rpois(length(cn), g * pmax((cn - 1) / cn, 0) * E))
}

test_that("hmm_overlap recovers a known copy-number profile", {
  chr <- rep(c("1", "2", "3"), each = 200)
  cn <- c(rep(2, 200), rep(2, 80), rep(4, 120), rep(3, 200))
  E <- rep(200, 600)
  h <- hmm_overlap(sim_counts(cn, E), E, chr)
  expect_gt(mean(h$viterbi == cn), 0.97)
  expect_lt(abs(h$viterbi_mean - mean(cn)), 0.05)
  expect_false(anyNA(h$transition))
  expect_equal(h$n_bins, 600L)
})

test_that("8 copies are read as 8 with states 1-12, and unvisited states give no NaN", {
  chr <- rep(c("1", "2"), each = 150)
  E <- rep(4000, 300)
  h <- hmm_overlap(sim_counts(rep(8, 300), E, seed = 2), E, chr)
  expect_equal(h$viterbi_mean, 8)
  expect_false(anyNA(h$transition))
  expect_true(all(is.finite(h$transition)))
})

test_that("g scales the expected overlap rate", {
  chr <- rep("1", 300)
  E <- rep(4000, 300)
  C <- sim_counts(rep(8, 300), E, g = 0.98, seed = 3)
  expect_lt(hmm_overlap(C, E, chr, g = 1)$viterbi_mean, 7.5)
  expect_equal(hmm_overlap(C, E, chr, g = 0.98)$viterbi_mean, 8)
})

test_that("bins without a usable expectation are skipped and returned as NA", {
  chr <- rep("1", 100)
  E <- rep(200, 100); E[c(5, 50)] <- c(NA, 0)
  h <- hmm_overlap(sim_counts(rep(2, 100), rep(200, 100)), E, chr)
  expect_true(all(is.na(h$viterbi[c(5, 50)])))
  expect_equal(h$n_bins, 98L)
  expect_true(all(h$viterbi[-c(5, 50)] == 2))
})

test_that("hmm_overlap with F = 0 is the HMM of 1.8.0", {
  # fixed synthetic input; the expected path and means were computed with Songbird 1.8.0
  # (p17_R1_regress.R, on the package snapshot of 1.8.0)
  chr <- rep(c("1", "2", "3"), each = 300)
  cn <- c(rep(2, 300), rep(10, 100), rep(3, 200), rep(12, 50), rep(6, 250))
  E <- withr::with_seed(31, 300 * exp(stats::rnorm(900, 0, 0.3)))
  C <- withr::with_seed(32, stats::rpois(900, 0.97 * (cn - 1) / cn * E))
  h <- hmm_overlap(C, E, chr, g = 0.97, F = 0)
  r <- rle(h$viterbi)
  expect_identical(r$values, c(2L, 10L, 3L, 11L, 6L))
  expect_identical(r$lengths, c(300L, 100L, 200L, 44L, 256L))
  expect_equal(h$viterbi_mean, 4220 / 900, tolerance = 1e-14)
  expect_equal(h$post_mean, 4.7019813959538581, tolerance = 1e-10)
  expect_equal(h$frac_modal, 1 / 3)
  expect_identical(hmm_overlap(C, E, chr, g = 0.97), h)       # F = 0 is the default
})

test_that("hmm_overlap: the well offset F enters the emission as (k + F - 1)/(k + F)", {
  chr <- rep(c("1", "2"), each = 300)
  k <- c(rep(2, 300), rep(3, 150), rep(4, 150))
  E <- 75 * k^2
  C <- withr::with_seed(41, stats::rpois(600, 0.97 * (k + 0.45 - 1) / (k + 0.45) * E))
  expect_gt(mean(hmm_overlap(C, E, chr, g = 0.97, F = 0.45)$viterbi == k), 0.97)
  expect_lt(mean(hmm_overlap(C, E, chr, g = 0.97)$viterbi == k), 0.5)    # without F the well reads about k + 0.45
  # a negative offset (the bottom of the F window)
  Cn <- withr::with_seed(42, stats::rpois(600, 0.97 * (k - 0.05 - 1) / (k - 0.05) * E))
  expect_gt(mean(hmm_overlap(Cn, E, chr, g = 0.97, F = -0.05)$viterbi == k), 0.97)
  expect_error(hmm_overlap(C, E, chr, F = c(0, 1)), "one finite number")
  expect_error(hmm_overlap(C, E, chr, F = NA_real_), "one finite number")
  expect_error(hmm_overlap(C, E, chr, F = -1), "min\\(states\\) \\+ F")
})

# overlap object for cells in wells with an offset: 2 chromosomes x 300 bins, E = 75 k^2, segmented depth 100 k
offset_sce <- function(cells, g_true = 0.97) {
  nb <- 600
  mk <- function(f) do.call(cbind, lapply(cells, f))
  E <- mk(function(x) 75 * x$k^2)
  C <- mk(function(x) withr::with_seed(x$seed, stats::rpois(nb, g_true * (x$k + x$F_well - 1) / (x$k + x$F_well) * 75 * x$k^2)))
  N <- mk(function(x) 300 * x$k)
  S <- mk(function(x) 100 * x$k)
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(overlap_N = N, overlap_C = C, overlap_E_panel = E,
                                                                   overlap_E_mask = E, segmented = S))
  SummarizedExperiment::rowData(sce)$chr <- rep(c("1", "2"), each = 300)
  SummarizedExperiment::rowData(sce)$overlap_bin_set <- TRUE
  sce
}

test_that("overlap_hmm: per-cell F and cells per well give the HMM the well offset N F", {
  cells <- list(list(k = rep(2, 600), F_well = 0, seed = 51),
                list(k = rep(4, 600), F_well = 0.5, seed = 52))     # a 2-cell well with F = 0.25 per cell
  sce <- offset_sce(cells)
  out <- overlap_hmm(sce, g = 0.97, F = c(0, 0.25), cells_per_well = c(1, 2), n_cpu = 1)
  H <- SummarizedExperiment::assay(out, "hmm_cn")
  expect_gt(mean(H[, 2] == 4), 0.97)
  expect_lt(abs(out$pooled_ploidy[2] - 4), 0.1)                 # DNA content K - N F, with K about 4.5
  expect_equal(unname(out$ploidy_source), c("hmm", "hmm"))
  # the same from colData columns
  sce$F_test <- c(0, 0.25)
  sce$N_test <- c(1, 2)
  out2 <- overlap_hmm(sce, g = 0.97, F = "F_test", cells_per_well = "N_test", n_cpu = 1)
  expect_identical(SummarizedExperiment::assay(out2, "hmm_cn"), H)
  expect_identical(out2$pooled_ploidy, out$pooled_ploidy)
  # F = 0 (default): the well reads about 4.5 copies; cell 1 (F = 0 in both runs) is unchanged
  out0 <- overlap_hmm(sce, g = 0.97, n_cpu = 1)
  H0 <- SummarizedExperiment::assay(out0, "hmm_cn")
  expect_lt(mean(H0[, 2] == 4), 0.5)
  expect_identical(H0[, 1], H[, 1])
  expect_equal(out0$pooled_ploidy[2], out$pooled_ploidy[2] + 0.5)
  # F = 0 does not need cells_per_well; a non-finite F is replaced by 0 with a warning
  expect_no_warning(o3 <- overlap_hmm(sce, g = 0.97, cells_per_well = c(NA, 1), n_cpu = 1))
  expect_identical(SummarizedExperiment::assay(o3, "hmm_cn"), H0)
  expect_warning(o4 <- overlap_hmm(sce, g = 0.97, F = c(NA, 0.25), cells_per_well = c(1, 2), n_cpu = 1), "not finite")
  expect_identical(SummarizedExperiment::assay(o4, "hmm_cn"), H)
  expect_error(overlap_hmm(sce, F = "no_such_column", n_cpu = 1), "colData column name")
  expect_error(overlap_hmm(sce, F = 0.1, cells_per_well = "no_such_column", n_cpu = 1), "colData column name")
  expect_error(overlap_hmm(sce, F = c(0, -1), cells_per_well = c(1, 2), n_cpu = 1), "must be > 0")
})

# a small songbird object with overlap assays: 3 chromosomes x 200 bins, the last 10 bins outside the bin set
overlap_sce <- function(cells) {
  nb <- 600
  chr <- rep(c("1", "2", "3"), each = 200)
  mk <- function(f) do.call(cbind, lapply(cells, f))
  C <- mk(function(x) sim_counts(x$cn, x$E, seed = x$seed))
  E <- mk(function(x) x$E)
  N <- mk(function(x) rep(x$n_per_bin, nb))
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(overlap_N = N, overlap_C = C, overlap_E_panel = E, overlap_E_mask = E))
  SummarizedExperiment::rowData(sce)$chr <- chr
  SummarizedExperiment::rowData(sce)$overlap_bin_set <- c(rep(TRUE, nb - 10), rep(FALSE, 10))
  sce
}

test_that("ploidy_correction(method = 'overlap') gives a per-cell ploidy, with fallbacks for shallow cells", {
  cells <- list(
    list(cn = rep(2, 600), E = rep(200, 600), n_per_bin = 1000, seed = 11),                     # deep diploid
    list(cn = c(rep(4, 400), rep(6, 200)), E = rep(400, 600), n_per_bin = 1500, seed = 12),    # deep, 4 and 6
    list(cn = rep(2, 600), E = rep(20, 600), n_per_bin = 300, seed = 13),                      # 177,000 fragments
    list(cn = rep(2, 600), E = rep(2, 600), n_per_bin = 50, seed = 14))                        # 29,500 fragments
  # no segmented assay here: hmm_ploidy is the mean state over the identified bins (all bins: no state above 9)
  expect_message(sce <- ploidy_correction(overlap_sce(cells), n_cpu = 1, method = "overlap"), "no segmented assay")
  expect_equal(sce$ploidy_source, c("hmm", "hmm", "pooled_ratio", "too_shallow"))
  expect_identical(sce$hmm_ploidy, sce$hmm_ploidy_raw)
  expect_equal(sce$hmm_unidentified_frac, rep(0, 4))
  expect_lt(abs(sce$corr.ploidy[1] - 2), 0.02)
  expect_lt(abs(sce$corr.ploidy[2] - (4 * 390 + 6 * 200) / 590), 0.05)
  expect_equal(sce$corr.ploidy[3], sce$pooled_ploidy[3])
  expect_true(is.na(sce$corr.ploidy[4]))
  expect_true(all(is.na(sce$wgd)))
  expect_true("hmm_cn" %in% SummarizedExperiment::assayNames(sce))
  expect_true(all(is.na(SummarizedExperiment::assay(sce, "hmm_cn")[591:600, ])))
  expect_null(sce$pc_groups)
  # lower thresholds let the shallower cells use the HMM and the pooled ratio
  low <- suppressMessages(ploidy_correction(overlap_sce(cells), n_cpu = 1, method = "overlap", min_fragments = 1e5,
                                            min_fragments_pooled = 2e4))
  expect_equal(low$ploidy_source[3:4], c("hmm", "pooled_ratio"))
  # the pooled ratio is divided by g
  r <- 1 - 1 / sce$pooled_ploidy[3]
  expect_equal(suppressMessages(ploidy_correction(overlap_sce(cells), n_cpu = 1, g = 0.98,
                                                  method = "overlap"))$pooled_ploidy[3], 1 / (1 - r / 0.98))
})

test_that("fitMeans with cn_anchor takes its scale from the anchor", {
  cn <- c(rep(2, 600), rep(3, 200), rep(1, 100), rep(2, 100))
  means <- withr::with_seed(5, cn * 1.7 + stats::rnorm(length(cn), sd = 0.05))
  anchor <- cn
  anchor[withr::with_seed(7, sample.int(length(cn), 50))] <- 4   # the anchor may be wrong in some bins: the median is robust
  expect_equal(fitMeans(means, TRUE, sigma = 30, expected_ploidy = 3, cn_anchor = anchor), cn)
  # too few anchored bins: falls back to the search
  sparse <- rep(NA_real_, length(cn)); sparse[1:5] <- 2
  expect_identical(fitMeans(means, TRUE, 30, 2.1, cn_anchor = sparse), fitMeans(means, TRUE, 30, 2.1))
})

test_that("copyCall anchors only cells whose ploidy came from the HMM", {
  cn <- c(rep(2, 600), rep(3, 200), rep(1, 100), rep(2, 100))
  seg <- cbind(cn * 1.7, cn * 1.7)
  reads <- seg + withr::with_seed(6, matrix(stats::rnorm(length(seg), sd = 0.1), ncol = 2))
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(segmented = seg, reads = reads, hmm_cn = cbind(cn, cn)))
  sce$corr.ploidy <- c(3.5, 2.1)            # deliberately wrong for cell 1: the anchor must win
  sce$ploidy_source <- c("hmm", "pooled_ratio")
  # no hmm_max_identified_state (as from 1.8.0): all HMM bins set the scale
  expect_message(out <- copyCall(sce, n_cpu = 1), "hmm_max_identified_state is missing")
  # 1.15.0: a cell without an HMM ploidy gets no call; the search over modal states runs only on request
  expect_equal(out$copy_anchor, c("hmm", "none"))
  expect_equal(SummarizedExperiment::assay(out, "copy")[, 1], cn)
  expect_true(all(is.na(SummarizedExperiment::assay(out, "copy")[, 2])))
  old <- suppressMessages(copyCall(sce, n_cpu = 1, fallback = "peak"))        # the behaviour of 1.14.0
  expect_equal(old$copy_anchor, c("hmm", "peak"))
  expect_equal(SummarizedExperiment::assay(old, "copy")[, 2], cn)
  expect_equal(copyCall(sce, n_cpu = 1, anchor = "peak")$copy_anchor, c("peak", "peak"))
  # an HMM cell with fewer than 10 bins to set the scale is not sent into the search under the label "hmm"
  few <- sce; a <- SummarizedExperiment::assay(few, "hmm_cn"); a[6:1000, 1] <- NA
  SummarizedExperiment::assay(few, "hmm_cn") <- a
  expect_equal(suppressMessages(copyCall(few, n_cpu = 1))$copy_anchor, c("none", "none"))
  expect_equal(suppressMessages(copyCall(few, n_cpu = 1, fallback = "peak"))$copy_anchor, c("peak", "peak"))
  # no estimate on the object: an error that names the choice, not a silent search
  bare <- SingleCellExperiment::SingleCellExperiment(assays = list(segmented = seg, reads = reads))
  expect_error(copyCall(bare, n_cpu = 1), "anchor = \"peak\"")
  expect_equal(copyCall(bare, n_cpu = 1, anchor = "peak")$copy_anchor, c("peak", "peak"))
})
