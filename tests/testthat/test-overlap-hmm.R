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
  sce <- ploidy_correction(overlap_sce(cells), n_cpu = 1)
  expect_equal(sce$ploidy_source, c("hmm", "hmm", "pooled_ratio", "too_shallow"))
  expect_lt(abs(sce$corr.ploidy[1] - 2), 0.02)
  expect_lt(abs(sce$corr.ploidy[2] - (4 * 390 + 6 * 200) / 590), 0.05)
  expect_equal(sce$corr.ploidy[3], sce$pooled_ploidy[3])
  expect_true(is.na(sce$corr.ploidy[4]))
  expect_true(all(is.na(sce$wgd)))
  expect_true("hmm_cn" %in% SummarizedExperiment::assayNames(sce))
  expect_true(all(is.na(SummarizedExperiment::assay(sce, "hmm_cn")[591:600, ])))
  expect_null(sce$pc_groups)
  # lower thresholds let the shallower cells use the HMM and the pooled ratio
  low <- ploidy_correction(overlap_sce(cells), n_cpu = 1, min_fragments = 1e5, min_fragments_pooled = 2e4)
  expect_equal(low$ploidy_source[3:4], c("hmm", "pooled_ratio"))
  # the pooled ratio is divided by g
  r <- 1 - 1 / sce$pooled_ploidy[3]
  expect_equal(ploidy_correction(overlap_sce(cells), n_cpu = 1, g = 0.98)$pooled_ploidy[3], 1 / (1 - r / 0.98))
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
  out <- copyCall(sce, n_cpu = 1)
  expect_equal(out$copy_anchor, c("hmm", "peak"))
  expect_equal(SummarizedExperiment::assay(out, "copy")[, 1], cn)
  expect_equal(copyCall(sce, n_cpu = 1, anchor = "peak")$copy_anchor, c("peak", "peak"))
})
