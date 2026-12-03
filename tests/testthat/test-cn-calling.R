# sanitize_ploidy(), detect_wgd(), ploidy_correction(), fitMeans()

test_that("candidate modal states never include CN 1 for a diploid estimate (C3)", {
  for (p in c(1.6, 1.83, 1.97, 2.0, 2.3, 2.45)) {
    m <- sanitize_ploidy(p)
    expect_false(1 %in% m, info = paste("p =", p))
    expect_true(2 %in% m, info = paste("p =", p))
  }
})

test_that("detect_wgd returns FALSE, not NA, for cells without a finite estimate (TODO 0.3b)", {
  hq <- c(2 + seq(-0.1, 0.1, length.out = 20), 4 + seq(-0.1, 0.1, length.out = 10))
  all <- c(hq, NaN, NA)
  w <- detect_wgd(hq, all)
  expect_false(anyNA(w))
  expect_length(w, 32)
  expect_equal(sum(w), 10)
  expect_false(any(w[31:32]))
})

test_that("detect_wgd neither uses nor depends on the random number generator (TODO 0.7)", {
  # three equal groups: the 2-means split depends on the start if the start is random
  hq <- c(2 + seq(-0.05, 0.05, length.out = 10), 3 + seq(-0.05, 0.05, length.out = 10),
          4 + seq(-0.05, 0.05, length.out = 10))
  res <- lapply(1:10, function(sd) withr::with_seed(sd, detect_wgd(hq, hq)))
  expect_true(all(vapply(res, identical, logical(1), res[[1]])))
  withr::local_seed(42)
  before <- .Random.seed
  detect_wgd(hq, hq)
  expect_identical(.Random.seed, before)
})

test_that("ploidy_correction gives every cell a ploidy, including cells with a NaN estimate (TODO 0.3b)", {
  n <- 40
  est <- c(2 + seq(-0.1, 0.1, length.out = 28), 4 + seq(-0.1, 0.1, length.out = 10), NaN, NaN)
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(segmented = matrix(1, 5, n)))
  sce$est_ploidy <- est
  sce$total_reads <- 1e6
  args_seen <- NULL
  local_mocked_bindings(identify_subclones = function(sbird_sce, ...) {
    args_seen <<- list(...)
    SummarizedExperiment::colData(sbird_sce)[["pc_groups"]] <- 1L
    sbird_sce
  })
  # 1.15.0: the window method is never chosen silently
  expect_error(ploidy_correction(sce, min_reads = 5e4), "method = \"window\"")
  out <- ploidy_correction(sce, min_reads = 5e4, method = "window")
  # 1.19.0: the window method still clusters with the changepoint method on the segmented depth (the default of
  # identify_subclones is the consensus method in 1.19.0 and the leiden method from 1.20.0; both need copy calls)
  expect_identical(args_seen$method, "changepoint")
  expect_identical(args_seen$assay, "segmented")
  expect_identical(args_seen$column_name, "pc_groups")
  expect_false(anyNA(out$wgd))
  expect_false(anyNA(out$corr.ploidy))
  expect_equal(sum(out$wgd), 10)
  expect_equal(out$corr.ploidy[39:40], rep(mean(est[1:28]), 2))
})

test_that("ploidy_correction(method = 'overlap') passes the 1.9.0 arguments to overlap_hmm", {
  got <- NULL
  local_mocked_bindings(.overlap_hmm = function(sbird_sce, ...) {
    got <<- list(...)
    sbird_sce$ploidy_source <- c("hmm", "pooled_ratio", "above_range")
    sbird_sce$hmm_ploidy <- c(2.1, 3, 11)
    sbird_sce$pooled_ploidy <- c(2, 3.2, 10.5)
    sbird_sce
  })
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(overlap_C = matrix(1, 5, 3)))
  out <- ploidy_correction(sce, max_identified_state = 8, min_identified_share = 0.7, F = 0.1, cells_per_well = 2,
                           F_window = c(0, 1), F_max = 0.5, F_passes = 4, min_modal_bins = 20, n_cpu = 1,
                           method = "overlap")
  expect_equal(got[c("max_identified_state", "min_identified_share", "F", "cells_per_well", "F_window", "F_max",
                     "F_passes", "min_modal_bins")],
               list(max_identified_state = 8, min_identified_share = 0.7, F = 0.1, cells_per_well = 2,
                    F_window = c(0, 1), F_max = 0.5, F_passes = 4, min_modal_bins = 20))
  expect_equal(out$corr.ploidy, c(2.1, 3.2, NA))
  # defaults
  ploidy_correction(sce, n_cpu = 1, method = "overlap")
  expect_equal(got[c("max_identified_state", "min_identified_share", "F", "cells_per_well", "F_window", "F_max",
                     "F_passes", "min_modal_bins")],
               list(max_identified_state = 9, min_identified_share = 0.5, F = 0, cells_per_well = 1,
                    F_window = c(-0.1, 0.9), F_max = 0.6, F_passes = 3, min_modal_bins = 50))
})

synthetic_segmented <- function() {
  cn <- c(rep(2, 600), rep(3, 200), rep(1, 100), rep(2, 100))
  list(cn = cn, means = withr::with_seed(5, cn * 50 + stats::rnorm(length(cn), sd = 1)),
       reads = withr::with_seed(6, cn * 50 + stats::rnorm(length(cn), sd = 6)))
}

test_that("fitMeans does not use the random number generator (TODO 0.7)", {
  x <- synthetic_segmented()
  sigma <- sqrt(sum((x$means - x$reads)^2))
  withr::local_seed(7)
  before <- .Random.seed
  fitMeans(x$means, TRUE, sigma, expected_ploidy = 2.1)
  expect_identical(.Random.seed, before)
})

test_that("fitMeans gives the same copy numbers whatever the seed, and recovers the profile", {
  x <- synthetic_segmented()
  sigma <- sqrt(sum((x$means - x$reads)^2))
  res <- lapply(1:5, function(sd) withr::with_seed(sd, fitMeans(x$means, TRUE, sigma, expected_ploidy = 2.1)))
  expect_true(all(vapply(res, identical, logical(1), res[[1]])))
  expect_gt(mean(res[[1]] == x$cn), 0.95)
})
