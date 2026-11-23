# Observed vs expected scatter plots (plot_overlap_scatter, plot_adjacency_scatter) and scatter_data();
# profile_sce() is in helper-synthetic.R

# exact cells whose bins differ in depth: E, C and N scale with f, D_sig follows N
varied_sce <- function(cn_list, mu = 250, g = 0.98) {
  sce <- profile_sce(cn_list, mu = mu, g = g)
  f <- seq(0.5, 1.5, length.out = nrow(sce))
  for (a in c("overlap_E_panel", "overlap_C", "overlap_N")) {
    SummarizedExperiment::assay(sce, a) <- SummarizedExperiment::assay(sce, a) * f
  }
  N <- SummarizedExperiment::assay(sce, "overlap_N"); k <- SummarizedExperiment::assay(sce, "hmm_cn")
  SummarizedExperiment::assay(sce, "overlap_D_sig") <- mu * N * (N - 1) / 500000 / k + 3
  sce
}

test_that("scatter_data gives the theoretical slopes on exact cells", {
  sce <- varied_sce(list(rep(4, 300), rep(2, 300)))
  o4 <- scatter_data(sce, 1, "overlap"); o2 <- scatter_data(sce, 2, "overlap")
  expect_equal(nrow(o4$data), 300)
  expect_equal(o4$slope, 0.98 * 3 / 4)
  expect_equal(o4$ratio, 0.98 * 3 / 4)
  expect_equal(o4$free[2], 0.98 * 3 / 4)
  expect_lt(abs(o4$free[1]), 1e-8)
  expect_equal(o4$pois0, 0.98 * 3 / 4)
  expect_equal(o4$pois_free[2], 0.98 * 3 / 4, tolerance = 1e-8)
  expect_lt(abs(o4$pois_free[1]), 1e-6)
  expect_equal(o2$ratio, 0.98 / 2)
  a4 <- scatter_data(sce, 1, "adjacency", mu = 250); a2 <- scatter_data(sce, 2, "adjacency", mu = 250)
  expect_equal(a4$slope, 1 / 4)
  expect_equal(a4$free[2], 1 / 4)
  expect_lt(abs(a4$free[1]), 1e-8)
  expect_equal(a4$pois0, 1 / 4, tolerance = 1e-8)
  expect_equal(a4$pois_free[2], 1 / 4, tolerance = 1e-8)
  expect_lt(abs(a4$pois_free[1]), 1e-6)
  expect_equal(a2$ratio, 1 / 2)
  expect_true(all(a4$data$state == 4))
})

test_that("the free Poisson fit matches glm(poisson(link = 'identity')) on integer counts", {
  set.seed(7)
  x <- runif(300, 5, 100); y <- rpois(300, 4 + 0.6 * x)
  ref <- unname(coef(glm(y ~ x, family = poisson(link = "identity"), start = c(4, 0.6))))
  expect_equal(pois_fit(x, y), ref, tolerance = 1e-6)
  expect_equal(pois_fit(x, y, intercept = FALSE), c(0, sum(y) / sum(x)))
  # extra variance changes the weights but not an exact line
  expect_equal(pois_fit(x, 2 + 0.5 * x, v0 = rep(3, 300)), c(2, 0.5), tolerance = 1e-8)
})

test_that("bins without an expectation are left out", {
  sce <- varied_sce(list(rep(2, 300)))
  E <- SummarizedExperiment::assay(sce, "overlap_E_panel"); E[1:10, 1] <- 0; E[11, 1] <- NA
  SummarizedExperiment::assay(sce, "overlap_E_panel") <- E
  expect_equal(nrow(scatter_data(sce, 1, "overlap")$data), 289)
  expect_equal(nrow(scatter_data(sce, 1, "adjacency", mu = 250)$data), 289)
})

test_that("plot_overlap_scatter and plot_adjacency_scatter write PDFs", {
  sce <- varied_sce(list(c(rep(2, 100), rep(3, 100), rep(4, 100)), rep(2, 300), rep(4, 300)))
  sce$cycle_label <- c("S", "G1", "G2"); sce$qc_karyotype <- c(TRUE, FALSE, FALSE)
  f1 <- withr::local_tempfile(fileext = ".pdf"); f2 <- withr::local_tempfile(fileext = ".pdf")
  expect_equal(plot_overlap_scatter(sce, f1), f1)
  expect_equal(plot_adjacency_scatter(sce, f2, cells = c("cell1", "cell3")), f2)
  expect_gt(file.size(f1), 5000)
  expect_gt(file.size(f2), 5000)
  # without mu' the adjacency pages say so instead of failing
  sce$adj_mu <- NA
  f3 <- withr::local_tempfile(fileext = ".pdf")
  expect_equal(plot_adjacency_scatter(sce, f3), f3)
})

# --- 1.15.0: the default object (new estimate; no hmm_cn, no hmm_ploidy); default_sce() is in helper-excess.R ---

# default_sce() with bin coordinates and exact same-molecule counts for its true copy numbers (adjacency plots)
default_adj_sce <- function(mu = 250) {
  sce <- default_sce()
  SummarizedExperiment::rowData(sce)$start <- rep(seq(1, by = 500000, length.out = 300), 4)
  SummarizedExperiment::rowData(sce)$end <- SummarizedExperiment::rowData(sce)$start + 500000 - 1
  N <- SummarizedExperiment::assay(sce, "overlap_N"); k <- do.call(cbind, default_profiles())
  SummarizedExperiment::assay(sce, "overlap_D_sig", withDimnames = FALSE) <- mu * N * (N - 1) / 500000 / k + 3
  SummarizedExperiment::assay(sce, "overlap_D_bg", withDimnames = FALSE) <- matrix(26, nrow(N), ncol(N))
  sce$adj_mu <- mu
  sce
}

test_that("scatter_data on the default object: the state is the delivered copy number, the fits are unchanged", {
  new <- default_sce()
  o1 <- scatter_data(new, 1, "overlap")
  expect_equal(nrow(o1$data), 1200)
  expect_equal(o1$data$state, unname(SummarizedExperiment::assay(new, "copy")[, 1]))
  expect_setequal(unique(o1$data$state), 1:3)
  # the state only colours the dots: the fits are those of the counts
  C <- SummarizedExperiment::assay(new, "overlap_C")[, 1]; E <- SummarizedExperiment::assay(new, "overlap_E_panel")[, 1]
  expect_equal(o1$ratio, sum(C) / sum(E))
  expect_equal(o1$pois0, sum(C) / sum(E))
  # the cell without a call: all bins, no state
  o5 <- scatter_data(new, 5, "overlap")
  expect_equal(nrow(o5$data), 1200)
  expect_true(all(is.na(o5$data$state)))
  expect_true(is.finite(o5$ratio))
  # with the HMM states in the object they are used, as before
  both <- new
  SummarizedExperiment::assay(both, "hmm_cn", withDimnames = FALSE) <- do.call(cbind, default_profiles()) + 1
  expect_equal(scatter_data(both, 1, "overlap")$data$state, default_profiles()[[1]] + 1)
  expect_equal(scatter_data(both, 1, "overlap")[-1], o1[-1])
})

test_that("plot_overlap_scatter and plot_adjacency_scatter write PDFs for the default object", {
  new <- default_adj_sce()
  expect_identical(scatter_order(new, NULL, TRUE), c(1L, 3L, 4L, 2L, 5L))     # by the ploidy that made the calls
  expect_identical(scatter_order(new, NULL, FALSE), 1:5)
  f1 <- withr::local_tempfile(fileext = ".pdf"); f2 <- withr::local_tempfile(fileext = ".pdf")
  expect_no_warning(expect_equal(plot_overlap_scatter(new, f1), f1))
  expect_equal(plot_adjacency_scatter(new, f2), f2)
  expect_gt(file.size(f1), 5000)
  expect_gt(file.size(f2), 5000)
  a1 <- scatter_data(new, 1, "adjacency", mu = 250)
  expect_equal(a1$data$state, unname(SummarizedExperiment::assay(new, "copy")[, 1]))
  # without adjacency counts (the plain default object) the adjacency pages say so
  f3 <- withr::local_tempfile(fileext = ".pdf")
  expect_equal(plot_adjacency_scatter(default_sce(), f3), f3)
})

test_that("the scatter pages follow the calling estimate when HMM columns exist, and run after anchor = 'peak'", {
  new <- default_adj_sce()
  # overlap_hmm after the default estimate leaves hmm_ploidy and hmm_source: they do not order the cells
  both <- new; both$hmm_ploidy <- c(9, 1, 8, 2, 3); both$hmm_source <- "hmm"
  expect_identical(plot_ploidy(both)$label, "ploidy")
  expect_identical(scatter_order(both, NULL, TRUE), c(1L, 3L, 4L, 2L, 5L))
  # the overlap HMM makes the calls: ordered by hmm_ploidy, as in 1.14.0
  old <- both; S4Vectors::metadata(old)$ploidy_method <- "overlap"; old$ploidy_source <- "hmm"
  expect_identical(plot_ploidy(old)$label, "HMM ploidy")
  expect_identical(scatter_order(old, NULL, TRUE), c(2L, 4L, 5L, 3L, 1L))
  # calls from the search: the subtitle names it, the pages are written
  pk <- suppressMessages(copyCall(new, n_cpu = 1, anchor = "peak"))
  expect_match(ploidy_text(pk, plot_ploidy(pk), 2), "(excess; calls: peak)", fixed = TRUE)
  f1 <- withr::local_tempfile(fileext = ".pdf"); f2 <- withr::local_tempfile(fileext = ".pdf")
  expect_no_warning(expect_equal(plot_overlap_scatter(pk, f1), f1))
  expect_equal(plot_adjacency_scatter(pk, f2), f2)
  expect_gt(file.size(f1), 5000); expect_gt(file.size(f2), 5000)
})
