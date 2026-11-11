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
