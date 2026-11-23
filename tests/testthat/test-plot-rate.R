# Adjacency rate vs overlap rate per bin (plot_rate_scatter, rate_data); profile_sce() is in helper-synthetic.R

test_that("on exact cells the bins lie on the theory line and every fit recovers it", {
  g <- 0.98; mu <- 250
  sce <- profile_sce(list(c(rep(2, 100), rep(3, 100), rep(4, 100))), mu = mu, g = g)
  r <- rate_data(sce, 1, g = g)
  expect_equal(nrow(r$data), 300)
  expect_equal(r$data$y, g - g / mu * r$data$x)                       # y = g - (g/mu') x
  expect_equal(sort(unique(round(r$data$x, 8))), sort(round(mu / c(2, 3, 4), 8)))
  for (f in list(r$lm_free, r$lm_fixed, r$pois_free, r$pois_fixed)) {
    expect_equal(f, c(g, -g / mu), tolerance = 1e-7)
  }
  # pooled per HMM state, each state sits on the line at its k
  expect_equal(r$by_state$x, mu / c(2, 3, 4))
  expect_equal(r$by_state$y, g * (c(2, 3, 4) - 1) / c(2, 3, 4))
  # no 'counts' assay in this object: depth falls back to fragments N, which take 3 values (2-3 decile groups)
  expect_equal(r$depth_source, "fragments")
  expect_true(nrow(r$by_depth) %in% 2:3)
  expect_true(all(c("C", "E", "N", "reads") %in% names(r$data)))
  # with a 'counts' assay, reads per bin are used
  sc <- profile_sce(list(c(rep(2, 100), rep(3, 100), rep(4, 100))), mu = mu, g = g)
  SummarizedExperiment::assay(sc, "counts", withDimnames = FALSE) <- matrix(seq(100, by = 3, length.out = 300), ncol = 1)
  rc <- rate_data(sc, 1, g = g)
  expect_equal(rc$depth_source, "reads")
  expect_equal(nrow(rc$by_depth), 10)
  # a uniform cell's pooled point is its k; in a mixed cell the two axes pool with different weights (E vs N(N-1)/L)
  u <- rate_data(profile_sce(list(rep(4, 300)), mu = mu, g = g), 1, g = g)
  expect_equal(unname(u$point), c(mu / 4, g * 3 / 4))
})

test_that("raw counts: an exact uniform cell implies its copy number, and states sit on their lines", {
  g <- 0.98; mu <- 250
  u <- count_data(profile_sce(list(rep(4, 300)), mu = mu, g = g), 1, g = g)
  s1 <- g / (mu * u$rho)
  for (f in list(u$lm_fixed, u$pois_fixed)) expect_equal(1 + f[2] / s1, 4, tolerance = 1e-8)
  expect_equal(u$data$x, u$data$Dex); expect_equal(u$data$y, u$data$C)
  # mixed cell: each state's mean bin lies on its own line (within the small N - 1 effect on rho)
  m <- count_data(profile_sce(list(c(rep(2, 100), rep(3, 100), rep(4, 100))), mu = mu, g = g), 1, g = g)
  k_state <- 1 + (m$by_state$y / m$by_state$x) * mu * m$rho / g
  expect_equal(k_state, c(2, 3, 4), tolerance = 1e-2)
  sce <- profile_sce(list(c(rep(2, 150), rep(3, 150)), rep(2, 300), rep(4, 300)))
  f <- withr::local_tempfile(fileext = ".pdf")
  expect_equal(plot_count_scatter(sce, f), f)
  expect_gt(file.size(f), 5000)
})

test_that("the general IRLS solver handles an offset", {
  set.seed(11)
  E <- runif(400, 5, 80); x <- runif(400, 50, 150)
  C <- rpois(400, E * (0.98 - 0.98 / 250 * x))
  b <- pois_irls(matrix(E * x, ncol = 1), C, offset = 0.98 * E, start = -0.004)
  ref <- unname(coef(glm(C ~ 0 + I(E * x) + offset(0.98 * E), family = poisson(link = "identity"), start = -0.004)))
  expect_equal(b, ref, tolerance = 1e-6)
})

test_that("plot_rate_scatter writes a PDF and copes with a missing mu'", {
  sce <- profile_sce(list(c(rep(2, 150), rep(3, 150)), rep(2, 300), rep(4, 300)))
  sce$cycle_label <- c("S", "G1", "G2"); sce$qc_karyotype <- c(TRUE, FALSE, FALSE)
  f <- withr::local_tempfile(fileext = ".pdf")
  expect_equal(plot_rate_scatter(sce, f), f)
  expect_gt(file.size(f), 5000)
  sce$adj_mu <- NA
  f2 <- withr::local_tempfile(fileext = ".pdf")
  expect_equal(plot_rate_scatter(sce, f2), f2)
})

# --- 1.15.0: the default object (new estimate; no hmm_cn, no hmm_ploidy); default_sce() is in helper-excess.R ---

# default_sce() with bin coordinates and exact same-molecule counts for its true copy numbers
rate_default_sce <- function(mu = 250) {
  sce <- default_sce()
  SummarizedExperiment::rowData(sce)$start <- rep(seq(1, by = 500000, length.out = 300), 4)
  SummarizedExperiment::rowData(sce)$end <- SummarizedExperiment::rowData(sce)$start + 500000 - 1
  N <- SummarizedExperiment::assay(sce, "overlap_N"); k <- do.call(cbind, default_profiles())
  SummarizedExperiment::assay(sce, "overlap_D_sig", withDimnames = FALSE) <- mu * N * (N - 1) / 500000 / k + 3
  SummarizedExperiment::assay(sce, "overlap_D_bg", withDimnames = FALSE) <- matrix(26, nrow(N), ncol(N))
  sce$adj_mu <- mu
  sce
}

test_that("on the default object the bins are pooled per delivered copy number", {
  mu <- 250
  new <- rate_default_sce(mu)
  expect_identical(state_assay(new), "copy")
  pc <- pair_counts(new, 1)
  expect_equal(pc$d$state, unname(SummarizedExperiment::assay(new, "copy")[, 1]))
  r <- rate_data(new, 1, g = 0.97)
  expect_equal(nrow(r$data), 1200)
  expect_equal(as.numeric(r$by_state$group), 1:3)
  expect_equal(r$by_state$bins, c(100L, 950L, 150L))
  expect_equal(r$by_state$x, mu / 1:3)                                  # adjacency rate of k copies: mu' / k
  # overlap rate of k copies with the excess A = 0.1 of the synthetic cells: g (k - 1 + A) / k
  expect_equal(r$by_state$y, 0.97 * (1:3 - 1 + 0.1) / 1:3, tolerance = 0.03)
  # the cell without a call: bins and fits, but no state and no points pooled per state
  r5 <- rate_data(new, 5, g = 0.97)
  expect_gt(nrow(r5$data), 0)
  expect_true(all(is.na(r5$data$state)))
  expect_equal(nrow(r5$by_state), 0L)
  expect_true(all(is.finite(r5$point)))
  # an object with the HMM states uses them, as before
  both <- new
  SummarizedExperiment::assay(both, "hmm_cn", withDimnames = FALSE) <- do.call(cbind, default_profiles()) + 1
  expect_identical(state_assay(both), "hmm_cn")
  expect_equal(as.numeric(rate_data(both, 1, g = 0.97)$by_state$group), 2:4)
})

test_that("plot_rate_scatter and plot_count_scatter write PDFs for the default object", {
  new <- rate_default_sce()
  f <- withr::local_tempfile(fileext = ".pdf"); f2 <- withr::local_tempfile(fileext = ".pdf")
  expect_equal(plot_rate_scatter(new, f), f)
  expect_equal(plot_count_scatter(new, f2), f2)
  expect_gt(file.size(f), 5000)
  expect_gt(file.size(f2), 5000)
  # only the cell without a call
  f3 <- withr::local_tempfile(fileext = ".pdf")
  expect_equal(plot_rate_scatter(new, f3, cells = "cell5"), f3)
  expect_gt(file.size(f3), 5000)
  # the plain default object has no mu': the pages say so
  f4 <- withr::local_tempfile(fileext = ".pdf")
  expect_equal(plot_count_scatter(default_sce(), f4), f4)
})

test_that("the rate and count pages are written after copyCall(anchor = 'peak') and with HMM columns that make no call", {
  new <- rate_default_sce()
  pk <- suppressMessages(copyCall(new, n_cpu = 1, anchor = "peak"))
  expect_identical(pk$copy_anchor, rep("peak", 5))
  expect_match(ploidy_text(pk, plot_ploidy(pk), 1), "(excess; calls: peak)", fixed = TRUE)
  f <- withr::local_tempfile(fileext = ".pdf"); f2 <- withr::local_tempfile(fileext = ".pdf")
  expect_equal(plot_rate_scatter(pk, f), f)
  expect_equal(plot_count_scatter(pk, f2), f2)
  expect_gt(file.size(f), 5000); expect_gt(file.size(f2), 5000)
  # hmm_ploidy and hmm_source of an overlap_hmm run after the default estimate: the order is that of the calls
  both <- new; both$hmm_ploidy <- c(9, 1, 8, 2, 3); both$hmm_source <- "hmm"
  expect_identical(scatter_order(both, NULL, TRUE), scatter_order(new, NULL, TRUE))
  f3 <- withr::local_tempfile(fileext = ".pdf")
  expect_equal(plot_rate_scatter(both, f3), f3)
  expect_gt(file.size(f3), 5000)
})
