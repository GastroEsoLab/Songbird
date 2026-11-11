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
