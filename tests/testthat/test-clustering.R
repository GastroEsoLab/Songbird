# clustering(): the membership is in cell order (1.15.0; before, in the vertex order of the graph). Synthetic points.

test_that("clustering returns one label per cell, in cell order", {
  n <- 24; grp <- rep(1:2, each = 12)
  x <- withr::with_seed(3, cbind(stats::rnorm(n, grp * 10), stats::rnorm(n, grp * 10)))
  knn <- t(apply(as.matrix(stats::dist(x)), 1, function(r) order(r)[1:8]))
  m <- suppressMessages(clustering(knn, res = 1))
  expect_length(m, n)
  expect_length(unique(m[grp == 1]), 1); expect_length(unique(m[grp == 2]), 1)
  expect_false(m[1] == m[n])
  # the same points in another cell order give the same grouping of the same cells
  o <- withr::with_seed(5, sample.int(n))
  knn2 <- t(apply(as.matrix(stats::dist(x[o, ])), 1, function(r) order(r)[1:8]))
  m2 <- suppressMessages(clustering(knn2, res = 1))
  expect_equal(as.integer(table(grp[o], m2)[table(grp[o], m2) > 0]), c(12L, 12L))
})
