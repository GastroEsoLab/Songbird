# QC plot printer (plot_cn_qc) and its per-bin data (cn_profile_data); profile_sce() is in helper-synthetic.R

cn1 <- c(rep(2, 100), rep(2, 40), rep(3, 60), rep(4, 100))

test_that("cn_profile_data puts read depth, overlaps and adjacency on the same copy-number scale", {
  sce <- profile_sce(list(cn1), g = 0.98)
  p <- cn_profile_data(sce, 1, g = 0.98, mu = 200)
  b <- p$bins
  inner <- c(20:80, 160:180, 220:280)              # away from changes and chromosome ends
  expect_equal(b$depth_cn[inner], cn1[inner])
  expect_lt(max(abs(b$overlap_roll[inner] - cn1[inner])), 1e-6)
  expect_lt(max(abs(b$adjacency_roll[inner] - cn1[inner])), 1e-6)
  expect_equal(nrow(p$segments), 4L)
  expect_equal(p$segments$overlap_cn, c(2, 2, 3, 4))
  # without mu' no adjacency estimate
  expect_true(all(is.na(cn_profile_data(sce, 1, g = 0.98)$bins$adjacency_roll)))
})

test_that("plot_cn_qc writes one PDF with a summary and a page per cell", {
  sce <- profile_sce(list(cn1, rep(2, 300), rep(4, 300)))
  sce$cycle_label <- c("S", "G1", "G2")
  f <- withr::local_tempfile(fileext = ".pdf")
  expect_equal(plot_cn_qc(sce, f), f)
  expect_gt(file.size(f), 10000)
  f2 <- withr::local_tempfile(fileext = ".pdf")
  plot_cn_qc(sce, f2, cells = "cell2")
  expect_lt(file.size(f2), file.size(f))
})
