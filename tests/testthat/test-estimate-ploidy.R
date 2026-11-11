# estimate.ploidy() end to end on synthetic bedpe files with known copy number

synthetic_estimate <- function(cn, s, chr_len, seed) {
  f <- withr::local_tempfile(fileext = ".bedpe")
  write_bedpe(sim_cell(cn_profile(cn = cn, chr_len = chr_len), s = s, seed = seed), f)
  bd <- estimate.ploidy(f, sim_bins(chr_len = chr_len), min_length = 50, max_length = NULL, tag_overlap = 10)
  list(file_est = bd$est_ploidy[1], bins = bd)
}

test_that("a cell whose 99th percentile of OlapCount is 1 gets a finite estimate (TODO 0.3b)", {
  f <- withr::local_tempfile(fileext = ".bedpe")
  write_bedpe(sim_cell(cn_profile(cn = 2, chr_len = 50e6), s = 0.02, seed = 11), f)

  # precondition: this cell has q99(OlapCount) = 1, the case that gave NaN in 1.3.0
  bed <- load.preprocess.bed(f, 10, 0)
  ml <- min(max(bed$Length), stats::quantile(bed$Length, .99))
  bed <- bed[Length > 50 & Length < ml]
  oc <- count.overlaps(bed, min.size = 50, max.size = ml)
  expect_equal(unname(stats::quantile(oc$Count.Over + oc$Count.Upstream, .99)), 1)

  bd <- estimate.ploidy(f, sim_bins(chr_len = 50e6), min_length = 50, max_length = NULL, tag_overlap = 10)
  expect_true(is.finite(bd$est_ploidy[1]))
})

test_that("2 and 4 copies are recovered on synthetic cells", {
  e2 <- synthetic_estimate(cn = 2, s = 0.5,  chr_len = 100e6, seed = 2)$file_est
  e4 <- synthetic_estimate(cn = 4, s = 0.25, chr_len = 100e6, seed = 4)$file_est
  expect_lt(abs(e2 - 2), 0.03)
  expect_lt(abs(e4 - 4), 0.15)
})

test_that("a user max_length is used instead of the 99th percentile", {
  f <- withr::local_tempfile(fileext = ".bedpe")
  write_bedpe(sim_cell(cn_profile(cn = 2, chr_len = 20e6), s = 0.2, seed = 3), f)
  a <- estimate.ploidy(f, sim_bins(chr_len = 20e6), min_length = 50, max_length = NULL, tag_overlap = 10)
  b <- estimate.ploidy(f, sim_bins(chr_len = 20e6), min_length = 50, max_length = 300, tag_overlap = 10)
  expect_false(isTRUE(all.equal(a$Bin.Coverage, b$Bin.Coverage)))
  expect_lt(max(b$Avg.Length, na.rm = TRUE), 300)
})
