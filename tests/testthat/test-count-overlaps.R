# count.overlaps(): per-fragment counts and densities in the over and upstream windows

test_that("window densities are normalised by the window widths (TODO 0.3c)", {
  ref <- mk_bed("chr1", 10000, 10300)
  # a 100 bp target starting at every position of the over window [Start - 50, Start - 1] ...
  over <- mk_bed("chr1", 9950:9999, 9950:9999 + 100)
  # ... and at every position of the upstream window [Start - 2 max, Start - max]
  up <- mk_bed("chr1", 9000:9500, 9000:9500 + 100)
  out <- count.overlaps(rbind(ref, over, up), min.size = 50, max.size = 500)
  r <- out[1, ]
  expect_equal(r$Count.Over, 50)
  expect_equal(r$Count.Upstream, 501)
  # one target start per position in both windows = density 1 per bp
  expect_equal(r$Norm.Count.Over, 1)
  expect_equal(r$Norm.Count.Upstream, 1)
})

test_that("targets outside the length range are not counted", {
  ref <- mk_bed("chr1", 10000, 10300)
  short <- mk_bed("chr1", 9980, 10020)          # 40 bp: shorter than min.size
  long  <- mk_bed("chr1", 9990, 10600)          # 610 bp: longer than max.size
  out <- count.overlaps(rbind(ref, short, long), min.size = 50, max.size = 500)
  expect_equal(out$Count.Over[1], 0)
})
