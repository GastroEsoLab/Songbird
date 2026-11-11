# filter.bed(): removal of fragments that share a start or an end (artefactual duplicates)

test_that("all rows are kept when there are no duplicates (TODO 0.1)", {
  b <- mk_bed("chr1", c(100, 500, 900), c(300, 700, 1100))
  expect_equal(nrow(filter.bed(data.table::copy(b), tol = 0)), 3L)
})

test_that("one fragment of a pair sharing a start is removed", {
  b <- mk_bed("chr1", c(100, 100, 900), c(300, 350, 1100))
  out <- filter.bed(data.table::copy(b), tol = 0)
  expect_equal(nrow(out), 2L)
  expect_equal(sum(out$Start == 100), 1L)
})

test_that("one fragment of a pair sharing an end is removed", {
  b <- mk_bed("chr1", c(100, 150, 900), c(300, 300, 1100))
  out <- filter.bed(data.table::copy(b), tol = 0)
  expect_equal(nrow(out), 2L)
  expect_equal(sum(out$End == 300), 1L)
})

test_that("positions are not compared across chromosomes (TODO 0.3)", {
  b <- mk_bed(c("chr1", "chr2"), c(1000, 1000), c(1200, 1300))
  expect_equal(nrow(filter.bed(data.table::copy(b), tol = 0)), 2L)
  b <- mk_bed(c("chr1", "chr2"), c(800, 1000), c(1300, 1300))
  expect_equal(nrow(filter.bed(data.table::copy(b), tol = 0)), 2L)
})

test_that("shared ends are found when other fragments start in between (TODO 0.2)", {
  # 100-500 and 400-500 share the end; 200-260 and 300-350 start between them
  b <- mk_bed("chr1", c(100, 200, 300, 400), c(500, 260, 350, 500))
  out <- filter.bed(data.table::copy(b), tol = 0)
  expect_equal(nrow(out), 3L)
  expect_equal(sum(out$End == 500), 1L)
})

test_that("fragments of opposite orientation sharing a site are kept (TODO 0.2)", {
  b <- mk_bed("chr1", c(100, 150, 900, 900), c(300, 300, 1100, 1200), strand = c("+/-", "-/+", "+/-", "-/+"))
  expect_equal(nrow(filter.bed(data.table::copy(b), tol = 0)), 4L)
})

test_that("groups of more than two fragments sharing a site keep one", {
  b <- mk_bed("chr1", c(100, 100, 100, 100), c(300, 320, 340, 360))
  expect_equal(nrow(filter.bed(data.table::copy(b), tol = 0)), 1L)
})

test_that("tol treats nearby positions as shared", {
  b <- mk_bed("chr1", c(100, 102, 900), c(300, 400, 1100))
  expect_equal(nrow(filter.bed(data.table::copy(b), tol = 0)), 3L)
  expect_equal(nrow(filter.bed(data.table::copy(b), tol = 2)), 2L)
})

test_that("an empty table is returned unchanged", {
  b <- mk_bed(character(0), integer(0), integer(0), character(0))
  expect_equal(nrow(filter.bed(data.table::copy(b), tol = 0)), 0L)
})
