# process.batch(): argument passing and bam/bedpe pairing (process.cell and create_sce are mocked)

mock_cell_and_sce <- function(env = parent.frame()) {
  local_mocked_bindings(process.cell = function(...) list(...), create_sce = function(res) res,
                        add_overlap_expectations = function(res, ...) res,
                        summarise_overlap = function(sbird_sce, ...) sbird_sce, .env = env)
}

test_that("overlap counting is requested from process.cell only with bedpes and overlap = TRUE", {
  mock_cell_and_sce()
  res <- process.batch(bams = "d/a.bam", bedpes = "d/a.bam.bedpe.gz", n_cpu = 1)
  expect_equal(res[[1]]$overlap_nse, 10)
  res <- process.batch(bams = "d/a.bam", bedpes = "d/a.bam.bedpe.gz", n_cpu = 1, overlap = FALSE)
  expect_null(res[[1]]$overlap_nse)
  res <- process.batch(bams = "d/a.bam", n_cpu = 1)
  expect_null(res[[1]]$overlap_nse)
  expect_error(process.batch(bedpes = "d/a.bedpe", bin.size = 1025, n_cpu = 1), "multiple of 50")
})

test_that("cells are processed in chunks and keep their order", {
  mock_cell_and_sce()
  b <- sprintf("d/c%02d.bam", 1:7)
  res <- process.batch(bams = b, bedpes = paste0(b, ".bedpe.gz"), n_cpu = 1)
  expect_equal(vapply(res, function(x) x$bam, ""), b)
})

test_that("max_length reaches process.cell (TODO 0.4, review I1)", {
  mock_cell_and_sce()
  res <- process.batch(bams = "d/a.bam", bedpes = "d/a.bam.bedpe.gz", max_length = 800, n_cpu = 1)
  expect_equal(res[[1]]$max_length, 800)
  res <- process.batch(bedpes = "d/a.bam.bedpe.gz", n_cpu = 1)
  expect_null(res[[1]]$max_length)
})

test_that("bams and bedpes must pair up by name (TODO 0.8, review M8)", {
  mock_cell_and_sce()
  expect_error(process.batch(bams = c("d/a.bam", "d/b.bam"), bedpes = c("d/b.bam.bedpe.gz", "d/a.bam.bedpe.gz"), n_cpu = 1),
               "do not match")
  expect_error(process.batch(bams = c("d/a.bam", "d/b.bam"), bedpes = "d/a.bam.bedpe.gz", n_cpu = 1),
               "same number")
  for (suffix in c(".bam.bedpe.gz", ".bam.bedpe", ".bedpe.gz", ".bedpe")) {
    res <- process.batch(bams = c("d/a.bam", "d/b.bam"), bedpes = paste0("e/", c("a", "b"), suffix), n_cpu = 1)
    expect_length(res, 2)
  }
})
