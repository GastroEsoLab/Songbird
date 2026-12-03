# process.batch(): argument passing and bam/bedpe pairing (process.cell and create_sce are mocked)

mock_cell_and_sce <- function(env = parent.frame()) {
  local_mocked_bindings(.process.cell = function(...) list(...), create_sce = function(res) res,
                        add_overlap_expectations = function(res, ...) res,
                        summarise_overlap = function(sbird_sce, ...) sbird_sce,
                        mask_overlap_hotspots = function(sbird_sce, ...) sbird_sce, .env = env)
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

test_that("process.batch records its settings in metadata()$songbird and joins well metadata (TODO Q.D3)", {
  # create_sce builds a small SingleCellExperiment named after the bedpe files, so the provenance can be attached
  local_mocked_bindings(.process.cell = function(...) list(...),
                        create_sce = function(res) {
                          ids <- sub("\\.bam\\.bedpe\\.gz$", "", basename(vapply(res, function(x) x$bedpe, "")))
                          SingleCellExperiment::SingleCellExperiment(
                            assays = list(counts = matrix(1, 2, length(ids), dimnames = list(NULL, ids))))
                        },
                        add_overlap_expectations = function(res, ...) res,
                        summarise_overlap = function(sbird_sce, ...) sbird_sce,
                        mask_overlap_hotspots = function(sbird_sce, ...) sbird_sce)
  b <- c("d1/x-R01-C01.bam.bedpe.gz", "d2/x-R01-C02.bam.bedpe.gz", "d1/x-R02-C01.bam.bedpe.gz")
  sce <- process.batch(bedpes = b, n_cpu = 1, dup_window = 2, near_start_exclusion = 12, expectation = "mask")
  md <- S4Vectors::metadata(sce)$songbird
  expect_identical(md$version, as.character(utils::packageVersion("Songbird")))
  expect_identical(md$version, songbird_version())
  expect_match(md$date, "^[0-9]{4}-[0-9]{2}-[0-9]{2} ")
  expect_identical(md$genome, "hg38")
  expect_equal(md$bin.size, 5e5)
  expect_equal(md$min_length, 50)
  expect_true("max_length" %in% names(md))      # recorded as passed: NULL = per-cell 99th percentile
  expect_null(md$max_length)
  expect_equal(md$tag_overlap, 10)
  expect_equal(md$dup_window, 2)
  expect_true(md$overlap)
  expect_equal(md$near_start_exclusion, 12)
  expect_identical(md$expectation, "mask")
  expect_equal(md$n_bedpe, 3)
  expect_identical(md$bedpe_dirs, c("d1", "d2"))
  expect_equal(md$n_bam, 0)
  expect_false(any(grepl("^well_", names(SummarizedExperiment::colData(sce)))))
  # max_length as passed; overlap = FALSE recorded; well metadata joined by cell ID (absent cells NA)
  wm <- data.frame(cell_id = c("x-R02-C01", "x-R01-C01", "y-R09-C09"), well_row = c(2L, 1L, 9L),
                   well_total_reads = c(4e5, 2e6, 1))
  sce <- process.batch(bedpes = b, n_cpu = 1, max_length = 800, overlap = FALSE, well_metadata = wm)
  md <- S4Vectors::metadata(sce)$songbird
  expect_equal(md$max_length, 800)
  expect_false(md$overlap)
  expect_identical(sce$well_row, c(1L, NA, 2L))
  expect_equal(sce$well_total_reads, c(2e6, NA, 4e5))
  # an unusable well_metadata stops before any cell is processed
  local_mocked_bindings(.process.cell = function(...) stop("should not run"))
  expect_error(process.batch(bedpes = b, n_cpu = 1, well_metadata = data.frame(id = 1)), "cell_id")
})

test_that("the provenance lists the run's cells, so runs combined with cbind() can be told apart (review F5)", {
  local_mocked_bindings(.process.cell = function(...) list(...),
                        create_sce = function(res) {
                          ids <- sub("\\.bam\\.bedpe\\.gz$", "", basename(vapply(res, function(x) x$bedpe, "")))
                          SingleCellExperiment::SingleCellExperiment(
                            assays = list(counts = matrix(1, 2, length(ids), dimnames = list(NULL, ids))))
                        },
                        add_overlap_expectations = function(res, ...) res,
                        summarise_overlap = function(sbird_sce, ...) sbird_sce,
                        mask_overlap_hotspots = function(sbird_sce, ...) sbird_sce)
  s1 <- process.batch(bedpes = c("d1/x-R01-C01.bam.bedpe.gz", "d1/x-R01-C02.bam.bedpe.gz"), n_cpu = 1)
  s2 <- process.batch(bedpes = "d2/y-R03-C03.bam.bedpe.gz", n_cpu = 1, dup_window = 3)
  expect_identical(S4Vectors::metadata(s1)$songbird$cells, c("x-R01-C01", "x-R01-C02"))
  expect_identical(S4Vectors::metadata(s2)$songbird$cells, "y-R03-C03")
  both <- SummarizedExperiment::cbind(s1, s2)   # base cbind finds the method only once the packages are attached
  md <- S4Vectors::metadata(both)
  runs <- unname(md[names(md) == "songbird"])                 # the documented way to get every run
  expect_length(runs, 2L)
  expect_identical(lapply(runs, `[[`, "cells"), list(c("x-R01-C01", "x-R01-C02"), "y-R03-C03"))
  expect_equal(vapply(runs, `[[`, 0, "dup_window"), c(0, 3))
  expect_identical(unlist(lapply(runs, `[[`, "cells")), colnames(both))
  expect_identical(md$songbird$dup_window, 0)                 # `$` gives the first run only, as documented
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

test_that("the hotspot mask runs only for hg38 500-kb overlap runs with mask_hotspots = TRUE (1.16.0)", {
  calls <- 0L
  local_mocked_bindings(.process.cell = function(...) list(...),
                        create_sce = function(res) SingleCellExperiment::SingleCellExperiment(assays = list(counts = matrix(1, 2, length(res)))),
                        add_overlap_expectations = function(res, ...) res,
                        summarise_overlap = function(sbird_sce, ...) sbird_sce,
                        mask_overlap_hotspots = function(sbird_sce, ...) {
                          calls <<- calls + 1L
                          S4Vectors::metadata(sbird_sce)$overlap_hotspots <- list(listed = 1L, removed = 1L, masked = TRUE)
                          sbird_sce
                        })
  s <- process.batch(bedpes = "d/a.bedpe.gz", n_cpu = 1)
  expect_equal(calls, 1L)
  expect_true(S4Vectors::metadata(s)$songbird$mask_hotspots)
  s <- process.batch(bedpes = "d/a.bedpe.gz", n_cpu = 1, mask_hotspots = FALSE)
  expect_equal(calls, 1L)
  expect_false(S4Vectors::metadata(s)$songbird$mask_hotspots)
  process.batch(bedpes = "d/a.bedpe.gz", n_cpu = 1, genome = "hg19")
  process.batch(bedpes = "d/a.bedpe.gz", n_cpu = 1, bin.size = 1e6)
  process.batch(bedpes = "d/a.bedpe.gz", n_cpu = 1, overlap = FALSE)
  expect_equal(calls, 1L)
  expect_error(process.batch(bedpes = "d/a.bedpe.gz", n_cpu = 1, mask_hotspots = NA), "TRUE or FALSE")
})

test_that("segment_by_arm and exclude_acro_p reach process.cell and annotate the arms (1.17.0)", {
  local_mocked_bindings(.process.cell = function(...) list(...),
                        create_sce = function(res) {
                          sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = matrix(1, 2, length(res))))
                          SummarizedExperiment::rowData(sce)$chr <- c("21", "21")
                          SummarizedExperiment::rowData(sce)$start <- c(5e6 + 1, 40e6 + 1)
                          SummarizedExperiment::rowData(sce)$end <- c(5.5e6, 40.5e6)
                          S4Vectors::metadata(sce)$cells <- res
                          sce
                        },
                        add_overlap_expectations = function(res, ...) res,
                        summarise_overlap = function(sbird_sce, ...) sbird_sce,
                        mask_overlap_hotspots = function(sbird_sce, ...) sbird_sce)
  # default (user's decision for 1.17.0): short arms excluded (P2), no per-arm segmentation (P3 off)
  s <- process.batch(bedpes = "d/a.bedpe.gz", n_cpu = 1)
  cell <- S4Vectors::metadata(s)$cells[[1]]
  expect_false(cell$segment_by_arm); expect_true(cell$exclude_acro_p)
  expect_equal(SummarizedExperiment::rowData(s)$arm_unit, c("21", "21"))
  expect_equal(SummarizedExperiment::rowData(s)$arm_excluded, c(TRUE, FALSE))
  expect_false(S4Vectors::metadata(s)$songbird$segment_by_arm)
  expect_true(S4Vectors::metadata(s)$songbird$exclude_acro_p)
  s <- process.batch(bedpes = "d/a.bedpe.gz", n_cpu = 1, segment_by_arm = TRUE)
  cell <- S4Vectors::metadata(s)$cells[[1]]
  expect_true(cell$segment_by_arm); expect_true(cell$exclude_acro_p)
  expect_equal(SummarizedExperiment::rowData(s)$arm_unit, c("21p", "21q"))
  expect_equal(SummarizedExperiment::rowData(s)$arm_excluded, c(TRUE, FALSE))
  expect_true(S4Vectors::metadata(s)$songbird$segment_by_arm)
  s <- process.batch(bedpes = "d/a.bedpe.gz", n_cpu = 1, segment_by_arm = FALSE, exclude_acro_p = FALSE)
  cell <- S4Vectors::metadata(s)$cells[[1]]
  expect_false(cell$segment_by_arm); expect_false(cell$exclude_acro_p)
  expect_null(SummarizedExperiment::rowData(s)$arm_unit)
  expect_error(process.batch(bedpes = "d/a.bedpe.gz", n_cpu = 1, segment_by_arm = NA), "TRUE or FALSE")
})
