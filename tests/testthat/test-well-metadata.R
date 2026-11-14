# read_well_metadata(), well_exposure(), add_well_metadata() on small synthetic metrics tables (TODO Q.D2, Q.D3)

ids6 <- sprintf('SYN-A-R%02d-C%02d', c(1, 1, 2, 2, 3, 3), c(4, 5, 4, 5, 4, 5))

# alignment metrics as DLP+ writes them (fractions in percent_duplicate_reads), split over two files, one gzipped
write_alignment <- function(dir, pct = FALSE){
  a <- data.frame(cell_id = ids6, row = c(1L, 1L, 2L, 2L, 3L, NA), column = c(4L, 5L, 4L, 5L, 4L, NA),
                  total_reads = c(2e6, 1e6, 4e5, 0, 3e6, 1e6), percent_duplicate_reads = c(0.2, 0.1, 0.5, NA, 0.25, 0.3),
                  total_duplicate_reads = c(4e5, 1e5, 2e5, 0, 7.5e5, 3e5),
                  estimated_library_size = c(4e6, 1e5, 1e6, 0, NA, 2e6), sample_type = 'cell',
                  index_i7 = 'ACGT', unknown_col = 'x', stringsAsFactors = FALSE)
  if(pct) a$percent_duplicate_reads <- 100 * a$percent_duplicate_reads
  f1 <- file.path(dir, 'a1_alignment_metrics.csv.gz'); f2 <- file.path(dir, 'a2_alignment_metrics.csv')
  data.table::fwrite(a[1:3, ], f1); data.table::fwrite(a[4:6, ], f2)
  c(f1, f2)
}
write_hmmcopy <- function(dir){
  h <- data.frame(cell_id = c(ids6[c(2, 1, 3, 4)], 'SYN-A-R09-C09'), quality = c(0.9, 0.95, 0.2, NA, 0.5),
                  is_s_phase = c('False', 'True', 'true', '', 'False'), total_reads = c(9, 9, 9, 9, 5e5),
                  mad_hmmcopy = 1, stringsAsFactors = FALSE)
  f <- file.path(dir, 'hmmcopy_metrics.csv.gz')
  data.table::fwrite(h, f)
  f
}

test_that('read_well_metadata reads alignment and hmmcopy metrics (.csv and .csv.gz, several files)', {
  dir <- withr::local_tempdir()
  fa <- write_alignment(dir); fh <- write_hmmcopy(dir)
  wm <- read_well_metadata(fa, fh)
  expect_s3_class(wm, 'data.frame')
  expect_identical(names(wm), c('cell_id', 'well_row', 'well_column', 'well_total_reads', 'well_duplicate_fraction',
                                'well_library_size', 'well_quality', 'well_dlp_s_phase', 'well_sample_type'))
  expect_identical(wm$cell_id, c(ids6, 'SYN-A-R09-C09'))           # alignment cells first, then hmmcopy-only cells
  # positions from the metrics, NA in the metrics filled from the cell ID
  expect_identical(wm$well_row, c(1L, 1L, 2L, 2L, 3L, 3L, 9L))
  expect_identical(wm$well_column, c(4L, 5L, 4L, 5L, 4L, 5L, 9L))
  # alignment values win over hmmcopy ones; hmmcopy fills cells the alignment metrics lack
  expect_equal(wm$well_total_reads, c(2e6, 1e6, 4e5, 0, 3e6, 1e6, 5e5))
  # percent_duplicate_reads as is (fractions); its NA filled from total_duplicate_reads / total_reads (0/0 -> NA)
  expect_equal(wm$well_duplicate_fraction, c(0.2, 0.1, 0.5, NA, 0.25, 0.3, NA))
  expect_equal(wm$well_library_size, c(4e6, 1e5, 1e6, 0, NA, 2e6, NA))
  expect_equal(wm$well_quality, c(0.95, 0.9, 0.2, NA, NA, NA, 0.5))
  expect_identical(wm$well_dlp_s_phase, c(TRUE, FALSE, TRUE, NA, NA, NA, FALSE))
  expect_identical(wm$well_sample_type, c(rep('cell', 6), NA))
  expect_false(any(c('index_i7', 'unknown_col', 'mad_hmmcopy') %in% names(wm)))
})

test_that('read_well_metadata: percent values, total_duplicate_reads fallback, cell_ids, positions from IDs, errors', {
  dir <- withr::local_tempdir()
  fa <- write_alignment(dir, pct = TRUE)
  wm <- read_well_metadata(fa)
  expect_equal(wm$well_duplicate_fraction, c(0.2, 0.1, 0.5, NA, 0.25, 0.3))   # a file with values > 1 is percent
  expect_false(any(c('well_quality', 'well_dlp_s_phase') %in% names(wm)))
  # without percent_duplicate_reads: total_duplicate_reads / total_reads
  b <- data.frame(cell_id = c('X-R01-C01', 'X-R01-C02'), total_reads = c(1000, 0), total_duplicate_reads = c(250, 0))
  fb <- file.path(dir, 'b.csv'); data.table::fwrite(b, fb)
  wb <- read_well_metadata(fb)
  expect_equal(wb$well_duplicate_fraction, c(0.25, NA))
  expect_identical(wb$well_row, c(1L, 1L)); expect_identical(wb$well_column, c(1L, 2L))   # from the cell IDs
  expect_false('well_library_size' %in% names(wb))
  # cell_ids restricts and orders; a missing cell gets NA values and its position from the ID
  w2 <- read_well_metadata(fa, cell_ids = c(ids6[3], 'NEW-R07-C11', ids6[1]))
  expect_identical(w2$cell_id, c(ids6[3], 'NEW-R07-C11', ids6[1]))
  expect_identical(w2$well_row, c(2L, 7L, 1L)); expect_identical(w2$well_column, c(4L, 11L, 4L))
  expect_true(all(is.na(w2[2, c('well_total_reads', 'well_duplicate_fraction', 'well_library_size')])))
  # repeated cell_ids would give repeated rows that add_well_metadata() rejects later: stop here (review F4)
  expect_error(read_well_metadata(fa, cell_ids = c(ids6[1], ids6[2], ids6[1])), 'cell_ids must be unique.*R01-C04')
  expect_error(read_well_metadata(cell_ids = c('a', 'a')), 'cell_ids must be unique')
  # positions only
  w3 <- read_well_metadata(cell_ids = c('a-R02-C03', 'no_position'))
  expect_identical(names(w3), c('cell_id', 'well_row', 'well_column'))
  expect_identical(w3$well_row, c(2L, NA))
  # repeated cells: the first row is used, with a warning
  expect_warning(w4 <- read_well_metadata(c(fa[1], fa[1])), 'repeated cell_id')
  expect_identical(w4$cell_id, ids6[1:3])
  # errors
  expect_error(read_well_metadata(file.path(dir, 'none.csv.gz')), 'alignment_metrics file\\(s\\) not found')
  expect_error(read_well_metadata(hmmcopy_metrics = file.path(dir, 'none.csv')), 'hmmcopy_metrics file\\(s\\) not found')
  expect_error(read_well_metadata(), 'give alignment_metrics')
  fn <- file.path(dir, 'noid.csv'); data.table::fwrite(data.frame(cell = 'a', total_reads = 1), fn)
  expect_error(read_well_metadata(fn), 'no cell_id column')
})

test_that('read_well_metadata decides percent or fraction per file, not per value or over all files (deviation 1)', {
  dir <- withr::local_tempdir()
  # a percent file with one value <= 1 (0.8 % must become 0.008, not 0.8), read together with a fraction file (whose
  # values must not be divided by 100 because the other file is in percent)
  fp <- file.path(dir, 'pct.csv'); ff <- file.path(dir, 'frac.csv.gz')
  data.table::fwrite(data.frame(cell_id = c('P-R01-C01', 'P-R01-C02'), percent_duplicate_reads = c(20, 0.8)), fp)
  data.table::fwrite(data.frame(cell_id = c('F-R02-C01', 'F-R02-C02'), percent_duplicate_reads = c(0.3, 0.5)), ff)
  wm <- read_well_metadata(c(fp, ff))
  expect_identical(wm$cell_id, c('P-R01-C01', 'P-R01-C02', 'F-R02-C01', 'F-R02-C02'))
  expect_equal(wm$well_duplicate_fraction, c(0.2, 0.008, 0.3, 0.5))
  expect_equal(read_well_metadata(c(ff, fp))$well_duplicate_fraction, c(0.3, 0.5, 0.2, 0.008))   # order of files
})

test_that('well_exposure gives read pairs M and the sequenced library share s (p4_twins.R L214-215)', {
  wm <- data.frame(cell_id = c('a', 'b', 'c', 'd', 'e', 'f', 'g', 'h'), well_total_reads = c(2e6, 1e6, 4e5, NA, 3e6, 1e6, 0, 1e6),
                   well_duplicate_fraction = c(0.2, 0.1, 0.5, 0.1, NA, 0.3, 0, 0.1),
                   well_library_size = c(4e6, 1e5, 1e6, 1e6, 1e6, 0, 0, -5))
  ex <- well_exposure(wm)
  expect_identical(names(ex), c('cell_id', 'M', 's'))
  expect_equal(ex$M, c(1e6, 5e5, 2e5, NA, 1.5e6, 5e5, 0, 5e5))
  # a: 1e6 * 0.8 / 4e6 = 0.2; b: capped at 1; c: 2e5 * 0.5 / 1e6 = 0.1; d, e: input NA; f: library size 0 with M > 0
  # gives 1 as in the prototype (review F2); g: 0 / 0 -> NA; h: negative library size -> NA
  expect_equal(ex$s, c(0.2, 1, 0.1, NA, NA, 1, NA, NA))
  # the prototype's fill (L215): the median of the finite s, here median(0.2, 1, 0.1, 1) = 0.6
  exm <- well_exposure(wm, fill = 'median')
  expect_equal(exm$s, c(0.2, 1, 0.1, 0.6, 0.6, 1, 0.6, 0.6))
  expect_equal(exm$M, ex$M)                                                    # M is never filled
  expect_error(well_exposure(wm, fill = 'mean'), 'arg')
  # columns missing entirely -> NA
  ex2 <- well_exposure(data.frame(cell_id = 'a', well_total_reads = 10))
  expect_equal(ex2$M, 5); expect_true(is.na(ex2$s))
  expect_true(is.na(well_exposure(data.frame(cell_id = 'a', well_total_reads = 10), fill = 'median')$s))   # nothing to fill from
  expect_error(well_exposure(data.frame(id = 'a')), 'cell_id')
})

test_that('add_well_metadata joins by cell ID, replaces same-named columns and leaves absent cells NA', {
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = matrix(1, 3, 3, dimnames = list(NULL, c('c1', 'c2', 'c3')))))
  sce$well_quality <- c(9, 9, 9)
  sce$keep <- 1:3
  wm <- data.frame(cell_id = c('c3', 'c1', 'other'), well_row = c(3L, 1L, 5L), well_quality = c(0.3, 0.1, 0.5),
                   well_sample_type = c('cell', 'gDNA', 'cell'), stringsAsFactors = FALSE)
  expect_message(out <- add_well_metadata(sce, wm), 'replacing colData column\\(s\\) well_quality')
  expect_identical(colnames(out), c('c1', 'c2', 'c3'))
  expect_identical(out$well_row, c(1L, NA, 3L))
  expect_equal(out$well_quality, c(0.1, NA, 0.3))
  expect_identical(out$well_sample_type, c('gDNA', NA, 'cell'))
  expect_identical(out$keep, 1:3)
  expect_false('cell_id' %in% names(SummarizedExperiment::colData(out)))
  # a data.table works too; read_well_metadata output joins directly
  expect_silent(add_well_metadata(sce, data.table::data.table(cell_id = 'c2', well_total_reads = 5)))
  expect_warning(add_well_metadata(sce, data.frame(cell_id = 'zz', x = 1)), 'no cell ID')
  expect_error(add_well_metadata(sce, data.frame(cell_id = c('c1', 'c1'), x = 1:2)), 'unique')
  expect_error(add_well_metadata(sce, list(cell_id = 'c1')), 'data.frame')
})
