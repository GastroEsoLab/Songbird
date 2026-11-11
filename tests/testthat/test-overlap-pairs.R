# All-pairs overlap counting and its expectation (R/overlapPairs.R)

frag_dt <- function(chr, start, length) {
  f <- data.table::data.table(Chr = chr, Start = as.integer(start), Length = as.integer(length))
  data.table::setorder(f, Chr, Start)
  f
}

test_that("count_fragment_pairs counts each covering fragment once, outside the near-start exclusion", {
  # A [1000, 1300) and C [1005, 1205) both cover B's start (1100); C starts 5 bp after A, inside nse, so the
  # pair A-C is not counted; D [2000, 2100) overlaps nothing
  f <- frag_dt("chr1", c(1000, 1100, 1005, 2000), c(300, 300, 200, 100))
  out <- count_fragment_pairs(f, bin_size = 500000, nse = 10L)
  expect_equal(out$N, 4L)
  expect_equal(out$C, 2L)
  expect_equal(out$S, (300 - 11) * 2 + (200 - 11) + (100 - 11))

  # offset 10 = nse is excluded, offset 11 is counted
  g <- frag_dt("chr1", c(1000, 1010, 1011), c(300, 300, 300))
  expect_equal(count_fragment_pairs(g, 500000, 10L)$C, 1L)

  # counted per chromosome and per bin
  h <- rbind(f, frag_dt("chr2", c(1000, 1100), c(300, 300)), frag_dt("chr1", 600000 + c(0, 50), c(300, 300)))
  out <- count_fragment_pairs(h, 500000, 10L)
  expect_equal(out[Chr == "chr2"]$C, 1L)
  expect_equal(out[Chr == "chr1" & bin == 2]$C, 1L)
  expect_equal(nrow(count_fragment_pairs(h[0], 500000, 10L)), 0L)
})

test_that("the start pool adds cells per 50 bp tile, and expected_pairs leaves the cell itself out", {
  a <- frag_dt("chr1", c(1000, 1010, 1060, 1120), 100)
  b <- frag_dt("chr1", c(1055, 1130), 100)
  pool <- new_start_pool()
  pool_add(pool, start_tile_counts(a))
  pool_add(pool, start_tile_counts(b))
  p <- get("chr1", envir = pool)
  expect_equal(p[21:23], c(2L, 2L, 2L))
  expect_equal(sum(p), 6L)

  # with only its own starts in the pool, a cell has no density from other cells: E is NA
  own <- new_start_pool()
  pool_add(own, start_tile_counts(a))
  e <- expected_pairs(a, own, bin_size = 500000)
  expect_true(all(is.na(e$E_panel)))
  expect_true(all(is.na(e$E_mask)))
})

run_cells <- function(cells, bin_size = 500000) {
  pool <- new_start_pool()
  for (f in cells) pool_add(pool, start_tile_counts(f))
  data.table::rbindlist(lapply(seq_along(cells), function(i) {
    m <- merge(count_fragment_pairs(cells[[i]], bin_size), expected_pairs(cells[[i]], pool, bin_size),
               by = c("Chr", "bin"))
    data.table::data.table(cell = i, C = sum(m$C), E_panel = sum(m$E_panel), E_mask = sum(m$E_mask))
  }))
}

test_that("uniform synthetic cells give r = (k - 1)/k with both expectations", {
  cells <- c(lapply(1:8, function(i) sim_overlap_fragments(2, seed = i)),
             lapply(1:8, function(i) sim_overlap_fragments(4, seed = 100 + i)))
  r <- run_cells(cells)
  r[, k := rep(c(2, 4), each = 8)]
  agg <- r[, .(panel = sum(C) / sum(E_panel), mask = sum(C) / sum(E_mask)), by = k]
  expect_lt(abs(agg[k == 2]$panel - 1 / 2), 0.01)
  expect_lt(abs(agg[k == 4]$panel - 3 / 4), 0.01)
  expect_lt(abs(agg[k == 2]$mask - 1 / 2), 0.01)
  expect_lt(abs(agg[k == 4]$mask - 3 / 4), 0.01)
})

test_that("with an uneven start density inside bins the panel stays unbiased and the mask does not", {
  # 25 kb blocks alternate between full and quarter capture, the same in every cell
  blocks <- function(pos) ifelse((pos %/% 25000) %% 2 == 0, 1, 0.25)
  cells <- lapply(1:12, function(i) sim_overlap_fragments(2, seed = 200 + i, weight = blocks))
  r <- run_cells(cells)
  expect_lt(abs(sum(r$C) / sum(r$E_panel) - 1 / 2), 0.015)
  expect_gt(sum(r$C) / sum(r$E_mask), 0.56)
})

test_that("estimate.ploidy attaches pair counts, and add_overlap_expectations adds the expected counts", {
  dir <- withr::local_tempdir()
  files <- file.path(dir, paste0("cell", 1:3, ".bam.bedpe"))
  for (i in 1:3) write_bedpe(sim_cell(cn_profile(cn = 2, chr_len = 5e6), s = 0.8, seed = 300 + i), files[i], seed = i)
  bins <- sim_bins(chr_len = 5e6)
  res <- lapply(files, function(f) estimate.ploidy(f, bins, 50, NULL, 10, 0, overlap_nse = 10L))
  expect_true(all(vapply(res, function(x) !is.null(attr(x, "overlap")$pairs), logical(1))))
  # without overlap_nse nothing is attached and est_ploidy is unchanged
  plain <- estimate.ploidy(files[1], bins, 50, NULL, 10, 0)
  expect_null(attr(plain, "overlap"))
  expect_equal(plain$est_ploidy[1], res[[1]]$est_ploidy[1])

  pool <- new_start_pool()
  for (x in res) pool_add(pool, attr(x, "overlap")$tiles)
  out <- add_overlap_expectations(res, files, pool, 500000, 10, 0, 10L, n_cpu = 1)
  cols <- c("overlap_N", "overlap_C", "overlap_E_panel", "overlap_E_mask")
  expect_true(all(vapply(out, function(x) all(cols %in% names(x)), logical(1))))
  r <- sum(sapply(out, function(x) sum(x$overlap_C))) / sum(sapply(out, function(x) sum(x$overlap_E_panel, na.rm = TRUE)))
  expect_lt(abs(r - 0.5), 0.02)
})

test_that("summarise_overlap pools C and E over the autosomal bins of the bin set", {
  C <- matrix(c(50, 30, 999, 10, 40), 5, 1)
  E <- matrix(c(100, 60, 1, NA, 1), 5, 1)
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(overlap_C = C, overlap_E_panel = E, overlap_E_mask = E * 2))
  SummarizedExperiment::rowData(sce)$chr <- c("1", "2", "X", "3", "4")
  SummarizedExperiment::rowData(sce)$overlap_bin_set <- c(TRUE, TRUE, TRUE, TRUE, FALSE)
  out <- summarise_overlap(sce, "panel")
  expect_equal(out$overlap_r_panel, 80 / 160)
  expect_equal(out$overlap_r_mask, 80 / 320)
  expect_equal(out$overlap_ploidy, 2)
  expect_equal(summarise_overlap(sce, "mask")$overlap_ploidy, 1 / (1 - 0.25))
})
