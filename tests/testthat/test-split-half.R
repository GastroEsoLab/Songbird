# split_half (1.14.0, TODO R12): each estimate fitted on two halves of the bins of a cell. Synthetic data only
# (excess_sce() of helper-excess.R: 4 autosomes x 300 bins, about 1.4e5 fragments per diploid cell).

sh_flat <- function(k) rep(k, 1200)
sh_aneu <- c(rep(2, 300), rep(3, 300), rep(4, 150), rep(2, 150), rep(2, 300))
# the synthetic cells are small: lower the fragment limits of the two fits (the function halves the defaults)
sh_run <- function(sce, ...) split_half(sce, g = 0.97, excess_args = list(min_fragments = 1e4),
                                        hmm_args = list(min_fragments = 1e4, min_fragments_pooled = 5e3), ...)

test_that("split_half_rows: the usable autosomal bins of each chromosome alternate", {
  sce <- excess_sce(rep(list(sh_flat(2)), 2), seed = 51, x_copy = 1)
  h <- split_half_rows(sce)
  expect_equal(h[1:6], c(1L, 2L, 1L, 2L, 1L, 2L))
  expect_equal(h[301:302], c(1L, 2L))                         # each chromosome starts with half 1
  expect_true(all(is.na(h[1201:1300])))                       # chrX is in no half
  expect_equal(as.integer(table(h)), c(600L, 600L))
  expect_equal(split_half_rows(sce, block = 3)[1:8], c(1L, 1L, 1L, 2L, 2L, 2L, 1L, 1L))
  # bins outside the set are in no half, and the bins that are left still alternate
  SummarizedExperiment::rowData(sce)$overlap_bin_set[2] <- FALSE
  h2 <- split_half_rows(sce)
  expect_true(is.na(h2[2]))
  expect_equal(h2[c(1, 3, 4)], c(1L, 2L, 1L))
})

test_that("the halves of cells with a known copy number agree, for both estimates", {
  prof <- c(rep(list(sh_flat(2)), 10), rep(list(sh_aneu), 6))
  sce <- excess_sce(prof, A = 0.1, seed = 52)
  out <- sh_run(sce, n_cpu = 2)
  cd <- SummarizedExperiment::colData(out)
  # new estimate: each half finds the copy numbers of the cell
  truth <- c(rep(2, 10), rep(mean(sh_aneu), 6))
  expect_equal(cd$split_scale_1, truth, tolerance = 0.02)
  expect_equal(cd$split_scale_2, truth, tolerance = 0.02)
  expect_equal(cd$split_scale_diff, cd$split_scale_1 - cd$split_scale_2)
  expect_false(any(cd$qc_split_scale))
  expect_true(all(abs(cd$split_A_1 - 0.1) < 0.06) && all(abs(cd$split_A_2 - 0.1) < 0.06))
  expect_equal(cd$split_A_diff, cd$split_A_1 - cd$split_A_2)
  # old estimate: the two halves of a cell agree with each other
  expect_true(all(is.finite(cd$split_hmm_1)) && all(is.finite(cd$split_hmm_2)))
  expect_true(all(abs(cd$split_hmm_diff) < 0.3))
  expect_false(any(cd$qc_split_hmm))
  expect_equal(cd$split_F_diff, cd$split_F_1 - cd$split_F_2)
  md <- S4Vectors::metadata(out)$split_half
  expect_equal(md$bins, c(600L, 600L))
  expect_equal(md$estimates, c("excess_A", "hmm_F"))
})

test_that("each half uses its own bins only", {
  # the overlaps of half 2 are those of a cell with twice the copies; the depth is the same in the two halves
  sce <- excess_sce(rep(list(sh_flat(2)), 12), A = 0.1, seed = 53)
  hi <- excess_sce(rep(list(sh_flat(4)), 12), A = 0.1, seed = 54)
  h <- split_half_rows(sce); r2 <- which(h == 2)
  for (a in c("overlap_N", "overlap_C", "overlap_E_panel")) {
    M <- SummarizedExperiment::assay(sce, a); M[r2, 1] <- SummarizedExperiment::assay(hi, a)[r2, 1]
    SummarizedExperiment::assay(sce, a) <- M
  }
  both <- sh_run(sce, n_cpu = 2)
  # the new estimate: half 1 reads 2 copies and half 2 reads 4 (the prior of A comes from the 11 other cells)
  expect_equal(both$split_scale_1[1], 2)
  expect_equal(both$split_scale_2[1], 4)
  expect_true(both$qc_split_scale[1])
  expect_false(any(both$qc_split_scale[-1]))
  out <- sh_run(sce, estimates = "hmm_F", n_cpu = 2)
  expect_equal(out$split_hmm_1[1], 2, tolerance = 0.1)
  expect_equal(out$split_hmm_2[1], 4, tolerance = 0.1)
  expect_true(out$qc_split_hmm[1])
  expect_false(any(out$qc_split_hmm[-1]))
  expect_equal(out$split_hmm_1, both$split_hmm_1)
  # the fragments of each half, and the status of each half
  expect_equal(out$split_fragments_1[2] + out$split_fragments_2[2], sum(SummarizedExperiment::assay(sce, "overlap_N")[, 2]))
  expect_gt(out$split_fragments_2[1], 1.7 * out$split_fragments_1[1])
  expect_true(all(out$split_hmm_source_1 == "hmm") && all(out$split_F_status_1 %in% c("ok", "unreliable", "no_estimate")))
  expect_true(all(both$split_A_status_1 %in% c("ok", "at_limit", "off_prior", "ambiguous", "no_low_state")))
  # a second run with one estimate removes the columns of the first run: no stale columns of the other estimate
  again <- sh_run(both, estimates = "hmm_F", n_cpu = 2)
  expect_false(any(grepl("^split_(scale|A)_|^qc_split_scale$", names(SummarizedExperiment::colData(again)))))
  expect_equal(again$split_hmm_1, both$split_hmm_1)
  # only the columns of the estimate that was asked for
  expect_false(any(c("split_scale_1", "qc_split_scale") %in% names(SummarizedExperiment::colData(out))))
  # the limit is an argument
  expect_false(sh_run(sce, estimates = "hmm_F", max_diff = 3)$qc_split_hmm[1])
})

test_that("a cell without an estimate in a half gets NA; the object itself is not changed", {
  sce <- excess_sce(rep(list(sh_flat(2)), 10), A = 0.1, seed = 55)
  h <- split_half_rows(sce)
  N <- SummarizedExperiment::assay(sce, "overlap_N"); N[which(h == 1), 3] <- 0
  SummarizedExperiment::assay(sce, "overlap_N") <- N
  sce$marker <- seq_len(10)
  out <- sh_run(sce)
  expect_true(is.na(out$split_scale_1[3]))
  expect_true(is.finite(out$split_scale_2[3]))
  expect_true(is.na(out$split_scale_diff[3]) && is.na(out$qc_split_scale[3]))
  expect_true(is.na(out$qc_split_hmm[3]))
  # the bin set, the assays and the other columns are as before
  expect_identical(SummarizedExperiment::rowData(out)$overlap_bin_set, SummarizedExperiment::rowData(sce)$overlap_bin_set)
  expect_identical(SummarizedExperiment::assayNames(out), SummarizedExperiment::assayNames(sce))
  expect_identical(out$marker, sce$marker)
  expect_false(any(c("A_cell", "hmm_ploidy", "F_cell", "scale_ploidy") %in% names(SummarizedExperiment::colData(out))))
  # an object that has its own estimates keeps them
  full <- cell_excess_A(sce, g = 0.97, min_fragments = 1e4)
  again <- sh_run(full, estimates = "excess_A")
  expect_identical(again$A_cell, full$A_cell)
  expect_identical(again$scale_ploidy, full$scale_ploidy)
})

test_that("the default fragment limits are halved; wells with two cells; a block that follows a segment", {
  # cells with about 1.4e5 fragments: no estimate from a half with the default limits (1.5e5 for each fit)
  sce <- excess_sce(rep(list(sh_flat(2)), 8), A = 0.1, seed = 57)
  def <- split_half(sce, g = 0.97)
  expect_true(all(is.na(def$split_scale_1)) && all(is.na(def$split_hmm_1)) && all(is.na(def$split_F_1)))
  expect_true(all(def$split_hmm_source_1 != "hmm"))
  expect_true(all(is.na(def$qc_split_scale)) && all(is.na(def$qc_split_hmm)))
  # a limit between the fragments of a half (about 7e4) and of the cell: estimates from the halves
  expect_true(all(is.finite(sh_run(sce)$split_scale_1)))
  # cells_per_well as a number and as a colData column gives the same result
  sce$n_cells <- 2
  a <- sh_run(sce, estimates = "hmm_F", cells_per_well = 2); b <- sh_run(sce, estimates = "hmm_F", cells_per_well = "n_cells")
  expect_equal(a$split_hmm_1, b$split_hmm_1)
  expect_equal(a$split_F_1, b$split_F_1)
  # with a block of the size of a segment the halves have different true copy numbers: the difference is not an error
  an <- excess_sce(rep(list(sh_aneu), 8), A = 0.1, seed = 58)
  big <- sh_run(an, estimates = "excess_A", block = 150)
  expect_true(all(abs(big$split_scale_diff) > 0.3))
  expect_true(all(abs(sh_run(an, estimates = "excess_A")$split_scale_diff) < 0.05))
})

test_that("split_half: blocks, g from colData, and its checks", {
  sce <- excess_sce(rep(list(sh_aneu), 8), A = 0.1, seed = 56)
  b5 <- sh_run(sce, estimates = "excess_A", block = 5)
  expect_equal(S4Vectors::metadata(b5)$split_half$block, 5L)
  expect_false(any(b5$qc_split_scale))
  expect_error(split_half(sce), "overlap_g")
  sce$overlap_g <- 0.97
  viacol <- split_half(sce, estimates = "excess_A", excess_args = list(min_fragments = 1e4))
  expect_equal(viacol$split_scale_1, sh_run(sce, estimates = "excess_A")$split_scale_1)
  expect_error(sh_run(sce, block = 0), "block")
  expect_error(sh_run(sce, max_diff = -1), "max_diff")
  expect_error(sh_run(sce, estimates = "nope"), "arg")
  expect_error(split_half(sce, excess_args = "a"), "lists")
  expect_error(sh_run(sce, block = 2.5), "block")
  # arguments that split_half sets itself, and entries without a name or a value
  expect_error(split_half(sce, g = 0.97, hmm_args = list(F = 0)), "must not name F")
  expect_error(split_half(sce, g = 0.97, excess_args = list(g = 1)), "must not name g")
  expect_error(split_half(sce, g = 0.97, hmm_args = list(cells_per_well = 2)), "cells_per_well")
  expect_error(split_half(sce, g = 0.97, excess_args = list(1e4)), "name and a value")
  expect_error(split_half(sce, g = 0.97, hmm_args = list(n_cpu = NULL)), "name and a value")
  # g must be given for every cell when the old estimate is split
  expect_error(split_half(sce, g = c(NA, rep(0.97, 7))), "1 cell")
  expect_true(is.na(split_half(sce, g = c(NA, rep(0.97, 7)), estimates = "excess_A", excess_args = list(min_fragments = 1e4))$split_scale_1[1]))
  small <- sce[1:160, ]
  expect_error(sh_run(small), "fewer than 100")
  expect_error(sh_run(sce, block = 400), "fewer than 100")       # each chromosome goes into half 1
  SummarizedExperiment::rowData(sce)$overlap_bin_set <- NULL
  expect_error(sh_run(sce), "overlap_bin_set")
})
