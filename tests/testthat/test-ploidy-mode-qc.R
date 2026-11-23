# ploidy_mode_qc (1.13.0, TODO R11): cells whose ploidy lies between the modes of their group. Synthetic values only.

pm_sce <- function(ploidy, ...) {
  n <- length(ploidy)
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = matrix(0, 2, n)))
  colnames(sce) <- paste0("cell", seq_len(n))
  sce$hmm_ploidy <- ploidy
  extra <- list(...)
  for (v in names(extra)) SummarizedExperiment::colData(sce)[[v]] <- extra[[v]]
  sce
}
set.seed(41)
g1 <- stats::rnorm(160, 2, 0.02); g2 <- stats::rnorm(30, 4, 0.06)
between <- c(2.6, 2.9, 3.0, 3.1, 3.3, 3.4)      # cells between the modes
low <- c(1.2, 1.4)

test_that("the modes of a normal sample are found, and the cells between them are flagged", {
  x <- c(g1, g2, between, low)
  out <- ploidy_mode_qc(pm_sce(x))
  m <- S4Vectors::metadata(out)$ploidy_mode_qc$modes$all
  expect_length(m, 2)
  expect_equal(m, c(2, 4), tolerance = 0.02)
  expect_false(any(out$qc_off_mode[1:190]))
  expect_true(all(out$qc_off_mode[191:198]))
  # nearest mode and the signed relative distance to it
  expect_equal(out$ploidy_mode[191], m[1])                    # 2.6 is nearer to 2 (30%) than to 4 (35%)
  expect_equal(out$ploidy_mode[195], m[2])                    # 3.3 is nearer to 4
  expect_equal(out$ploidy_mode_dev, (x - out$ploidy_mode) / out$ploidy_mode)
  expect_lt(out$ploidy_mode_dev[197], 0)                      # 1.2 is below its mode
  # the double of the mode at 2 is the mode at 4: one expected ploidy for the G2 cells, and 8 for their double
  md <- S4Vectors::metadata(out)$ploidy_mode_qc
  expect_equal(md$expected$all, c(m, 2 * m[2]))
  expect_length(unique(out$ploidy_mode[161:190]), 1)
  expect_equal(md$mode_cells$all, c(160L, 30L))
  # a cell at the edge of the tolerance: inside is not flagged, outside is
  edge <- ploidy_mode_qc(pm_sce(c(g1, g2, m[1] * 1.11, m[1] * 1.13)))
  expect_equal(edge$qc_off_mode[191:192], c(FALSE, TRUE))
})

test_that("a subclone is a mode when it has min_share of the cells, and is flagged when it has not", {
  sub <- stats::rnorm(30, 3, 0.03)
  big <- ploidy_mode_qc(pm_sce(c(g1, g2, sub)))                          # 30 of 220 cells = 14%
  expect_length(S4Vectors::metadata(big)$ploidy_mode_qc$modes$all, 3)
  expect_false(any(big$qc_off_mode))
  small <- ploidy_mode_qc(pm_sce(c(g1, g2, sub[1:12])))                  # 12 of 202 cells = 6%
  expect_length(S4Vectors::metadata(small)$ploidy_mode_qc$modes$all, 2)
  expect_true(all(small$qc_off_mode[191:202]))
  # the share is an argument
  loose <- ploidy_mode_qc(pm_sce(c(g1, g2, sub[1:12])), min_share = 0.05)
  expect_false(any(loose$qc_off_mode))
  # min_cells also holds: 12 cells are not a mode when 15 are needed
  strict <- ploidy_mode_qc(pm_sce(c(g1, g2, sub[1:12])), min_share = 0.05, min_cells = 15)
  expect_true(all(strict$qc_off_mode[191:202]))
})

test_that("twice a mode is an expected ploidy: few G2 cells are not flagged, cells between are (doubled)", {
  # 8 G2 cells among 168 cells (5%) are not a mode; 12 cells near 3 copies (7%) are not a mode either
  x <- c(g1, g2[1:8], seq(2.85, 3.15, length.out = 12))
  out <- ploidy_mode_qc(pm_sce(x))
  md <- S4Vectors::metadata(out)$ploidy_mode_qc
  expect_equal(md$modes$all, 2, tolerance = 0.02)
  expect_equal(md$expected$all, c(2, 4), tolerance = 0.02)
  expect_false(any(out$qc_off_mode[161:168]))                 # G2 cells
  expect_true(all(out$qc_off_mode[169:180]))                  # cells near 3 copies
  expect_equal(out$ploidy_mode[161], md$expected$all[2])
  # without the doubling the G2 cells are flagged too
  plain <- ploidy_mode_qc(pm_sce(x), doubled = FALSE)
  expect_true(all(plain$qc_off_mode[161:180]))
  expect_equal(S4Vectors::metadata(plain)$ploidy_mode_qc$expected$all, S4Vectors::metadata(plain)$ploidy_mode_qc$modes$all)
  # a threshold low enough for the G2 cells makes a mode of the cells near 3 copies: why the doubling is the default
  low <- ploidy_mode_qc(pm_sce(x), doubled = FALSE, min_share = 0.04, min_cells = 5)
  expect_false(any(low$qc_off_mode[169:180]))
  expect_error(ploidy_mode_qc(pm_sce(x), doubled = NA), "doubled")
})

test_that("groups have their own modes", {
  # sample a: modes 2 and 4; sample b: one mode at 3. A cell at 3 is between the modes in a and on the mode in b
  x <- c(g1, g2, 3.0, stats::rnorm(40, 3, 0.03), 2.0)
  grp <- c(rep("a", 191), rep("b", 41))
  out <- ploidy_mode_qc(pm_sce(x, sample = grp), group = "sample")
  md <- S4Vectors::metadata(out)$ploidy_mode_qc$modes
  expect_equal(md$a, c(2, 4), tolerance = 0.02)
  expect_equal(md$b, 3, tolerance = 0.02)
  expect_true(out$qc_off_mode[191])
  expect_false(any(out$qc_off_mode[192:231]))
  expect_true(out$qc_off_mode[232])                           # 2.0 in the sample whose mode is 3
  # with one group for both samples the cell at 3 is hidden by the mode of sample b
  one <- ploidy_mode_qc(pm_sce(x))
  expect_false(one$qc_off_mode[191])
})

test_that("cells without a ploidy, small groups and ploidy_source", {
  x <- c(g1, g2, 3, NA, Inf, 0)
  out <- ploidy_mode_qc(pm_sce(x))
  expect_true(out$qc_off_mode[191])
  expect_true(all(is.na(out$qc_off_mode[192:194])))
  expect_true(all(is.na(out$ploidy_mode[192:194])))
  # a group with fewer than 2 x min_cells cells with a ploidy is not assessed
  few <- ploidy_mode_qc(pm_sce(c(rep(2, 15), 3)))
  expect_true(all(is.na(few$qc_off_mode)))
  expect_length(S4Vectors::metadata(few)$ploidy_mode_qc$modes$all, 0)
  # no mode: a group whose cells are spread out with a constant relative distance (5 cells in each window)
  flat <- ploidy_mode_qc(pm_sce(exp(seq(log(1), log(9), length.out = 40))))
  expect_true(all(is.na(flat$qc_off_mode)))
  # the share is of the cells with a ploidy: 20 cells near 3 are 6.7% of 300 cells (flagged), and 10.3% of the
  # 195 cells that are left when 105 cells have no ploidy (a mode, not flagged)
  three <- seq(2.9, 3.1, length.out = 20)
  all_cells <- c(rep(2, 250), rep(4, 30), three)
  expect_true(all(ploidy_mode_qc(pm_sce(all_cells))$qc_off_mode[281:300]))
  some_na <- all_cells; some_na[1:105] <- NA
  expect_false(any(ploidy_mode_qc(pm_sce(some_na))$qc_off_mode[281:300]))
  # a cell with NA in the group column is not assessed
  grp <- c(rep("a", 299), NA)
  expect_true(is.na(ploidy_mode_qc(pm_sce(all_cells, sample = grp), group = "sample")$qc_off_mode[300]))
  # hmm_ploidy counts only where it is the ploidy of the cell
  src <- c(rep("hmm", 190), "pooled_ratio", "hmm")
  s <- ploidy_mode_qc(pm_sce(c(g1, g2, 3, 3), ploidy_source = src))
  expect_true(is.na(s$qc_off_mode[191]))
  expect_true(s$qc_off_mode[192])
  # another ploidy column is read as it is
  o <- pm_sce(c(g1, g2, 3, 3), ploidy_source = src); o$other <- o$hmm_ploidy
  expect_true(ploidy_mode_qc(o, ploidy = "other")$qc_off_mode[191])
})

test_that("ploidy_mode_qc checks its arguments and is stable on a second run", {
  sce <- pm_sce(c(g1, g2, 3))
  expect_error(ploidy_mode_qc(sce, ploidy = "nope"), "ploidy")
  expect_error(ploidy_mode_qc(sce, group = "nope"), "group")
  expect_error(ploidy_mode_qc(sce, tol = 0), "tol")
  expect_error(ploidy_mode_qc(sce, tol = 1.5), "tol")
  expect_error(ploidy_mode_qc(sce, min_share = 0), "min_share")
  expect_error(ploidy_mode_qc(sce, min_cells = -1), "min_cells")
  sce$txt <- as.character(sce$hmm_ploidy)
  expect_error(ploidy_mode_qc(sce, ploidy = "txt"), "numeric")
  out <- ploidy_mode_qc(pm_sce(c(g1, g2, 3)))
  expect_identical(SummarizedExperiment::colData(ploidy_mode_qc(out)), SummarizedExperiment::colData(out))
  expect_equal(S4Vectors::metadata(out)$ploidy_mode_qc$tol, 0.12)
})

test_that("ploidy_modes: the greedy search and its limit", {
  pm <- function(...) as.numeric(ploidy_modes(...))
  expect_equal(pm(c(rep(2, 50), rep(4, 20), 3), 0.12, 10), c(2, 4))
  expect_equal(attr(ploidy_modes(c(rep(2, 50), rep(4, 20), 3), 0.12, 10), "cells"), c(50L, 20L))
  expect_equal(pm(c(rep(2, 50), rep(4, 5)), 0.12, 10), 2)
  expect_length(ploidy_modes(c(2, 4), 0.12, 10), 0)
  expect_length(ploidy_modes(numeric(0), 0.12, 10), 0)
  # two modes nearer than the tolerance are one mode
  expect_length(ploidy_modes(c(rep(2, 30), rep(2.1, 30)), 0.12, 10), 1)
  # exactly the needed number of cells is a mode, one fewer is not
  expect_equal(pm(c(rep(2, 50), rep(4, 10)), 0.12, 10), c(2, 4))
  expect_equal(pm(c(rep(2, 50), rep(4, 9)), 0.12, 10), 2)
  # a candidate whose cells round its centre are too few does not end the search: the mode at 5 is found
  expect_equal(pm(c(rep(2, 5), 2.2, rep(2.45, 7), rep(5, 12)), 0.12, 12), 5)
  expect_equal(pm(c(rep(1.80, 6), 2.03, rep(2.26, 5), rep(4, 11)), 0.12, 10), 4)
})

test_that("a mode needs exactly min_share of the cells; the covered share is reported", {
  # 7% of 100 cells is 7 cells (not 8, as a rounding error of the product gives); min_cells = 5 is below it
  x <- c(rep(2, 93), seq(2.95, 3.05, length.out = 7))
  expect_false(any(ploidy_mode_qc(pm_sce(x), min_share = 0.07, min_cells = 5)$qc_off_mode))
  expect_true(all(ploidy_mode_qc(pm_sce(x), min_share = 0.08, min_cells = 5)$qc_off_mode[94:100]))
  # modes whose tolerance bands touch: the check cannot fire between them, and the function says so
  y <- c(rep(4, 30), rep(5, 30), rep(6.2, 30), rep(7.6, 30))
  expect_message(out <- ploidy_mode_qc(pm_sce(y)), "cover more than 80%")
  expect_gt(S4Vectors::metadata(out)$ploidy_mode_qc$covered$all, 0.8)
  # a normal sample: 2 and 4 cover about a third of their range, no message
  expect_silent(n <- ploidy_mode_qc(pm_sce(c(g1, g2))))
  expect_lt(S4Vectors::metadata(n)$ploidy_mode_qc$covered$all, 0.5)
  expect_true(is.na(S4Vectors::metadata(ploidy_mode_qc(pm_sce(rep(c(2, 4.6), c(40, 2))), doubled = FALSE))$ploidy_mode_qc$covered$all))
})

# ---- 1.15.0: the default is the ploidy that made the calls

test_that("ploidy = NULL reads the ploidy that made the calls (1.15.0)", {
  expect_null(formals(ploidy_mode_qc)$ploidy)
  # an object of the default pipeline: corr.ploidy of the cells with source "excess"; no hmm_ploidy column
  x <- c(g1, g2, 3, 3, 3)
  new <- pm_sce(x, corr.ploidy = x, scale_ploidy = x,
                ploidy_source = c(rep("excess", 191), "no_estimate", "too_shallow"))
  new$hmm_ploidy <- NULL
  out <- ploidy_mode_qc(new)
  expect_false(any(out$qc_off_mode[1:190]))
  expect_true(out$qc_off_mode[191])
  expect_true(all(is.na(out$qc_off_mode[192:193])))           # no call: not assessed
  expect_equal(S4Vectors::metadata(out)$ploidy_mode_qc$ploidy, "call_ploidy")
  expect_equal(S4Vectors::metadata(out)$ploidy_mode_qc$modes$all, c(2, 4), tolerance = 0.02)
  expect_identical(out$corr.ploidy, new$corr.ploidy)
  # both estimates on one object: the default follows the calls (corr.ploidy), not hmm_ploidy
  both <- pm_sce(rep(2, 193), corr.ploidy = x, ploidy_source = rep("excess", 193),
                 hmm_source = c(rep("hmm", 192), "pooled_ratio"))
  expect_true(ploidy_mode_qc(both)$qc_off_mode[191])
  # ... and an explicit hmm_ploidy is filtered with the source column of the HMM run
  both$hmm_ploidy <- x
  h <- ploidy_mode_qc(both, ploidy = "hmm_ploidy")
  expect_equal(h$qc_off_mode[191:193], c(TRUE, TRUE, NA))
  expect_equal(S4Vectors::metadata(h)$ploidy_mode_qc$ploidy, "hmm_ploidy")
  # review of 1.15.0 (Q5): the source of the HMM run is hmm_src(). With the HMM as the calling estimate and no
  # hmm_source column it is ploidy_source ...
  hc <- pm_sce(x, ploidy_source = c(rep("hmm", 191), "pooled_ratio", "above_range"))
  expect_equal(ploidy_mode_qc(hc, ploidy = "hmm_ploidy")$qc_off_mode[191:193], c(TRUE, NA, NA))
  # ... hmm_source wins over ploidy_source when both are there (the HMM is the second opinion) ...
  hs <- pm_sce(x, corr.ploidy = x, ploidy_source = c(rep("excess", 192), "too_shallow"),
               hmm_source = c(rep("hmm", 191), "above_range", "hmm"))
  expect_equal(ploidy_mode_qc(hs, ploidy = "hmm_ploidy")$qc_off_mode[191:193], c(TRUE, NA, TRUE))
  expect_equal(ploidy_mode_qc(hs)$qc_off_mode[191:193], c(TRUE, TRUE, NA))     # the default: the calls
  # ... and the source of another calling estimate is not read as the source of the HMM
  he <- pm_sce(x, corr.ploidy = x, ploidy_source = c(rep("excess", 192), "too_shallow"))
  expect_equal(ploidy_mode_qc(he, ploidy = "hmm_ploidy")$qc_off_mode[191:193], c(TRUE, TRUE, TRUE))
  # method "window": the default counts its cells
  wn <- pm_sce(x, corr.ploidy = x, ploidy_source = rep("window", 193)); wn$hmm_ploidy <- NULL
  expect_equal(ploidy_mode_qc(wn)$qc_off_mode[191:193], c(TRUE, TRUE, TRUE))
  # an object of the overlap HMM: the default gives what ploidy = "hmm_ploidy" gives
  src <- c(rep("hmm", 190), "pooled_ratio", "hmm", "above_range")
  old <- pm_sce(x, ploidy_source = src); old$corr.ploidy <- ifelse(src == "hmm", x, NA)
  expect_identical(ploidy_mode_qc(old)$qc_off_mode, ploidy_mode_qc(old, ploidy = "hmm_ploidy")$qc_off_mode)
  # no ploidy on the object at all: a clear error
  none <- pm_sce(x); none$hmm_ploidy <- NULL
  expect_error(ploidy_mode_qc(none), "no ploidy")
})

test_that("ploidy_mode_qc runs on the synthetic object of the default pipeline (1.15.0)", {
  sce <- default_sce()
  out <- ploidy_mode_qc(sce, min_cells = 2)
  expect_equal(out$qc_off_mode, c(FALSE, FALSE, FALSE, TRUE, NA))   # 2, 3.7 (double), 2, 2.8 (between), no call
  expect_equal(S4Vectors::metadata(out)$ploidy_mode_qc$expected$all, sce$corr.ploidy[1] * c(1, 2))
  expect_identical(out$corr.ploidy, sce$corr.ploidy)
  expect_identical(SummarizedExperiment::assay(out, "copy"), SummarizedExperiment::assay(sce, "copy"))
})
