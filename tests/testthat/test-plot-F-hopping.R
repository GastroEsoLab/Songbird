# plot_F_hopping (1.9.0, design R4): per-cell F against index hopping in copies. Synthetic colData only.

# 12 cells in two conditions (A, B) with constructed columns: F_cell (one NA, one above F_max), contam_line (one NA,
# one negative, one >= 1), the well's modal own copies k, one well of 3 cells, and the overall verdict
fh_sce <- function() {
  n <- 12
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = matrix(0, 2, n)))
  colnames(sce) <- sprintf("SYN-%s-R01-C%02d", rep(c("A", "B"), each = 6), seq_len(n))
  sce$experiment <- rep(c("A", "B"), each = 6)
  sce$F_cell <- c(0.05, 0.10, 0.02, 0.70, -0.03, NA, 0.15, 0.20, 0.08, 0.12, 0.30, 0.04)
  sce$F_cell_se <- 0.01
  sce$F_status <- ifelse(is.na(sce$F_cell), "no_estimate", ifelse(sce$F_cell > 0.6, "unreliable", "ok"))
  sce$contam_line <- c(0.01, 0.02, -0.001, 0.03, NA, 0.01, 0.015, 0.04, 1.2, 0.02, 0.05, 0)
  sce$F_modal_state <- c(2L, 2L, 2L, 4L, 2L, 2L, 3L, 2L, 2L, 4L, 2L, 2L)
  sce$wc_cells_per_well <- c(1, 1, 1, 1, 1, 1, 3, 1, 1, 1, 1, 1)
  sce$qc_overall <- c("pass", "warn", "pass", "fail", "pass", NA, "pass", "pass", "warn", "pass", "fail", "pass")
  sce$contam_scale <- "foreign"
  sce
}

# hopping in copies per cell, by hand
fh_hand <- function(sce, N = sce$wc_cells_per_well) {
  f <- pmax(sce$contam_line, 0)
  k <- sce$F_modal_state
  ifelse(!is.na(f) & f < 1, (k / (1 - f)^2 - k) / N, NA_real_)
}

# pages of a PDF written by grDevices::pdf (page objects, not the page tree)
pdf_pages <- function(f) length(grepRaw("/Type /Page[^s]", readBin(f, "raw", file.size(f)), all = TRUE))

test_that("plot_F_hopping writes one page per condition plus a summary page and returns x and y as computed by hand", {
  sce <- fh_sce()
  f <- withr::local_tempfile(fileext = ".pdf")
  expect_invisible(res <- plot_F_hopping(sce, f))
  expect_gt(file.size(f), 5000)
  expect_equal(pdf_pages(f), 3L)
  expect_identical(names(res), c("cell_id", "group", "x", "y", "N", "k", "f", "colour"))
  expect_identical(res$cell_id, colnames(sce))
  expect_identical(res$group, sce$experiment)
  expect_equal(res$y, sce$F_cell)
  expect_equal(res$x, fh_hand(sce))
  # spot values: 2 copies at 1% -> 2/0.99^2 - 2; the 3-cell well at 1.5% and k = 3 -> 1/0.985^2 - 1
  expect_equal(res$x[1], 2 / 0.99^2 - 2)
  expect_equal(res$x[7], 1 / 0.985^2 - 1)
  expect_equal(res$N, sce$wc_cells_per_well)
  expect_equal(res$k, as.numeric(sce$F_modal_state))
  expect_identical(res$colour, sce$qc_overall)
})

test_that("plot_F_hopping clips f at 0, gives NA x for NA f or f >= 1, and keeps those cells out of the plot", {
  sce <- fh_sce()
  res <- plot_F_hopping(sce, withr::local_tempfile(fileext = ".pdf"))
  expect_equal(res$f[3], 0)                     # contam_line -0.001
  expect_equal(res$x[3], 0)
  expect_true(is.na(res$f[5]) && is.na(res$x[5]))   # contam_line NA
  expect_equal(res$f[9], 1.2)
  expect_true(is.na(res$x[9]))                  # f >= 1
  expect_equal(sum(is.finite(res$x) & is.finite(res$y)), 9L)
  # all f NA: still writes the pages (no points)
  sce$contam_line <- NA_real_
  f <- withr::local_tempfile(fileext = ".pdf")
  res <- plot_F_hopping(sce, f)
  expect_true(all(is.na(res$x)))
  expect_equal(pdf_pages(f), 3L)
})

test_that("plot_F_hopping puts all cells in one condition when the group column is missing", {
  sce <- fh_sce()
  sce$experiment <- NULL
  f <- withr::local_tempfile(fileext = ".pdf")
  expect_message(res <- plot_F_hopping(sce, f), "all cells are one condition")
  expect_true(all(res$group == "all"))
  expect_equal(pdf_pages(f), 2L)
  expect_equal(res$x, fh_hand(sce))
  f2 <- withr::local_tempfile(fileext = ".pdf")
  expect_silent(res2 <- plot_F_hopping(sce, f2, group = NULL))
  expect_identical(res2, res)
  # NA condition values form their own condition
  sce$experiment <- c(rep("A", 10), NA, NA)
  f3 <- withr::local_tempfile(fileext = ".pdf")
  res3 <- plot_F_hopping(sce, f3)
  expect_identical(res3$group, c(rep("A", 10), "NA", "NA"))
  expect_equal(pdf_pages(f3), 3L)
})

test_that("plot_F_hopping colours by colour_by, else F_status, else one colour", {
  sce <- fh_sce()
  f <- withr::local_tempfile(fileext = ".pdf")
  res <- plot_F_hopping(sce, f, colour_by = "F_status")
  expect_identical(res$colour, sce$F_status)
  sce$qc_overall <- NULL
  expect_message(res <- plot_F_hopping(sce, f), "coloured by F_status")
  expect_identical(res$colour, sce$F_status)
  sce$F_status <- NULL
  expect_message(res <- plot_F_hopping(sce, f), "one colour")
  expect_true(all(res$colour == "all"))
  # a numeric colour column and an all-NA verdict both draw
  sce$depth <- seq_len(ncol(sce))
  expect_equal(plot_F_hopping(sce, f, colour_by = "depth")$colour, as.numeric(seq_len(ncol(sce))))
  sce$qc_overall <- NA_character_
  expect_true(all(is.na(plot_F_hopping(sce, f)$colour)))
})

test_that("plot_F_hopping takes cells per well from a column, a number or one number per cell, else 1", {
  sce <- fh_sce()
  f <- withr::local_tempfile(fileext = ".pdf")
  expect_equal(plot_F_hopping(sce, f, cells_per_well = 2)$x, fh_hand(sce, N = 2))
  per <- rep(c(1, 2), 6)
  expect_equal(plot_F_hopping(sce, f, cells_per_well = per)$x, fh_hand(sce, N = per))
  expect_message(res <- plot_F_hopping(sce, f, cells_per_well = "no_such_column"), "N = 1")
  expect_equal(res$N, rep(1, 12))
  expect_equal(res$x, fh_hand(sce, N = 1))
  sce$wc_cells_per_well <- NULL
  expect_message(res <- plot_F_hopping(sce, f), "N = 1")
  expect_equal(res$x, fh_hand(sce, N = 1))
  expect_error(plot_F_hopping(sce, f, cells_per_well = c(1, 2)), "cells_per_well")
})

test_that("the page subtitle counts cells without F or x and gives medians, rho, the hopping share and the scale", {
  sce <- fh_sce()
  res <- plot_F_hopping(sce, withr::local_tempfile(fileext = ".pdf"))
  a <- res[res$group == "A", ]; b <- res[res$group == "B", ]
  sa <- fh_stats(a$x, a$y)
  expect_identical(c(sa$n, sa$no_F, sa$no_x, sa$drawn), c(6L, 1L, 1L, 4L))
  ta <- fh_subtitle(sa, "foreign")
  expect_match(ta, "n = 6 (1 without F, 1 without x)", fixed = TRUE)
  expect_match(ta, sprintf("median F %.3f (IQR %.3f to %.3f)", median(a$y, na.rm = TRUE),
                           quantile(a$y, 0.25, na.rm = TRUE), quantile(a$y, 0.75, na.rm = TRUE)), fixed = TRUE)
  expect_match(ta, sprintf("median x %.3f", median(a$x, na.rm = TRUE)), fixed = TRUE)
  expect_false(grepl("Spearman", ta))           # 4 drawn cells: no rho
  expect_match(ta, "contam_scale foreign", fixed = TRUE)
  sb <- fh_stats(b$x, b$y)
  tb <- fh_subtitle(sb, "twin_share")
  expect_match(tb, "n = 6 (1 without x)", fixed = TRUE)
  ok <- is.finite(b$x) & is.finite(b$y)
  expect_equal(sb$rho, cor(b$x[ok], b$y[ok], method = "spearman"))
  expect_match(tb, sprintf("Spearman rho %.2f", sb$rho), fixed = TRUE)
  expect_equal(sb$ratio, median(b$x, na.rm = TRUE) / median(b$y))
  expect_match(tb, sprintf("median(x)/median(F) %.2f", sb$ratio), fixed = TRUE)
  expect_match(tb, "contam_scale twin_share (x is a lower bound)", fixed = TRUE)
  # all cells complete: no count in brackets; median F <= 0: no hopping share; no scale column: none shown
  t0 <- fh_subtitle(fh_stats(c(0.1, 0.2), c(-0.05, 0)))
  expect_match(t0, "^n = 2; ")
  expect_false(grepl("median\\(x\\)/median\\(F\\)|contam_scale", t0))
})

test_that("plot_F_hopping takes a list of objects (conditions = list names) and stops on missing inputs", {
  sce <- fh_sce()
  sce$experiment <- NULL
  f <- withr::local_tempfile(fileext = ".pdf")
  res <- plot_F_hopping(list(A = sce[, 1:6], B = sce[, 7:12]), f)
  expect_identical(res$group, rep(c("A", "B"), each = 6))
  expect_equal(res$x, fh_hand(sce))
  expect_equal(pdf_pages(f), 3L)
  sce$F_cell <- NULL
  expect_error(plot_F_hopping(sce, f), "F_cell")
  expect_error(plot_F_hopping(fh_sce(), f, F_max = NA), "F_max")
})

test_that("plot_F_hopping handles an empty-string condition (review S6)", {
  # before: stats_by[[""]] was NULL and the summary page stopped with "values must be length 1"; no PDF
  d <- data.frame(cell_id = paste0("c", 1:6), experiment = c("", "", "", "A", "A", "A"),
                  F_cell = c(0.1, 0.2, 0.15, 0.1, 0.3, 0.2), contam_line = 0.01, F_modal_state = 2,
                  stringsAsFactors = FALSE)
  f <- withr::local_tempfile(fileext = ".pdf")
  res <- suppressMessages(plot_F_hopping(d, f))
  expect_true(file.exists(f))
  expect_equal(pdf_pages(f), 3L)
  expect_equal(nrow(res), 6L)
  expect_identical(res$group, c("", "", "", "A", "A", "A"))
  expect_equal(res$x, rep(2 / 0.99^2 - 2, 6))
  # an empty string and NA together: three conditions
  d$experiment[2] <- NA
  f2 <- withr::local_tempfile(fileext = ".pdf")
  res2 <- suppressMessages(plot_F_hopping(d, f2))
  expect_identical(res2$group, c("", "NA", "", "A", "A", "A"))
  expect_equal(pdf_pages(f2), 4L)
})
