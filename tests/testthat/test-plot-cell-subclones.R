# 1.19.0: the tests of identify_subclones below test the changepoint method (the method up to 1.18.0), now method = "changepoint";
# the default consensus method is tested in test-consensus-clones.R.
# plot_cell and plot_heatmap (R/Plotting.R) and identify_subclones (R/clustering.R) on the default object of
# 1.15.0, where a cell without a call has an NA column in the assay 'copy'. Synthetic data only; default_sce()
# and excess_sce() are in helper-excess.R.

test_that("plot_cell uses the copy colours for every copy assay and no colour scale for other assays", {
  sce <- default_sce()
  cols <- function(p) ggplot2::ggplot_build(p)$plot$scales$get_scales("colour")
  p1 <- plot_cell(sce, "cell1", return_plot = TRUE)
  pA <- plot_cell(sce, "cell1", assay = "copy_A", return_plot = TRUE)          # failed before 1.15.0 in some setups
  expect_s3_class(pA, "ggplot")
  expect_false(is.null(cols(p1))); expect_false(is.null(cols(pA)))
  d1 <- suppressWarnings(ggplot2::ggplot_build(p1)$data); dA <- suppressWarnings(ggplot2::ggplot_build(pA)$data)
  expect_equal(dA, d1)                                                         # copy is copy_A for this cell
  expect_setequal(unique(d1[[2]]$colour), c("#9fbdd7", "#c1c1c1", "#e9c47e"))  # 1, 2 and 3 copies
  ps <- plot_cell(sce, "cell1", assay = "segmented", return_plot = TRUE)
  expect_null(cols(ps))
  expect_s3_class(suppressWarnings(ggplot2::ggplot_build(ps)), "ggplot_built")
  # chromosomes come from rowData when the object has no row names
  expect_equal(unname(ggplot2::ggplot_build(p1)$layout$panel_params[[1]]$x$get_labels()[1:4]), as.character(1:4))
})

test_that("plot_cell shows the reads alone for a cell without a call", {
  sce <- default_sce()
  expect_message(p5 <- plot_cell(sce, "cell5", return_plot = TRUE), "no values in the assay \"copy\"")
  expect_message(plot_cell(sce, "cell5", assay = "copy_A", return_plot = TRUE), "no call")
  b <- ggplot2::ggplot_build(p5)
  expect_equal(length(b$data), 1L)
  expect_equal(b$data[[1]]$y, unname(SummarizedExperiment::assay(sce, "reads")[, 5]))
  expect_null(b$plot$scales$get_scales("colour"))
  f <- withr::local_tempfile(fileext = ".pdf")
  grDevices::pdf(f); expect_no_warning(suppressMessages(plot_cell(sce, "cell5"))); grDevices::dev.off()
  expect_gt(file.size(f), 3000)
})

test_that("plot_cell with chr draws only the bins of that chromosome", {
  sce <- default_sce()
  p <- plot_cell(sce, "cell1", chr = "3", return_plot = TRUE)
  b <- ggplot2::ggplot_build(p)
  expect_equal(b$data[[1]]$x, 601:900)                             # chromosome 3 of the synthetic object
  expect_equal(b$data[[2]]$x, 601:900)
  expect_equal(b$data[[2]]$y, unname(SummarizedExperiment::assay(sce, "copy")[601:900, 1]))
  expect_identical(unname(b$layout$panel_params[[1]]$x$get_labels()), "3")     # one label, no border
  # the reads keep the scale of the whole cell
  full <- ggplot2::ggplot_build(plot_cell(sce, "cell1", return_plot = TRUE))
  expect_equal(nrow(full$data[[1]]), 1200L)
  expect_equal(b$data[[1]]$y, full$data[[1]]$y[601:900])
  # "chr3" is read as "3"; two chromosomes give their bins and the border between them
  expect_equal(ggplot2::ggplot_build(plot_cell(sce, "cell1", chr = "chr3", return_plot = TRUE))$data[[1]]$x, 601:900)
  p2 <- plot_cell(sce, "cell1", chr = c("2", "3"), return_plot = TRUE)
  b2 <- ggplot2::ggplot_build(p2)
  expect_equal(b2$data[[1]]$x, 301:900)
  expect_equal(p2$scales$get_scales("x")$breaks, c(`2` = 450.5, `3` = 750.5, `2` = 600))
  # a cell without a call, and an unknown chromosome
  p5 <- suppressMessages(plot_cell(sce, "cell5", chr = "4", return_plot = TRUE))
  expect_equal(ggplot2::ggplot_build(p5)$data[[1]]$x, 901:1200)
  expect_error(plot_cell(sce, "cell1", chr = "9", return_plot = TRUE), "no bin of chromosome 9")
})

test_that("plot_heatmap draws the default object; a cell without a call does not change the order of the others", {
  sce <- default_sce()
  f <- withr::local_tempfile(fileext = ".pdf")
  grDevices::pdf(f)
  h <- ComplexHeatmap::draw(plot_heatmap(sce, "copy", return = TRUE, use_raster = FALSE))
  h4 <- ComplexHeatmap::draw(plot_heatmap(sce[, 1:4], "copy", return = TRUE, use_raster = FALSE))
  plot_heatmap(sce, "segmented", use_raster = FALSE)
  grDevices::dev.off()
  expect_gt(file.size(f), 3000)
  expect_setequal(ComplexHeatmap::row_order(h), 1:5)
  expect_setequal(ComplexHeatmap::row_order(h4), 1:4)
})

# two groups of cells with a gain at different places, each change over two bins (the changepoint matrix needs
# changes in neighbouring bins), and two cells without a call
subclone_sce <- function(no_call = c(5, 20)) {
  prof <- lapply(1:24, function(i) {
    p <- rep(2, 1200)
    if (i <= 12) { p[201] <- 3; p[202:499] <- 4; p[500] <- 3 } else { p[701] <- 3; p[702:899] <- 4; p[900] <- 3 }
    p
  })
  sce <- excess_sce(prof, A = 0.1, g = 0.97)
  copy <- do.call(cbind, prof); copy[, no_call] <- NA
  SummarizedExperiment::assay(sce, "counts", withDimnames = FALSE) <- SummarizedExperiment::assay(sce, "overlap_N")
  SummarizedExperiment::assay(sce, "copy", withDimnames = FALSE) <- copy
  sce$total_reads <- colSums(SummarizedExperiment::assay(sce, "counts"))
  sce
}

test_that("identify_subclones leaves cells without a call out, with a message, and gives them NA", {
  sce <- subclone_sce()
  expect_message(out <- identify_subclones(sce, method = "changepoint", k = 6, min_size = 3), "2 of 24 cells have no value in the assay \"copy\"")
  expect_true(all(is.na(out$subclone[c(5, 20)])))
  expect_false(anyNA(out$subclone[-c(5, 20)]))
  rd <- SingleCellExperiment::reducedDim(out, "copy_changepoint")
  expect_equal(nrow(rd), 24L)
  expect_true(all(is.na(rd[c(5, 20), ])))
  expect_false(anyNA(rd[-c(5, 20), ]))
  # the calls are not touched
  expect_identical(SummarizedExperiment::assay(out, "copy"), SummarizedExperiment::assay(sce, "copy"))
  # the other cells are clustered as an object that holds only them
  ref <- suppressMessages(identify_subclones(sce[, -c(5, 20)], method = "changepoint", k = 6, min_size = 3))
  expect_identical(out$subclone[-c(5, 20)], ref$subclone)
  expect_equal(unname(rd[-c(5, 20), ]), unname(SingleCellExperiment::reducedDim(ref, "copy_changepoint")))
  # every cell with values: no message about cells left out, no NA
  full <- subclone_sce(no_call = integer(0))
  msgs <- testthat::capture_messages(o2 <- identify_subclones(full, method = "changepoint", k = 6, min_size = 3))
  expect_false(any(grepl("no value", msgs)))
  expect_false(anyNA(o2$subclone))
  # no cell with a value: an error that says so
  none <- subclone_sce(no_call = 1:24)
  expect_error(suppressMessages(identify_subclones(none, method = "changepoint", k = 6)), "no cell has a value")
})

test_that("identify_subclones attaches the labels to the right cells when cells in the middle have no call", {
  # 28 cells, the two groups alternate along the cell order (odd cells: gain on chromosome 1; even cells: gain
  # on chromosome 3); cells 9, 14 and 15 have no call. 12 cells of group 1 and 13 of group 2 are clustered.
  n <- 28; grp <- rep(1:2, n / 2); no_call <- c(9, 14, 15)
  prof <- lapply(seq_len(n), function(i) {
    p <- rep(2, 1200)
    if (grp[i] == 1) { p[201] <- 3; p[202:499] <- 4; p[500] <- 3 } else { p[701] <- 3; p[702:899] <- 4; p[900] <- 3 }
    p
  })
  sce <- excess_sce(prof, A = 0.1, g = 0.97)
  copy <- do.call(cbind, prof); copy[, no_call] <- NA
  SummarizedExperiment::assay(sce, "counts", withDimnames = FALSE) <- SummarizedExperiment::assay(sce, "overlap_N")
  SummarizedExperiment::assay(sce, "copy", withDimnames = FALSE) <- copy
  sce$total_reads <- colSums(SummarizedExperiment::assay(sce, "counts"))
  used <- setdiff(seq_len(n), no_call)
  expect_equal(as.integer(table(grp[used])), c(12L, 13L))

  out <- suppressMessages(identify_subclones(sce, method = "changepoint", k = 8, res = 1, min_size = 5))
  m <- out$subclone
  expect_length(m, n)
  expect_true(all(is.na(m[no_call])))
  expect_false(anyNA(m[used]))
  expect_length(unique(m[used][grp[used] == 1]), 1)                # each group in one cluster
  expect_length(unique(m[used][grp[used] == 2]), 1)
  expect_false(m[1] == m[2])                                       # and not the same one
  expect_false(any(m[used] == 0))
  # the stored changepoint matrix: one row per cell, in cell order, NA rows for the cells without a call
  rd <- SingleCellExperiment::reducedDim(out, "copy_changepoint")
  expect_equal(nrow(rd), n)
  expect_identical(rownames(rd), colnames(sce))
  expect_true(all(is.na(rd[no_call, ])))
  expect_false(anyNA(rd[used, ]))
  g1 <- used[grp[used] == 1]; g2 <- used[grp[used] == 2]
  expect_true(all(apply(rd[g1, , drop = FALSE], 1, function(r) identical(unname(r), unname(rd[g1[1], ])))))
  expect_true(all(apply(rd[g2, , drop = FALSE], 1, function(r) identical(unname(r), unname(rd[g2[1], ])))))
  expect_false(identical(unname(rd[g1[1], ]), unname(rd[g2[1], ])))
  # min_size counts the clustered cells: with 13, the group of 12 becomes cluster 0, the group of 13 keeps its label
  out13 <- suppressMessages(identify_subclones(sce, method = "changepoint", k = 8, res = 1, min_size = 13))
  expect_true(all(out13$subclone[g1] == 0))
  expect_true(all(out13$subclone[g2] == m[g2[1]]))
  expect_true(all(is.na(out13$subclone[no_call])))
  # with 14 both groups are below the limit; the cells without a call stay NA, not 0
  out14 <- suppressMessages(identify_subclones(sce, method = "changepoint", k = 8, res = 1, min_size = 14))
  expect_true(all(out14$subclone[used] == 0))
  expect_true(all(is.na(out14$subclone[no_call])))
  # the automatic resolution gives the same grouping
  auto <- suppressMessages(identify_subclones(sce, method = "changepoint", k = 8, min_size = 5))
  expect_equal(as.integer(table(grp[used], auto$subclone[used])[table(grp[used], auto$subclone[used]) > 0]), c(12L, 13L))
})

test_that("identify_subclones runs on an object of the default pipeline", {
  # the default pipeline on cells with the two-bin changes; one shallow cell without a call
  prof <- lapply(1:14, function(i) {
    p <- rep(2, 1200)
    if (i <= 7) { p[201] <- 3; p[202:499] <- 4; p[500] <- 3 } else { p[701] <- 3; p[702:899] <- 4; p[900] <- 3 }
    p
  })
  sce <- excess_sce(prof, A = 0.1, g = 0.97)
  N <- SummarizedExperiment::assay(sce, "overlap_N"); N[, 14] <- round(N[, 14] * 0.05)
  SummarizedExperiment::assay(sce, "overlap_N") <- N
  seg <- SummarizedExperiment::assay(sce, "segmented")
  SummarizedExperiment::assay(sce, "reads") <- seg * (1 + 0.03 * cos(seq_len(nrow(seg))))
  SummarizedExperiment::assay(sce, "counts") <- SummarizedExperiment::assay(sce, "overlap_C") + 100
  sce$total_reads <- colSums(SummarizedExperiment::assay(sce, "counts"))
  # (1.18.0: the estimator of 1.15.0 to 1.17.0 by name; the default is the block model)
  sce <- copyCall(ploidy_correction(sce, method = "excess", g = 0.97, min_fragments = 1e4, n_cpu = 1), n_cpu = 1)
  expect_identical(sce$ploidy_source[14], "too_shallow")
  expect_message(out <- identify_subclones(sce, method = "changepoint", k = 5, min_size = 2), "1 of 14 cells")
  expect_true(is.na(out$subclone[14]))
  expect_false(anyNA(out$subclone[1:13]))
  expect_identical(out$corr.ploidy, sce$corr.ploidy)
  expect_identical(SummarizedExperiment::assay(out, "copy"), SummarizedExperiment::assay(sce, "copy"))
})
