# 1.21.1 (TODO D4): the bins that QDNAseq filtered (rowData or assay reads_filtered; reads and segmented stored as 0) get
# NA in copy_A (cell_excess_A, cell_block_model) and copy (copyCall, every anchor), not copy 0. Synthetic data only.

# flags bins fl as process.batch does: reads and segmented 0, out of the fit bin set; flags in rowData (or none)
flag_bins <- function(sce, fl, store = TRUE) {
  for (a in c("reads", "segmented")) {
    M <- SummarizedExperiment::assay(sce, a); M[fl, ] <- 0; SummarizedExperiment::assay(sce, a) <- M
  }
  rd <- SummarizedExperiment::rowData(sce)
  rd$overlap_bin_set <- !(seq_len(nrow(sce)) %in% fl)
  if (store) rd$reads_filtered <- seq_len(nrow(sce)) %in% fl
  SummarizedExperiment::rowData(sce) <- rd
  sce
}
asy_m <- function(x, a) unname(as.matrix(SummarizedExperiment::assay(x, a)))

test_that("filtered_bins reads the flags from rowData or from the assay, and gives NULL without flags", {
  sce <- profile_sce(list(rep(2, 300), rep(3, 300)))
  expect_null(Songbird:::filtered_bins(sce))
  SummarizedExperiment::rowData(sce)$reads_filtered <- seq_len(300) %in% c(5, 250)
  fl <- Songbird:::filtered_bins(sce)
  expect_identical(dim(fl), c(300L, 2L))
  expect_identical(which(fl[, 1]), c(5L, 250L)); expect_identical(fl[, 1], fl[, 2])
  A <- matrix(FALSE, 300, 2); A[7, 2] <- TRUE
  SummarizedExperiment::assay(sce, "reads_filtered", withDimnames = FALSE) <- A                  # per-cell flags win over rowData
  expect_identical(Songbird:::filtered_bins(sce), A)
  # excluded arms and filtered bins together
  SummarizedExperiment::rowData(sce)$arm_excluded <- seq_len(300) <= 3
  M <- Songbird:::na_uncalled_bins(sce, matrix(2, 300, 2))
  expect_identical(which(is.na(M[, 1])), 1:3); expect_identical(which(is.na(M[, 2])), c(1:3, 7L))
})

test_that("cell_excess_A and copyCall give the filtered bins NA and leave every other bin as before", {
  fl <- c(41:45, 251:300)                                                # single bins inside chr1 and the end of chr1
  raw <- default_sce(run = FALSE)
  run <- function(x) copyCall(ploidy_correction(x, method = "excess", g = 0.97, min_fragments = 1e4, n_cpu = 1), n_cpu = 1)
  new <- run(flag_bins(raw, fl))
  old <- run(flag_bins(raw, fl, store = FALSE))                           # no stored flags: as before 1.21.1
  called <- which(new$copy_anchor == "excess")
  expect_gt(length(called), 0)
  expect_identical(new$scale_rpcn, old$scale_rpcn)
  for (a in c("copy_A", "copy")) {
    expect_true(all(is.na(asy_m(new, a)[fl, ])), info = a)
    expect_true(all(asy_m(old, a)[fl, called] == 0), info = a)          # the old value: round(0 / scale) = 0
    expect_identical(asy_m(new, a)[-fl, ], asy_m(old, a)[-fl, ], info = a)
    expect_true(all(is.finite(asy_m(new, a)[-fl, called])), info = a)
  }
  # reads and segmented keep their 0
  expect_true(all(asy_m(new, "segmented")[fl, ] == 0))
})

test_that("cell_block_model gives the filtered bins NA in copy_A", {
  x <- block_cells()[, 13:24]
  fl <- c(100:103, 1150:1200)
  fit <- function(obj) cell_block_model(obj, g = 0.97, A = 0.04, phi_b = 0.1, min_fragments = 1e4, deep_fragments = 1e5,
                                        block = NULL, n_cpu = 1)
  new <- fit(flag_bins(x, fl)); old <- fit(flag_bins(x, fl, store = FALSE))
  called <- which(is.finite(new$scale_rpcn))
  expect_gt(length(called), 0)
  expect_identical(new$scale_rpcn, old$scale_rpcn)
  expect_true(all(is.na(asy_m(new, "copy_A")[fl, ])))
  expect_true(all(asy_m(old, "copy_A")[fl, called] == 0))
  expect_identical(asy_m(new, "copy_A")[-fl, ], asy_m(old, "copy_A")[-fl, ])
})

test_that("copyCall gives the filtered bins NA under the anchors hmm and peak, also with per-cell flags", {
  sce <- profile_sce(list(c(rep(2, 150), rep(3, 150)), rep(2, 300), c(rep(4, 100), rep(2, 200))))
  A <- matrix(FALSE, 300, 3); A[10:12, 1] <- TRUE; A[200, 2] <- TRUE   # flags that differ between cells
  # some read noise around the segments (the search over modal states needs a noise level per cell)
  seg <- SummarizedExperiment::assay(sce, "segmented")
  SummarizedExperiment::assay(sce, "reads") <- seg * (1 + 0.03 * cos(seq_len(nrow(seg))))
  for (a in c("reads", "segmented")) {
    M <- SummarizedExperiment::assay(sce, a); M[A] <- 0; SummarizedExperiment::assay(sce, a) <- M
  }
  SummarizedExperiment::assay(sce, "reads_filtered", withDimnames = FALSE) <- A
  h <- suppressMessages(copyCall(sce, n_cpu = 1, anchor = "hmm"))
  expect_true(all(h$copy_anchor == "hmm"))
  cp <- asy_m(h, "copy")
  expect_true(all(is.na(cp[A]))); expect_true(all(is.finite(cp[!A])))
  expect_equal(cp[!A], do.call(cbind, list(c(rep(2, 150), rep(3, 150)), rep(2, 300), c(rep(4, 100), rep(2, 200))))[!A])
  p <- suppressMessages(suppressWarnings(copyCall(sce, n_cpu = 1, anchor = "peak")))
  expect_true(all(is.na(asy_m(p, "copy")[A])))
  expect_true(all(is.finite(asy_m(p, "copy")[!A])))
})

test_that("figures draw the filtered bins as no call and keep the order and scale of the rest", {
  fl <- c(41:45, 251:300)
  raw <- default_sce(run = FALSE)
  run <- function(x) copyCall(ploidy_correction(x, method = "excess", g = 0.97, min_fragments = 1e4, n_cpu = 1), n_cpu = 1)
  new <- run(flag_bins(raw, fl)); old <- run(flag_bins(raw, fl, store = FALSE))
  f <- withr::local_tempfile(fileext = ".pdf")
  grDevices::pdf(f)
  # plot_heatmap: NA kept (drawn white), the order of the cells as with the zeros of 1.21.0
  hn <- ComplexHeatmap::draw(plot_heatmap(new, "copy", return = TRUE, use_raster = FALSE))
  ho <- ComplexHeatmap::draw(plot_heatmap(old, "copy", return = TRUE, use_raster = FALSE))
  grDevices::dev.off()
  expect_identical(ComplexHeatmap::row_order(hn), ComplexHeatmap::row_order(ho))
  m <- plot_heatmap(new, "copy", return = TRUE)@matrix
  expect_true(all(is.na(m[, fl])))
  expect_identical(plot_heatmap(new, "copy", return = TRUE)@matrix_color_mapping@na_col, "#FFFFFFFF")
  # plot_cell: reads scaled over the bins with a call; the reads of filtered bins are not drawn
  b <- ggplot2::ggplot_build(plot_cell(new, "cell1", return_plot = TRUE))
  cp <- SummarizedExperiment::assay(new, "copy")[, 1]; rd <- SummarizedExperiment::assay(new, "reads")[, 1]
  ok <- is.finite(cp)
  expect_true(all(is.na(b$plot$data$adj_reads[fl])))
  expect_equal(b$plot$data$adj_reads[ok], rd[ok] * sum(cp[ok]) / sum(rd[ok]))
  expect_no_warning(ggplot2::ggplot_build(plot_cell(new, "cell1", return_plot = TRUE)))
  # plot_cn_heatmaps / plot_cn_qc: the read depth per bin is NA where the copy call is
  mats <- Songbird:::cn_estimate_matrices(new, cells = colnames(new)[1:4])$mats
  expect_true(all(is.na(mats$depth_raw[fl, ]))); expect_true(all(is.na(mats$depth_seg[fl, ])))
  prof <- Songbird:::cn_profile_data(new, 1)
  expect_true(all(is.na(prof$bins$depth_cn[fl]))); expect_true(all(is.finite(prof$bins$depth_cn[-fl])))
})

test_that("plot_heatmap keeps the order of cells and clones of the matrix with NA as 0, also with clones of no-call cells", {
  set.seed(3)
  sce <- profile_sce(lapply(1:15, function(i) c(rep(2 + i %% 3, 100), rep(2, 100), rep(1 + i %% 2, 100))))
  cp <- SummarizedExperiment::assay(sce, "copy")
  cp <- cp + matrix(sample(0:1, length(cp), replace = TRUE, prob = c(0.9, 0.1)), nrow(cp))
  cp[2, ] <- NA; cp[50:60, 4] <- NA; cp[, 14:15] <- NA                    # a bin, per-cell bins, two cells without a call
  SummarizedExperiment::assay(sce, "copy") <- cp
  zero <- t(cp); zero[is.na(zero)] <- 0
  ref_order <- function(split) {
    h <- ComplexHeatmap::prepare(ComplexHeatmap::Heatmap(zero, cluster_columns = FALSE, row_split = split))
    ComplexHeatmap::row_order(h)
  }
  f <- withr::local_tempfile(fileext = ".pdf"); grDevices::pdf(f)
  on.exit(grDevices::dev.off(), add = TRUE)
  for (split in list(NULL, rep(1:5, each = 3), c(rep(1:4, each = 3), 5, NA, NA))) {
    h <- ComplexHeatmap::draw(plot_heatmap(sce, "copy", row_split = split, return = TRUE, use_raster = FALSE))
    got <- ComplexHeatmap::row_order(h); want <- ref_order(split)
    expect_identical(unlist(got, use.names = FALSE), unlist(want, use.names = FALSE))
    if (is.list(want)) expect_identical(names(got), names(want))
  }
  expect_true(all(is.na(plot_heatmap(sce, "copy", return = TRUE)@matrix[14:15, ])))
})

test_that("the figures and copyCall follow per-cell flags, also with chrX bins before the autosomes", {
  raw <- default_sce(run = FALSE, x_copy = 2)
  raw <- raw[c(1201:1300, 1:1200), ]                                     # chrX first: autosome rows are not all rows
  A <- matrix(FALSE, nrow(raw), ncol(raw)); A[c(5, 141:145), ] <- TRUE; A[300:310, 2] <- TRUE   # chrX bin 5; cell 2 own
  for (a in c("reads", "segmented")) {
    M <- SummarizedExperiment::assay(raw, a); M[A] <- 0; SummarizedExperiment::assay(raw, a) <- M
  }
  rd <- SummarizedExperiment::rowData(raw); rd$overlap_bin_set <- rd$overlap_bin_set & !apply(A, 1, any)
  SummarizedExperiment::rowData(raw) <- rd
  SummarizedExperiment::assay(raw, "reads_filtered", withDimnames = FALSE) <- A
  x <- copyCall(ploidy_correction(raw, method = "excess", g = 0.97, min_fragments = 1e4, n_cpu = 1), n_cpu = 1)
  called <- which(x$copy_anchor == "excess")
  expect_true(2 %in% called)
  cp <- unname(as.matrix(SummarizedExperiment::assay(x, "copy")))
  expect_true(all(is.na(cp[A[, called]])))
  expect_true(all(is.finite(cp[, called][!A[, called]])))
  auto <- 101:1300
  mats <- Songbird:::cn_estimate_matrices(x, cells = colnames(x)[called])$mats
  for (m in c("depth_raw", "depth_seg")) {
    expect_identical(is.na(mats[[m]]), A[auto, called], info = m)
  }
  for (j in called) {
    expect_identical(is.na(Songbird:::cn_profile_data(x, j)$bins$depth_cn), A[auto, j], info = j)
    b <- ggplot2::ggplot_build(plot_cell(x, colnames(x)[j], return_plot = TRUE))
    expect_identical(is.na(b$plot$data$adj_reads), A[, j], info = j)
  }
  # a chromosome whose bins all have no call draws without warnings
  y <- x; cpy <- SummarizedExperiment::assay(y, "copy"); cpy[1:100, ] <- NA; SummarizedExperiment::assay(y, "copy") <- cpy
  expect_no_warning(ggplot2::ggplot_build(plot_cell(y, colnames(y)[1], chr = "X", return_plot = TRUE)))
})

test_that("copyCall after cell_block_model gives the filtered bins NA in copy", {
  x <- flag_bins(block_cells()[, 13:24], c(100:103, 1150:1200))
  out <- copyCall(cell_block_model(x, g = 0.97, A = 0.04, phi_b = 0.1, min_fragments = 1e4, deep_fragments = 1e5,
                                   block = NULL, n_cpu = 1), n_cpu = 1, anchor = "excess")
  called <- which(out$copy_anchor == "excess")
  expect_gt(length(called), 0)
  cp <- asy_m(out, "copy")
  expect_true(all(is.na(cp[c(100:103, 1150:1200), ])))
  expect_identical(cp[-c(100:103, 1150:1200), called], asy_m(out, "copy_A")[-c(100:103, 1150:1200), called])
})

test_that("create_sce stores the flags of the cells that have them when a cell has none (fewer than 100 fragments)", {
  bins <- sim_bins(n_chr = 1, chr_len = 20e6)                             # 40 bins
  fl <- seq_len(40) %in% c(3, 30:32)
  cell <- function(id, flags = TRUE) {
    d <- bins; d$uncorrected.reads <- 100; d$reads <- ifelse(fl, 0, 250); d$ubh_tx <- d$reads
    d$est_ploidy <- 2; d$Bin.Coverage <- 0.1; d$Bin.Quality <- 1
    d$cell_id <- id; d$bam_file <- NA; d$bedpe_file <- paste0(id, ".bedpe.gz")
    if (flags) d$reads_filtered <- fl else { d$reads <- NA_real_; d$ubh_tx <- NA_real_; d$uncorrected.reads <- NA_real_ }
    d
  }
  sce <- Songbird:::create_sce(list(cell("a"), cell("b", flags = FALSE), cell("c")))
  expect_identical(SummarizedExperiment::rowData(sce)$reads_filtered, fl)
  expect_false("reads_filtered" %in% SummarizedExperiment::assayNames(sce))
  # an early return of estimate.ploidy gives a column of NA flags: the same
  e <- cell("b", flags = FALSE); e$reads_filtered <- NA
  sce2 <- Songbird:::create_sce(list(cell("a"), e, cell("c")))
  expect_identical(SummarizedExperiment::rowData(sce2)$reads_filtered, fl)
  # flags that differ between the cells with flags: an assay, the cell without flags gets none
  c3 <- cell("c"); c3$reads_filtered <- seq_len(40) %in% 3
  sce3 <- Songbird:::create_sce(list(cell("a"), cell("b", flags = FALSE), c3))
  A <- unname(as.matrix(SummarizedExperiment::assay(sce3, "reads_filtered")))
  expect_identical(A[, 1], fl); expect_identical(A[, 2], rep(FALSE, 40)); expect_identical(A[, 3], seq_len(40) %in% 3)
  # no cell with flags: none stored, as before
  expect_null(SummarizedExperiment::rowData(Songbird:::create_sce(list(cell("b", flags = FALSE))))$reads_filtered)
})

test_that("plot_cell stops on an unknown or repeated cell name, with or without flags", {
  x <- flag_bins(default_sce(), c(41:45))
  expect_error(plot_cell(x, "no_such_cell", return_plot = TRUE), "is not in the object")
  y <- x; colnames(y)[2] <- "cell1"
  expect_error(plot_cell(y, "cell1", return_plot = TRUE), "more than once")
  expect_error(plot_cell(default_sce(), "no_such_cell", return_plot = TRUE), "is not in the object")
})
