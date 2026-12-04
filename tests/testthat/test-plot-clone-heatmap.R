# 1.21.1: plot_clone_heatmap (R/plotCloneHeatmap.R), the row annotation shared with plot_cn_heatmaps
# (cell_state_annotation) and the chromosome names of plot_heatmap. Synthetic data only; profile_sce() is in
# helper-synthetic.R.

# 9 cells: clones 1 and 2 and clone 0, one cell without a call (cell8) and one without a clone (cell9)
clone_sce <- function() {
  prof <- c(rep(list(c(rep(2, 150), rep(3, 150))), 4), rep(list(c(rep(4, 100), rep(2, 200))), 3), list(rep(2, 300)),
            list(rep(2, 300)))
  sce <- profile_sce(prof)
  SummarizedExperiment::assay(sce, "copy")[, 8] <- NA
  sce$subclone <- c(1L, 1L, 1L, 1L, 2L, 2L, 2L, 0L, NA)
  sce$cycle_label <- c("G1", "G1", "S", "G2", "G1", "between", "G1", "G1", "G1")
  sce$qc_overall <- c("pass", "warn", "pass", "pass", "pass", "pass", "fail", "pass", "pass")
  sce$qc_pass <- c(TRUE, TRUE, TRUE, FALSE, TRUE, TRUE, FALSE, TRUE, TRUE)
  sce$ploidy_source <- "excess"
  sce
}

# runs expr with ComplexHeatmap::draw replaced by a recorder; returns the recorded calls
capture_draw <- function(expr) {
  rec <- list()
  testthat::with_mocked_bindings(expr,
    draw = function(object, ...) { rec[[length(rec) + 1L]] <<- c(list(object = object), list(...)); invisible(object) },
    .package = "ComplexHeatmap")
  rec
}

test_that("plot_clone_heatmap selects the cells by quality and cycle label, in all four combinations", {
  sce <- clone_sce()
  f <- withr::local_tempfile(fileext = ".pdf")
  all_cells <- plot_clone_heatmap(sce, f)
  expect_gt(file.size(f), 5000)
  expect_setequal(all_cells, paste0("cell", 1:7))                          # no call (8) and no clone (9) left out
  expect_setequal(plot_clone_heatmap(sce, f, high_quality = TRUE), paste0("cell", c(1, 3, 4, 5, 6)))
  expect_setequal(plot_clone_heatmap(sce, f, g1_only = TRUE), paste0("cell", c(1, 2, 5, 7)))
  expect_setequal(plot_clone_heatmap(sce, f, high_quality = TRUE, g1_only = TRUE), paste0("cell", c(1, 5)))
  # rows grouped by clone, in clone order
  expect_equal(sce$subclone[match(all_cells, colnames(sce))], c(1L, 1L, 1L, 1L, 2L, 2L, 2L))
  # an empty selection gives a page that says so
  sce$cycle_label <- "S"
  expect_identical(plot_clone_heatmap(sce, f, g1_only = TRUE), character(0))
  expect_gt(file.size(f), 1000)
})

test_that("plot_clone_heatmap shows the chromosome names, the clones and the QC and cell-state annotation", {
  sce <- clone_sce()
  sce$subclone[8] <- 0L; SummarizedExperiment::assay(sce, "copy")[, 8] <- 2      # a called cell in clone 0
  rec <- capture_draw(plot_clone_heatmap(sce, high_quality = FALSE))
  expect_length(rec, 1)
  ht <- rec[[1]]$object
  expect_identical(levels(ht@matrix_param$column_split[[1]]), c("1\n", "\n2", "3\n"))   # one title per chromosome
  expect_identical(ht@column_title, character(0))                                      # not replaced by the title
  expect_match(rec[[1]]$column_title, "copy number by clone: 8 cells")
  expect_identical(levels(ht@matrix_param$row_split[[1]]), c("0: fits\nno clone\n(1)", "clone 1\n(4)", "clone 2\n(3)"))
  ann <- ht@left_annotation
  expect_identical(names(ann@anno_list), c("cycle", "source", "qc_pass", "qc_overall"))
  rec2 <- capture_draw(plot_clone_heatmap(sce, plot_title = "my title"))
  expect_identical(rec2[[1]]$column_title, "my title\n8 cells (all QC verdicts; all cell-cycle labels)")
})

test_that("plot_clone_heatmap stops on a missing column or a bad switch", {
  sce <- clone_sce()
  expect_error(plot_clone_heatmap(sce, high_quality = NA), "TRUE or FALSE")
  expect_error(plot_clone_heatmap(sce, g1_only = "yes"), "TRUE or FALSE")
  expect_error(plot_clone_heatmap(sce, clone = "nope"), "needs colData nope")
  sce$qc_overall <- NULL; sce$cycle_label <- NULL
  expect_error(plot_clone_heatmap(sce, high_quality = TRUE), "needs colData qc_overall")
  expect_error(plot_clone_heatmap(sce, g1_only = TRUE), "needs colData cycle_label")
})

test_that("plot_cn_heatmaps keeps its annotation (shared helper) and plot_heatmap keeps the chromosome names under a title", {
  sce <- clone_sce()
  ann <- Songbird:::cell_state_annotation(as.data.frame(SummarizedExperiment::colData(sce)))
  expect_identical(names(ann@anno_list), c("cycle", "source", "qc_pass"))               # no verdict by default
  expect_null(Songbird:::cell_state_annotation(data.frame(x = 1)))
  # plot_heatmap drawn with a title: the chromosome names stay, the title goes to draw()
  rec <- capture_draw(plot_heatmap(sce[, 1:7], "copy", plot_title = "T", use_raster = FALSE))
  expect_identical(rec[[1]]$object@column_title, character(0))                          # NULL would hide the names
  expect_identical(levels(rec[[1]]$object@matrix_param$column_split[[1]])[1:3], c("1\n", "\n2", "3\n"))
  expect_identical(rec[[1]]$column_title, "T")
  # returned without a title: the chromosome names are kept (before 1.21.1 there were none)
  expect_identical(plot_heatmap(sce[, 1:7], "copy", return = TRUE)@column_title, character(0))
  # returned: the title is the column title, as before
  expect_identical(plot_heatmap(sce[, 1:7], "copy", plot_title = "T", return = TRUE)@column_title, "T")
})
