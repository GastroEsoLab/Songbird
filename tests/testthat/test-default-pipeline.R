# The default pipeline of 1.15.0: ploidy_correction(method = "excess") -> copyCall(anchor = "excess").
# Synthetic data only (default_sce() in helper-excess.R).
# 1.18.0: the default method of ploidy_correction is the block model (test-block-model.R), so every call below
# that means the estimator of 1.15.0 to 1.17.0 names it: method = "excess".

test_that("the default ploidy_correction runs cell_excess_A and writes the columns that copyCall and the QC read", {
  raw <- default_sce(run = FALSE)
  # 1.18.0: without a method the block model runs, and it needs a calibration factor g (its default 1 is not used)
  expect_error(ploidy_correction(raw, min_fragments = 1e4, n_cpu = 1), "block model needs the calibration factor g")
  out <- ploidy_correction(raw, method = "excess", g = 0.97, min_fragments = 1e4, n_cpu = 1)
  expect_equal(out$ploidy_source, c("excess", "excess", "excess", "excess", "too_shallow"))
  expect_equal(out$corr.ploidy, out$scale_ploidy)
  expect_true(is.na(out$corr.ploidy[5]))
  expect_equal(out$scale_k[1:4], c(2, 4, 2, 3))
  expect_true(all(out$overlap_g == 0.97))
  expect_true(all(out$overlap_fragments[1:4] > 1e5) && out$overlap_fragments[5] < 1e4)
  # 1.18.0: min_fragments = NULL is still 300,000 for this method (100,000 is for the block model only): the cells
  # here have fewer, so without the explicit limit none is fitted
  expect_null(formals(ploidy_correction)$min_fragments)
  expect_true(all(out$overlap_fragments < 3e5))
  expect_equal(ploidy_correction(raw, method = "excess", g = 0.97, n_cpu = 1)$ploidy_source, rep("too_shallow", 5))
  expect_true(all(is.na(out$wgd)))
  # nothing of the old estimate, no clustering
  expect_false("hmm_cn" %in% SummarizedExperiment::assayNames(out))
  expect_null(out$hmm_ploidy); expect_null(out$F_cell); expect_null(out$pc_groups); expect_null(out$hmm_source)
  # the same numbers as cell_excess_A called directly
  direct <- cell_excess_A(raw, g = 0.97, min_fragments = 1e4)
  expect_identical(out$A_cell, direct$A_cell)
  expect_identical(SummarizedExperiment::assay(out, "copy_A"), SummarizedExperiment::assay(direct, "copy_A"))
  # arguments of cell_excess_A go through; the ones that ploidy_correction owns are refused
  one <- ploidy_correction(raw, method = "excess", g = 0.97, min_fragments = 1e4, n_cpu = 1,
                           excess_args = list(states_max = 1L))
  expect_equal(one$scale_k[1:4], rep(1, 4))
  expect_equal(S4Vectors::metadata(out)$ploidy_method, "excess")
  expect_equal(S4Vectors::metadata(out)$ploidy_model, "cell")     # 1.18.0: which model of the family ran
  expect_error(ploidy_correction(raw, method = "excess", excess_args = list(g = 1)), "excess_args")
  expect_error(ploidy_correction(raw, method = "excess", excess_args = list(3)), "excess_args")
  # a cell that fails for another reason than depth is "no_estimate"
  na_g <- ploidy_correction(raw, method = "excess", g = c(0.97, NA, 0.97, 0.97, 0.97), min_fragments = 1e4, n_cpu = 1)
  expect_equal(na_g$ploidy_source[c(2, 5)], c("no_estimate", "too_shallow"))
})

test_that("the default copyCall delivers copy_A, and no call for a cell without an estimate", {
  out <- default_sce()
  cp <- SummarizedExperiment::assay(out, "copy"); cA <- SummarizedExperiment::assay(out, "copy_A")
  expect_equal(out$copy_anchor, c("excess", "excess", "excess", "excess", "none"))
  expect_identical(cp[, 1:4], cA[, 1:4])
  expect_true(all(is.na(cp[, 5])))
  truth <- default_profiles()
  for (j in 1:4) expect_equal(as.numeric(cp[, j]), truth[[j]])
  expect_true(all(is.finite(out$bin_noise)))
  # the search over modal states runs only on request, and then only for the cell without an estimate
  fb <- copyCall(default_sce(run = FALSE) |> ploidy_correction(method = "excess", g = 0.97, min_fragments = 1e4, n_cpu = 1),
                 n_cpu = 1, fallback = "peak")
  expect_equal(fb$copy_anchor, c("excess", "excess", "excess", "excess", "peak"))
  expect_identical(SummarizedExperiment::assay(fb, "copy")[, 1:4], cA[, 1:4])
  expect_true(all(is.finite(SummarizedExperiment::assay(fb, "copy")[, 5])))
})

test_that("the copy numbers of the default pipeline are not searched: sanitize_ploidy and detect_wgd are never called", {
  called <- character(0)
  local_mocked_bindings(sanitize_ploidy = function(...) { called <<- c(called, "sanitize_ploidy"); 2:8 },
                        detect_wgd = function(...) { called <<- c(called, "detect_wgd"); FALSE },
                        identify_subclones = function(sbird_sce, ...) { called <<- c(called, "identify_subclones"); sbird_sce })
  out <- default_sce()
  expect_length(called, 0)
  expect_equal(out$copy_anchor[5], "none")
})

test_that("copyCall follows the estimate that ploidy_correction ran last", {
  raw <- default_sce(run = FALSE)
  both <- suppressMessages(overlap_hmm(raw, g = 0.97, min_fragments = 1e4, min_fragments_pooled = 5e3, n_cpu = 1))
  expect_true("hmm" %in% both$ploidy_source)
  both <- ploidy_correction(both, method = "excess", g = 0.97, min_fragments = 1e4, n_cpu = 1)
  # the source of the HMM run is kept for the comparison of the two estimates
  expect_true("hmm" %in% both$hmm_source)
  expect_equal(both$ploidy_source[1:4], rep("excess", 4))
  cc <- suppressMessages(copyCall(both, n_cpu = 1))
  expect_equal(cc$copy_anchor[1:4], rep("excess", 4))
  expect_identical(SummarizedExperiment::assay(cc, "copy")[, 1:4], SummarizedExperiment::assay(cc, "copy_A")[, 1:4])
  # the old estimate on request: its source and its anchor
  old <- suppressMessages(ploidy_correction(both, g = 0.97, min_fragments = 1e4, min_fragments_pooled = 5e3, n_cpu = 1,
                                            method = "overlap"))
  expect_true(all(old$ploidy_source %in% c("hmm", "pooled_ratio", "too_shallow", "above_range")))
  co <- suppressMessages(copyCall(old, n_cpu = 1))
  expect_true(all(co$copy_anchor %in% c("hmm", "none")))
  # anchors that the object cannot serve are errors
  expect_error(copyCall(default_sce(), n_cpu = 1, anchor = "hmm"), "hmm_cn")
  noA <- old; SummarizedExperiment::assay(noA, "copy_A") <- NULL
  expect_error(copyCall(noA, n_cpu = 1, anchor = "excess"), "copy_A")
})

test_that("ploidy_correction never chooses the window method by itself, and cell_excess_A asks for g", {
  bam_only <- SingleCellExperiment::SingleCellExperiment(assays = list(segmented = matrix(1, 5, 3)))
  expect_error(ploidy_correction(bam_only), "method = \"window\"")
  expect_error(ploidy_correction(bam_only), "default method \"block\" cannot run")   # 1.18.0: the default it names
  expect_error(cell_excess_A(default_sce(run = FALSE)), "needs g")
})

test_that("call_ploidy gives the ploidy that made the calls", {
  out <- default_sce()
  cp <- call_ploidy(out)
  expect_equal(cp$ploidy, out$corr.ploidy)
  expect_equal(cp$called, c(TRUE, TRUE, TRUE, TRUE, FALSE))
  # an object of the old estimate: HMM cells only
  cd <- S4Vectors::DataFrame(hmm_ploidy = c(2, 4, 3), ploidy_source = c("hmm", "pooled_ratio", "hmm"))
  old <- SingleCellExperiment::SingleCellExperiment(assays = list(x = matrix(0, 2, 3)), colData = cd)
  expect_equal(call_ploidy(old)$ploidy, c(2, NA, 3))
  # no source column: every finite value counts
  old$ploidy_source <- NULL
  expect_equal(call_ploidy(old)$ploidy, c(2, 4, 3))
  bare <- SingleCellExperiment::SingleCellExperiment(assays = list(x = matrix(0, 2, 3)))
  expect_true(all(is.na(call_ploidy(bare)$ploidy)))
})

test_that("the estimate that makes the calls is recorded, and runs in another order do not mix the sources (review 1.15.0)", {
  raw <- default_sce(run = FALSE)
  ex <- ploidy_correction(raw, method = "excess", g = 0.97, min_fragments = 1e4, n_cpu = 1)
  # no cell with an estimate: calls are NA, not an error
  none <- ploidy_correction(raw, method = "excess", g = 0.97, min_fragments = 1e9, n_cpu = 1)
  expect_equal(none$ploidy_source, rep("too_shallow", 5))
  expect_equal(copyCall(none, n_cpu = 1)$copy_anchor, rep("none", 5))
  expect_equal(copyCall(none[, 5], n_cpu = 1)$copy_anchor, "none")
  # the overlap HMM run after the default estimate is a second opinion: sources and calls stay
  expect_message(b <- overlap_hmm(ex, g = 0.97, min_fragments = 1e4, min_fragments_pooled = 5e3, n_cpu = 1), "not changed")
  expect_equal(b$ploidy_source, ex$ploidy_source); expect_equal(b$corr.ploidy, ex$corr.ploidy)
  expect_true("hmm" %in% b$hmm_source)
  cb <- suppressMessages(copyCall(b, n_cpu = 1))
  expect_equal(cb$copy_anchor, c(rep("excess", 4), "none"))
  expect_equal(call_ploidy(b)$source[1], "excess")
  # the old anchor on request, on the same object, from hmm_source
  ch <- suppressMessages(copyCall(b, n_cpu = 1, anchor = "hmm"))
  expect_true(all(ch$copy_anchor[b$hmm_source == "hmm"] == "hmm"))
  # overlap -> excess -> overlap: the source of the last HMM run, not of the first
  o1 <- suppressMessages(ploidy_correction(raw, g = 0.97, min_fragments = 1e4, min_fragments_pooled = 5e3, n_cpu = 1, method = "overlap"))
  e2 <- ploidy_correction(o1, method = "excess", g = 0.97, min_fragments = 1e4, n_cpu = 1)
  expect_equal(e2$hmm_source, o1$ploidy_source)
  e3 <- ploidy_correction(ploidy_correction(o1, method = "excess", g = 0.97, min_fragments = 1e9, n_cpu = 1),
                          method = "excess", g = 0.97, min_fragments = 1e4, n_cpu = 1)
  expect_equal(e3$hmm_source, o1$ploidy_source)                 # not overwritten by an all-shallow excess run
  o3 <- suppressMessages(ploidy_correction(e2, g = 0.97, min_fragments = 1e9, min_fragments_pooled = 5e3, n_cpu = 1, method = "overlap"))
  expect_equal(o3$hmm_source, o3$ploidy_source)
  expect_false(any(o3$ploidy_source %in% c("hmm", "excess")))
  expect_equal(S4Vectors::metadata(o3)$ploidy_method, "overlap")
  # cell_excess_A called directly: the anchor on request works; an anchor without cells warns
  d <- cell_excess_A(raw, g = 0.97, min_fragments = 1e4)
  expect_equal(copyCall(d, n_cpu = 1, anchor = "excess")$copy_anchor, c(rep("excess", 4), "none"))
  expect_warning(copyCall(none, n_cpu = 1, anchor = "excess"), "no cell")
  # the window method after the default estimate: its own source, and copyCall asks for the search
  local_mocked_bindings(identify_subclones = function(sbird_sce, ...) {
    SummarizedExperiment::colData(sbird_sce)[["pc_groups"]] <- c(1L, 1L, 1L, 1L, NA); sbird_sce })
  w <- ex; w$est_ploidy <- c(2, 2.1, 2, 2.1, 2); w$total_reads <- 1e6
  w <- suppressWarnings(ploidy_correction(w, method = "window"))
  expect_equal(w$ploidy_source, rep("window", 5))
  expect_true(is.na(w$corr.ploidy[5]))                           # a cell that the clustering left out: no error, no ploidy
  expect_error(copyCall(w, n_cpu = 1), "window")
  expect_equal(copyCall(w, n_cpu = 1, anchor = "peak")$copy_anchor, rep("peak", 5))
})
