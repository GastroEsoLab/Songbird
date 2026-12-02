# Calibration (fit_overlap_g), near-empty bins in the HMM, cell-cycle labels and QC flags (R/overlapQC.R)
# (qc_sce() and flat() are in helper-qc.R)

test_that("fit_overlap_g recovers g from 4-copy cells and ignores the others", {
  cells <- c(lapply(1:6, function(i) flat(4, 100 + i)), lapply(1:6, function(i) flat(2, 200 + i)))
  sce <- ploidy_correction(qc_sce(cells, g_true = 0.98), method = "overlap", n_cpu = 1)
  fit <- fit_overlap_g(sce, k = 4)
  expect_equal(fit$n_cells, 6L)
  expect_lt(abs(fit$g - 0.98), 0.01)
  expect_true(all(fit$cells <= 6))
  # restricted to some cells, and too few cells
  expect_equal(fit_overlap_g(sce, cells = 1:3, k = 4, min_cells = 3)$n_cells, 3L)
  expect_warning(f2 <- fit_overlap_g(sce, cells = 1:2, k = 4), "not fitted")
  expect_true(is.na(f2$g))
  # the g used is recorded
  expect_true(all(ploidy_correction(qc_sce(cells), method = "overlap", g = 0.98, n_cpu = 1)$overlap_g == 0.98))
})

test_that("bins with almost no fragments are left out of the HMM", {
  x <- flat(3, 300)
  sce <- qc_sce(list(x))
  N <- SummarizedExperiment::assay(sce, "overlap_N"); N[451:600, 1] <- 20     # chromosome 4: ~2% of the median
  SummarizedExperiment::assay(sce, "overlap_N") <- N
  E <- SummarizedExperiment::assay(sce, "overlap_E_panel"); E[451:600, 1] <- 0.01
  SummarizedExperiment::assay(sce, "overlap_E_panel") <- E
  out <- ploidy_correction(sce, method = "overlap", n_cpu = 1)
  h <-SummarizedExperiment::assay(out, "hmm_cn")[, 1]
  expect_true(all(is.na(h[451:600])))
  expect_equal(out$hmm_ploidy, 3)
  expect_equal(out$hmm_bins, 450)
})

test_that("lowest_peak takes the lowest clear peak, not single low cells", {
  p <- c(1.4, rep(c(3.9, 4.0, 4.1), 10), rep(c(5.8, 6, 6.2), 18), rep(8, 5))
  expect_lt(abs(lowest_peak(p) - 4), 0.05)
  expect_equal(lowest_peak(rep(2, 5)), 2)
})

test_that("cell_cycle_label finds G1, S and G2 relative to the G1 peak", {
  cells <- c(lapply(1:6, function(i) flat(2, 400 + i)),
             list(list(cn = c(rep(2, 300), rep(4, 300)), seed = 410, n_per_copy = 300, e_per_copy2 = 40)),   # S: 3.0
             lapply(1:3, function(i) flat(4, 420 + i)), list(flat(6, 430)))
  sce <- cell_cycle_label(ploidy_correction(qc_sce(cells), method = "overlap", n_cpu = 1), method = "ploidy")
  expect_equal(unique(sce$cycle_base), 2)
  expect_equal(sce$cycle_label, c(rep("G1", 6), "S", rep("G2", 3), ">G2"))
  s <- ploidy_summary(sce, by = "cycle_label")
  expect_equal(s$cells[s$cycle_label == "G2"], 3L)
  expect_equal(s$hmm_ploidy_median[s$cycle_label == "G1"], 2)
})

test_that("overlap_qc flags a lost chromosome, an odd karyotype and depth that disagrees with the HMM", {
  cells <- lapply(1:5, function(i) flat(3, 500 + i))
  odd <- flat(3, 510)
  odd$cn <- c(rep(3, 150), rep(2, 150), rep(3, 150), rep(2, 150))    # what the overlaps say
  cells <- c(cells, list(odd))
  sce <- ploidy_correction(qc_sce(cells), method = "overlap", n_cpu = 1)
  # like HEK-1 cell_069: read depth puts chromosome 2 at 1 copy (overlaps: 2) and has lost chromosome 4
  depth <- c(rep(3, 150), rep(1, 150), rep(3, 150), rep(0.05, 150))
  R <- SummarizedExperiment::assay(sce, "reads"); R[, 6] <- depth
  S <- SummarizedExperiment::assay(sce, "segmented"); S[, 6] <- depth
  SummarizedExperiment::assay(sce, "reads") <- R
  SummarizedExperiment::assay(sce, "segmented") <- S
  sce <- overlap_qc(sce)
  expect_equal(sce$qc_pass, c(rep(TRUE, 5), FALSE))
  expect_true(sce$qc_missing_chromosome[6])
  expect_true(sce$qc_karyotype[6])
  expect_true(sce$qc_depth_vs_hmm[6])
  expect_false(any(sce$qc_top_state))
  expect_equal(sce$qc_unidentified_frac, rep(0, 6))
})

test_that("overlap_qc: qc_unidentified_frac, and qc_above_range for too few identified bins and pooled cells above 9", {
  cells <- list(flat(2, 701), flat(12, 702), flat(10, 703, n_per_copy = 25))   # cell 3: 150,000 fragments
  sce <- ploidy_correction(qc_sce(cells), method = "overlap", n_cpu = 1)
  expect_equal(sce$ploidy_source, c("hmm", "above_range", "above_range"))
  expect_true(all(is.finite(sce$pooled_ploidy)))         # reasons (b) and (c), not r/g >= 1
  expect_gt(sce$pooled_ploidy[3], 9)
  q <- overlap_qc(copyCall(sce, n_cpu = 1), adjacency = FALSE)
  expect_equal(q$qc_above_range, c(FALSE, TRUE, TRUE))
  expect_equal(q$qc_shallow, c(FALSE, FALSE, FALSE))
  expect_equal(q$qc_pass[2:3], c(FALSE, FALSE))
  expect_equal(q$qc_unidentified_frac, sce$hmm_unidentified_frac)
  expect_equal(q$qc_unidentified_frac[1], 0)
  expect_gt(q$qc_unidentified_frac[2], 0.9)
  # an object from 1.8.0 (no hmm_max_identified_state): NA, with a message; the flags do not change
  old <- q
  old$hmm_max_identified_state <- NULL
  expect_message(o2 <- overlap_qc(old, adjacency = FALSE), "hmm_max_identified_state is missing")
  expect_true(all(is.na(o2$qc_unidentified_frac)))
  expect_equal(o2$qc_above_range, q$qc_above_range)
  expect_equal(o2$qc_pass, q$qc_pass)
})

# ---- 1.15.0: objects of the default pipeline (ploidy_correction method "excess"; default_sce() of helper-excess.R)

# the columns and assays that labels and QC must not change
calls_of <- function(sce) {
  cd <- as.data.frame(SummarizedExperiment::colData(sce))
  list(cd = cd[, intersect(c("corr.ploidy", "ploidy_source", "scale_ploidy", "scale_k", "scale_rpcn", "A_cell",
                             "A_status", "hmm_ploidy", "hmm_source"), names(cd)), drop = FALSE],
       copy = SummarizedExperiment::assay(sce, "copy"), copy_A = SummarizedExperiment::assay(sce, "copy_A"))
}

test_that("cell_cycle_label and ploidy_summary read the ploidy that made the calls (1.15.0)", {
  sce <- default_sce()
  expect_false("hmm_ploidy" %in% names(SummarizedExperiment::colData(sce)))
  lab <- cell_cycle_label(sce, method = "ploidy")
  # base: the lowest peak of the four called cells; the cell without a call gets NA
  expect_equal(unique(lab$cycle_base), sce$corr.ploidy[1])
  expect_equal(lab$cycle_ratio, sce$corr.ploidy / sce$corr.ploidy[1])
  expect_equal(lab$cycle_label[c(1, 3)], c("G1", "G1"))
  expect_false(anyNA(lab$cycle_label[1:4]))
  expect_true(is.na(lab$cycle_label[5]) && is.na(lab$cycle_ratio[5]))
  expect_identical(calls_of(lab), calls_of(sce))
  s <- ploidy_summary(lab, by = "ploidy_source")
  expect_equal(s$cells, c(4L, 1L))
  expect_equal(s$ploidy_cells, c(4L, 0L))
  expect_equal(s$ploidy_median[1], stats::median(sce$corr.ploidy[1:4]))
  expect_true(is.na(s$ploidy_median[2]))
  expect_true(is.finite(s$copy_mean_median[1]) && is.na(s$copy_mean_median[2]))
  expect_false(any(grepl("^hmm_", names(s))))
  # a cell with a ploidy but a source without calls does not count
  odd <- sce; odd$ploidy_source[2] <- "no_estimate"
  expect_true(is.na(cell_cycle_label(odd, method = "ploidy")$cycle_label[2]))
  expect_equal(ploidy_summary(odd, by = "ploidy_source")$ploidy_cells, c(3L, 0L, 0L))
  # an object of the overlap HMM: the new columns hold the same numbers for the HMM cells, the old ones stay
  old <- cell_cycle_label(ploidy_correction(qc_sce(c(lapply(1:6, function(i) flat(2, 400 + i)),
                                                    lapply(1:3, function(i) flat(4, 420 + i)))),
                                            method = "overlap", n_cpu = 1), method = "ploidy")
  so <- ploidy_summary(old, by = "cycle_label")
  expect_equal(so$ploidy_median, so$hmm_ploidy_median)
  expect_equal(so$ploidy_cells, so$cells)
})

test_that("overlap_qc runs without the HMM assay: its three HMM checks are NA, the others are made (1.15.0)", {
  sce <- default_sce()
  SummarizedExperiment::rowData(sce)$overlap_use <- TRUE
  expect_false("hmm_cn" %in% SummarizedExperiment::assayNames(sce))
  expect_silent(q <- overlap_qc(sce))
  for (v in c("qc_top_state", "qc_depth_vs_hmm", "qc_above_range", "qc_top_state_frac", "qc_unidentified_frac",
              "qc_depth_hmm_dev")) expect_true(all(is.na(q[[v]])), info = v)
  expect_type(q$qc_top_state, "logical")
  # shallow = no call from the default estimate
  expect_equal(q$qc_shallow, c(FALSE, FALSE, FALSE, FALSE, TRUE))
  expect_false(anyNA(q$qc_karyotype)); expect_false(anyNA(q$qc_missing_chromosome))
  expect_true(all(is.finite(q$qc_karyotype_dev)) && all(is.finite(q$qc_min_chr_depth)))
  expect_equal(q$qc_pass, c(TRUE, TRUE, TRUE, TRUE, FALSE))        # NA flags count as not set
  expect_identical(calls_of(q), calls_of(sce))
  # "no_estimate" is shallow too; a lost chromosome is found from the reads alone
  ne <- sce; ne$ploidy_source[4] <- "no_estimate"
  R <- SummarizedExperiment::assay(ne, "reads"); R[901:1200, 1] <- R[901:1200, 1] * 0.05
  SummarizedExperiment::assay(ne, "reads") <- R
  q2 <- overlap_qc(ne)
  expect_equal(q2$qc_shallow, c(FALSE, FALSE, FALSE, TRUE, TRUE))
  expect_equal(q2$qc_missing_chromosome, c(TRUE, FALSE, FALSE, FALSE, FALSE))
  expect_equal(q2$qc_pass, c(FALSE, TRUE, TRUE, FALSE, FALSE))
  # an object before ploidy_correction: a clear error instead of a missing-assay error
  raw <- default_sce(run = FALSE)
  expect_error(overlap_qc(raw), "ploidy_source")
})

test_that("overlap_qc on an object with both estimates: HMM checks from the HMM run, shallow from the calls (1.15.0)", {
  cells <- list(flat(2, 701), flat(12, 702), flat(3, 703), flat(3, 704))
  old <- ploidy_correction(qc_sce(cells), method = "overlap", n_cpu = 1)
  expect_equal(old$ploidy_source, c("hmm", "above_range", "hmm", "hmm"))
  qo <- overlap_qc(old, adjacency = FALSE)
  both <- ploidy_correction(old, method = "excess", g = 1, min_fragments = 1e4, n_cpu = 1)   # 1.18.0: by name
  expect_equal(both$hmm_source, old$ploidy_source)
  expect_true(all(both$ploidy_source %in% c("excess", "no_estimate", "too_shallow")))
  qb <- overlap_qc(both, adjacency = FALSE)
  for (v in c("qc_top_state", "qc_depth_vs_hmm", "qc_above_range", "qc_karyotype", "qc_missing_chromosome",
              "qc_top_state_frac", "qc_unidentified_frac", "qc_depth_hmm_dev")) expect_identical(qb[[v]], qo[[v]], info = v)
  expect_equal(qb$qc_above_range, c(FALSE, TRUE, FALSE, FALSE))     # read from hmm_source
  expect_equal(qb$qc_shallow, !(both$ploidy_source %in% "excess"))
  expect_identical(qb$corr.ploidy, both$corr.ploidy)
  expect_identical(qb$hmm_ploidy, both$hmm_ploidy)
  # review of 1.15.0 (Q3): the HMM flags are a second opinion here and do not fail qc_pass
  expect_equal(qb$qc_pass, !(qb$qc_karyotype | qb$qc_missing_chromosome | qb$qc_shallow))
  hf <- qb; SummarizedExperiment::assay(hf, "hmm_cn")[, 3] <- 12   # top state in every bin of cell 3
  hq <- overlap_qc(hf, adjacency = FALSE)
  expect_true(hq$qc_top_state[3])
  expect_equal(hq$qc_pass, qb$qc_pass)
  # ... and a cell without a copy call does not pass, whatever its flags
  cc <- copyCall(both, n_cpu = 1)
  nc <- cc; nc$copy_anchor[1] <- "none"
  expect_equal(overlap_qc(nc, adjacency = FALSE)$qc_pass[1], FALSE)
  expect_equal(overlap_qc(cc, adjacency = FALSE)$qc_pass, qb$qc_pass & cc$copy_anchor != "none")
  # fit_overlap_g reads the source of the HMM run, not the source of the calls
  expect_warning(f <- fit_overlap_g(both, k = 3, min_cells = 5), "only 2 control cell")
  expect_equal(f$cells, 3:4)
})

test_that("overlap_qc: the stale-source sequence and the no-call rule with the overlap HMM (1.15.0, review Q3)", {
  cells <- list(flat(2, 701), flat(6, 702), flat(3, 703), flat(3, 704))
  s <- ploidy_correction(qc_sce(cells), method = "overlap", n_cpu = 1)
  expect_equal(s$ploidy_source, rep("hmm", 4))
  s <- ploidy_correction(s, method = "excess", g = 1, min_fragments = 1e4, n_cpu = 1)        # 1.18.0: by name
  s <- copyCall(ploidy_correction(s, method = "overlap", max_identified_state = 3, n_cpu = 1), n_cpu = 1)
  expect_equal(s$ploidy_source[2], "above_range")
  expect_equal(s$copy_anchor[2], "none")
  q <- overlap_qc(s, adjacency = FALSE)
  expect_true(q$qc_above_range[2])
  expect_false(q$qc_pass[2])
  # an HMM cell that could not set a scale (copy_anchor "none", source "hmm") does not pass
  h <- s; h$copy_anchor[1] <- "none"
  qh <- overlap_qc(h, adjacency = FALSE)
  expect_false(qh$qc_above_range[1]); expect_false(qh$qc_shallow[1]); expect_false(qh$qc_pass[1])
})

test_that("overlap_qc and the labels on an object of method 'window' (1.15.0)", {
  sce <- default_sce()
  SummarizedExperiment::rowData(sce)$overlap_use <- TRUE
  w <- sce; w$ploidy_source <- "window"; w$corr.ploidy <- c(2, 4, 2, NA, 3)
  S4Vectors::metadata(w)$ploidy_method <- "window"
  q <- overlap_qc(w)
  expect_equal(q$qc_shallow, c(FALSE, FALSE, FALSE, TRUE, FALSE))     # shallow = no ploidy from that method
  lab <- cell_cycle_label(w, method = "ploidy")
  expect_equal(lab$cycle_ratio, c(1, 2, 1, NA, 1.5))
  expect_equal(ploidy_summary(w, by = "ploidy_source")$ploidy_cells, 4L)
  # the HMM run after the default estimate as a second opinion: labels and summary follow the calls
  b <- sce; b$hmm_source <- "hmm"; b$hmm_ploidy <- 7
  expect_identical(cell_cycle_label(b, method = "ploidy")$cycle_ratio, cell_cycle_label(sce, method = "ploidy")$cycle_ratio)
  sb <- ploidy_summary(b, by = "ploidy_source")
  expect_equal(sb$ploidy_median, ploidy_summary(sce, by = "ploidy_source")$ploidy_median)
  expect_equal(sb$hmm_ploidy_median, c(7, 7))
})
