# Per-cell offset F from the modal state (1.9.0, design R2): cell_offset_F, overlap_hmm(F = "cell") and its passes,
# the g = 1 warning, and cell_overlap_summary / ploidy_call with the per-cell F. Synthetic data only.
#
# Synthetic wells: 8 chromosomes x 300 bins. A well holds N cells with k own copies per bin in all (k = 2 diploid,
# 4 G2, 6 for three diploid cells) and N F foreign copies. Fragments per bin 150 (k + N F); expected overlap count
# E = e2 ((k + N F)/2)^2 x a lognormal bin effect (E grows with the square of the fragments; e2 = 30 at 2 copies
# gives about 36,000 overlapping pairs in a diploid cell); C ~ Poisson(g (k + N F - 1)/(k + N F) E) with g = 0.97,
# given exactly. The aneuploid cell is modal 3 (65% of bins) with arms at 2 (22.5%) and 4 (12.5%).

cof_aneu <- function() {
  k <- rep(3, 2400)
  k[1:120] <- 2          # chr1 p-arm
  k[451:600] <- 4        # chr2 q-arm
  k[901:1200] <- 2       # chr4
  k[1501:1650] <- 4      # chr6 p-arm
  k[2101:2220] <- 2      # chr8 p-arm
  k
}
cof_well <- function(k, F, seed, N = 1) list(k = if (length(k) == 1) rep(k, 2400) else k, F = F, N = N, seed = seed)
cof_sce <- function(wells, g_true = 0.97, e2 = 30, n_per_copy = 150) {
  nb <- 2400
  bin_eff <- withr::with_seed(1, exp(stats::rnorm(nb, 0, 0.3)))
  mk <- function(f) do.call(cbind, lapply(wells, f))
  tot <- function(x) x$k + x$N * x$F
  Ef <- function(x) e2 * (tot(x) / 2)^2 * bin_eff
  E <- mk(Ef)
  C <- mk(function(x) withr::with_seed(x$seed, stats::rpois(nb, g_true * (tot(x) - 1) / tot(x) * Ef(x))))
  N <- mk(function(x) n_per_copy * tot(x))
  S <- mk(function(x) withr::with_seed(x$seed + 1, tot(x) * 100 * exp(stats::rnorm(nb, 0, 0.03))))
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(
    overlap_N = N, overlap_C = C, overlap_E_panel = E, overlap_E_mask = E, segmented = S))
  SummarizedExperiment::rowData(sce)$chr <- rep(as.character(1:8), each = 300)
  SummarizedExperiment::rowData(sce)$overlap_bin_set <- TRUE
  colnames(sce) <- names(wells)
  sce$n_cells <- vapply(wells, function(x) x$N, 1)
  sce
}
# diploid, aneuploid and G2 cells, each at F = 0, 0.17 and 0.45
cof_grid <- function(seed0) {
  w <- list()
  for (Fp in c(0, 0.17, 0.45)) {
    i <- length(w)
    w[[sprintf("dip_%.2f", Fp)]] <- cof_well(2, Fp, seed0 + i + 1)
    w[[sprintf("aneu_%.2f", Fp)]] <- cof_well(cof_aneu(), Fp, seed0 + i + 2)
    w[[sprintf("G2_%.2f", Fp)]] <- cof_well(4, Fp, seed0 + i + 3)
  }
  w
}

test_that("cell_offset_F recovers a planted F from the modal-state bins (diploid, aneuploid, G2)", {
  wells <- cof_grid(200)
  sce <- cof_sce(wells)
  k <- vapply(wells, function(x) x$k, numeric(2400))
  SummarizedExperiment::assay(sce, "hmm_cn", withDimnames = FALSE) <- k    # every bin labelled with its own copies
  out <- cell_offset_F(sce, g = 0.97)
  Ft <- vapply(wells, function(x) x$F, 1)
  expect_true(all(abs(out$F_cell - Ft) < 3 * out$F_cell_se))
  expect_equal(out$F_status, rep("ok", 9))
  expect_true(all(out$F_reliable))
  expect_equal(out$F_modal_state, rep(c(2L, 3L, 4L), 3))
  expect_equal(out$F_modal_hmm_state, rep(c(2L, 3L, 4L), 3))
  expect_equal(out$F_modal_bins, rep(c(2400L, 1560L, 2400L), 3))
  expect_equal(out$F_modal_share, rep(c(1, 0.65, 1), 3))
  # by hand, the aneuploid cell at F = 0.45
  C <- SummarizedExperiment::assay(sce, "overlap_C"); E <- SummarizedExperiment::assay(sce, "overlap_E_panel")
  m <- k[, 8] == 3
  Cm <- sum(C[m, 8]); K <- 1 / (1 - Cm / sum(E[m, 8]) / 0.97)
  expect_equal(out$F_modal_C[8], Cm)
  expect_equal(out$F_modal_K[8], K)
  expect_equal(out$F_cell[8], K - 3)
  expect_equal(out$F_cell_se[8], K * (K - 1) / sqrt(Cm))
  # the SE is the Poisson SE: about 0.012 for a diploid cell, 0.027 for G2
  expect_lt(max(out$F_cell_se[c(1, 4, 7)]), 0.015)
  md <- S4Vectors::metadata(out)$cell_offset_F
  expect_equal(md$run_by, "cell_offset_F")
  expect_equal(md$g, 0.97)
  expect_equal(md$F_window, c(-0.1, 0.9))
  expect_equal(c(md$F_max, md$min_modal_bins, md$max_identified_state), c(0.6, 50, 9))
})

test_that("cell_offset_F: the window edges, an unreliable F, a 3-cell well, and the settings", {
  wells <- list(dip_m0.05 = cof_well(2, -0.05, 301), dip_0.70 = cof_well(2, 0.70, 302),
                dip_0.95 = cof_well(2, 0.95, 303), well3_0.17 = cof_well(6, 0.17, 304, N = 3))
  sce <- cof_sce(wells)
  k <- vapply(wells, function(x) x$k, numeric(2400))
  SummarizedExperiment::assay(sce, "hmm_cn", withDimnames = FALSE) <- k
  out <- cell_offset_F(sce, g = 0.97, cells_per_well = "n_cells")
  # F = -0.05 at the bottom of the window: -0.05 at k = 2
  expect_lt(abs(out$F_cell[1] + 0.05), 3 * out$F_cell_se[1])
  expect_equal(out$F_modal_state[1], 2L)
  expect_equal(out$F_status[1], "ok")
  # F = 0.7 > F_max: unreliable (the estimate is kept)
  expect_lt(abs(out$F_cell[2] - 0.7), 3 * out$F_cell_se[2])
  expect_equal(out$F_status[2], "unreliable")
  expect_false(out$F_reliable[2])
  # F = 0.95 wraps to -0.05 at k + 1 (the documented limit of the one-copy window)
  expect_lt(abs(out$F_cell[3] + 0.05), 3 * out$F_cell_se[3])
  expect_equal(out$F_modal_state[3], 3L)
  expect_equal(out$F_modal_hmm_state[3], 2L)
  expect_equal(out$F_status[3], "ok")
  # a 3-cell well with F = 0.17 per cell: well offset 0.51 above 6 own copies, F_cell = 0.51 / 3
  expect_lt(abs(out$F_cell[4] - 0.17), 3 * out$F_cell_se[4])
  expect_equal(out$F_modal_state[4], 6L)
  expect_equal(out$F_cell_se[4], out$F_modal_K[4] * (out$F_modal_K[4] - 1) / sqrt(out$F_modal_C[4]) / 3)
  # read as one cell, the same well is 0.51 (unreliable only above 0.6)
  one <- cell_offset_F(sce[, 4], g = 0.97)
  expect_equal(one$F_cell, 3 * out$F_cell[4])
  # a narrower window is an error; the window may move
  expect_error(cell_offset_F(sce, g = 0.97, F_window = c(0, 0.9)), "one copy apart")
  sh <- cell_offset_F(sce, g = 0.97, cells_per_well = "n_cells", F_window = c(-0.2, 0.8))
  expect_equal(sh$F_cell[c(1, 2, 4)], out$F_cell[c(1, 2, 4)])
  expect_equal(sh$F_modal_state[2], 2L)                                       # 0.70 stays in [-0.2, 0.8)
  # F_max, min_modal_bins, N not usable
  expect_equal(cell_offset_F(sce, g = 0.97, cells_per_well = "n_cells", F_max = 0.8)$F_status[2], "ok")
  few <- cell_offset_F(sce, g = 0.97, min_modal_bins = 2401)
  expect_equal(few$F_status, rep("no_estimate", 4))
  expect_true(all(is.na(few$F_cell)) && !any(few$F_reliable))
  expect_equal(few$F_modal_bins, rep(2400L, 4))
  expect_equal(few$F_modal_hmm_state, c(2L, 2L, 2L, 6L))
  na_n <- cell_offset_F(sce, g = 0.97, cells_per_well = c(1, 1, 1, NA))
  expect_equal(na_n$F_status[4], "no_estimate")
  expect_equal(na_n$F_modal_state[4], 6L)
})

test_that("cell_offset_F: modal state among identified bins, ties, g and the ceiling from colData", {
  wells <- list(a = cof_well(2, 0.17, 401), b = cof_well(2, 0.17, 402), c = cof_well(2, 0.17, 403))
  sce <- cof_sce(wells)
  h <- matrix(2, 2400, 3)
  h[1:1400, 1] <- 10                       # most bins above the ceiling: unidentified, not the modal state
  h[1:1200, 2] <- 3                        # a tie between 2 and 3: the lower state
  SummarizedExperiment::assay(sce, "hmm_cn", withDimnames = FALSE) <- h
  out <- cell_offset_F(sce, g = 0.97)
  expect_equal(out$F_modal_hmm_state, c(2L, 2L, 2L))
  expect_equal(out$F_modal_bins, c(1000L, 1200L, 2400L))
  expect_equal(out$F_modal_share, c(1, 0.5, 1))
  expect_equal(cell_offset_F(sce, g = 0.97, max_identified_state = 12)$F_modal_hmm_state[1], 10L)
  # the ceiling of overlap_hmm (colData hmm_max_identified_state) is used when the argument is not given
  sce$hmm_max_identified_state <- c(12, NA, 9)
  cd <- cell_offset_F(sce, g = 0.97)
  expect_equal(cd$F_modal_hmm_state[1], 10L)
  expect_equal(S4Vectors::metadata(cd)$cell_offset_F$max_identified_state, "colData hmm_max_identified_state")
  expect_equal(cell_offset_F(sce, g = 0.97, max_identified_state = 9)$F_modal_hmm_state[1], 2L)
  # g: colData overlap_g, a fit list, none (no_estimate with a message), g = 1 (warning), r/g >= 1
  sce$hmm_max_identified_state <- NULL
  sce$overlap_g <- 0.97
  expect_equal(cell_offset_F(sce)$F_cell, out$F_cell)
  expect_equal(cell_offset_F(sce, g = list(g = 0.97, lo = 0.96, hi = 0.98))$F_cell, out$F_cell)
  sce$overlap_g <- NULL
  expect_message(no_g <- cell_offset_F(sce), "no g given")
  expect_equal(no_g$F_status, rep("no_estimate", 3))
  expect_true(all(is.finite(no_g$F_modal_C)) && all(is.na(no_g$F_modal_K)))
  expect_warning(cell_offset_F(sce, g = 1), "uncalibrated")
  hi <- cell_offset_F(sce, g = 0.4)
  expect_equal(hi$F_modal_K, rep(Inf, 3))
  expect_equal(hi$F_status, rep("no_estimate", 3))
  # errors
  expect_error(cell_offset_F(sce, g = "no_such_column"), "colData column name")
  SummarizedExperiment::assays(sce)$hmm_cn <- NULL
  expect_error(cell_offset_F(sce, g = 0.97), "needs the assays")
})

test_that("overlap_hmm(F = 'cell'): the planted F of diploid, aneuploid and G2 cells, after the passes", {
  # The aneuploid cell at F = 0.45 (cell 8) is the hard case: at F = 0 its 2-copy bins (reading 2.45) are mostly
  # called 3 and pooled with the 3-copy bins, and F creeps up over several passes. Over 20 seeds
  # (p17_R2_robust.R) it was outside 3 SE in 3-4 of 20 at the default F_passes = 3 (here too: about 0.18 after 3
  # passes) and in 1 of 20 at F_passes = 6, where pass 1 had pooled the 2- and 3-copy bins at K = 3.00 and the
  # passes stayed there (F about 0, status "ok"). It is tested here with 6 passes; the other cells with the default.
  wells <- cof_grid(500)
  sce <- cof_sce(wells)
  out <- overlap_hmm(sce, g = 0.97, F = "cell", n_cpu = 2)
  H <- SummarizedExperiment::assay(out, "hmm_cn")
  k <- vapply(wells, function(x) x$k, numeric(2400))
  Ft <- vapply(wells, function(x) x$F, 1)
  expect_true(all(abs(out$F_cell - Ft)[-8] < 3 * out$F_cell_se[-8]))
  expect_equal(out$F_status, rep("ok", 9))
  expect_equal(out$F_modal_hmm_state, rep(c(2L, 3L, 4L), 3))      # the modal state is right in every cell
  expect_equal(out$F_modal_state[-8], rep(c(2L, 3L, 4L), 3)[-8])
  expect_gt(min(colMeans(H == k)[-8]), 0.97)
  expect_true(all(out$F_passes_used %in% 2:3))
  # F_converged (review S1): the aneuploid cell at 0.45 ran out of passes. So did the G2 cell at 0.45, by the
  # stopping rule: pass 3 still moved 60 bins (3 -> 4) and F_cell by 0.02, and only a 4th pass would confirm it,
  # although its F_cell and labels are already right (p17_fix_trace_G2.R)
  expect_equal(which(!out$F_converged), c(8L, 9L))
  expect_equal(S4Vectors::metadata(out)$cell_offset_F$n_not_converged, 2L)
  a6 <- overlap_hmm(sce[, 8], g = 0.97, F = "cell", F_passes = 6, n_cpu = 1)
  expect_lt(abs(a6$F_cell - 0.45), 3 * a6$F_cell_se)
  expect_equal(c(a6$F_modal_state, a6$F_modal_hmm_state), c(3L, 3L))
  expect_gt(mean(SummarizedExperiment::assay(a6, "hmm_cn")[, 1] == k[, 8]), 0.97)
  expect_gt(a6$F_passes_used, 3L)
  expect_true(a6$F_converged)
  # the stored F is cell_offset_F on the final hmm_cn; pooled_ploidy is K - N F_cell
  again <- cell_offset_F(out, cells_per_well = 1)
  for (nm in c("F_cell", "F_cell_se", "F_status", "F_modal_state", "F_modal_bins", "F_modal_K")) {
    expect_equal(again[[nm]], out[[nm]])
  }
  K <- 1 / (1 - colSums(SummarizedExperiment::assay(sce, "overlap_C")) /
              colSums(SummarizedExperiment::assay(sce, "overlap_E_panel")) / 0.97)
  expect_equal(unname(out$pooled_ploidy), unname(K - out$F_cell))
  md <- S4Vectors::metadata(out)$cell_offset_F
  expect_equal(md$run_by, 'overlap_hmm(F = "cell")')
  expect_equal(md$F_passes, 3)
  # the per-cell F reaches the ploidy through the HMM: within 0.05 of the truth in every converged cell
  expect_lt(max(abs(out$hmm_ploidy - colMeans(k))[-8]), 0.05)
  expect_lt(abs(a6$hmm_ploidy - mean(k[, 8])), 0.05)
})

test_that("overlap_hmm(F = 'cell'): pass 2 corrects the labels of pass 1; edges, wells, g = 1 and pass-through", {
  wells <- list(dip_0.45 = cof_well(2, 0.45, 601), dip_m0.05 = cof_well(2, -0.05, 602),
                dip_0.70 = cof_well(2, 0.70, 603), dip_0.95 = cof_well(2, 0.95, 604),
                well3_0.17 = cof_well(6, 0.17, 605, N = 3))
  sce <- cof_sce(wells)
  k <- vapply(wells, function(x) x$k, numeric(2400))
  p0 <- overlap_hmm(sce, g = 0.97, n_cpu = 2)                                        # F = 0
  p1 <- overlap_hmm(sce, g = 0.97, F = "cell", cells_per_well = "n_cells", F_passes = 1, n_cpu = 2)
  p2 <- overlap_hmm(sce, g = 0.97, F = "cell", cells_per_well = "n_cells", F_passes = 2, n_cpu = 2)
  H0 <- SummarizedExperiment::assay(p0, "hmm_cn"); H2 <- SummarizedExperiment::assay(p2, "hmm_cn")
  # F_passes = 1 is the pass at F = 0
  expect_identical(SummarizedExperiment::assay(p1, "hmm_cn"), H0)
  expect_equal(p1$F_passes_used, rep(1L, 5))
  # F = 0.45: at F = 0 most bins read as 3 copies; after pass 2 the modal state is 2 and the labels are right
  expect_lt(mean(H0[, 1] == 2), 0.5)
  expect_equal(p1$F_modal_hmm_state[1], 3L)
  expect_equal(p2$F_modal_hmm_state[1], 2L)
  expect_gt(mean(H2[, 1] == 2), 0.97)
  expect_equal(p2$F_passes_used[1], 2L)
  # the window edges and a 3-cell well, end to end (default 3 passes)
  out <- overlap_hmm(sce, g = 0.97, F = "cell", cells_per_well = "n_cells", n_cpu = 2)
  H <- SummarizedExperiment::assay(out, "hmm_cn")
  expect_lt(abs(out$F_cell[2] + 0.05), 3 * out$F_cell_se[2])
  expect_equal(out$F_modal_state[2], 2L)
  expect_equal(out$F_status[3], "unreliable")
  expect_lt(abs(out$F_cell[3] - 0.7), 3 * out$F_cell_se[3])
  expect_gt(mean(H[, 3] == 2), 0.97)                       # unreliable cells keep their F in the HMM
  expect_lt(abs(out$F_cell[4] + 0.05), 3 * out$F_cell_se[4])
  expect_equal(out$F_modal_state[4], 3L)                   # F = 0.95 wraps: -0.05 at k + 1
  expect_gt(mean(H[, 4] == 3), 0.97)
  expect_lt(abs(out$F_cell[5] - 0.17), 3 * out$F_cell_se[5])
  expect_equal(out$F_modal_state[5], 6L)
  expect_gt(mean(H[, 5] == 6), 0.97)
  expect_equal(out$pooled_ploidy[5], p0$pooled_ploidy[5] - 3 * out$F_cell[5])
  # cell_overlap_summary with F = "F_cell" and ploidy_call(F = "cell"): v = K - N F_cell
  cs <- cell_overlap_summary(out, F = "F_cell", cells_per_well = "n_cells")
  expect_equal(cs$wc_v, unname(cs$wc_K - cs$n_cells * out$F_cell))
  pc <- suppressMessages(ploidy_call(cs, "none", F = "cell", cells_per_well = "n_cells"))
  expect_equal(pc$dna_content, cs$wc_v)
  expect_equal(pc$ploidy_class[3], "F_unreliable")
  expect_equal(pc$ploidy_class[5], "multi")
  # ploidy_correction passes F = "cell" through; g = 1 (uncalibrated) warns
  one <- sce[, 1]
  pr <- ploidy_correction(one, g = 0.97, F = "cell", n_cpu = 1, method = "overlap")
  expect_equal(pr$F_cell, out$F_cell[1])
  expect_identical(SummarizedExperiment::assay(pr, "hmm_cn")[, 1], H[, 1])
  expect_equal(pr$corr.ploidy, pr$hmm_ploidy)
  expect_warning(overlap_hmm(one, F = "cell", F_passes = 1, n_cpu = 1), "g = 1")
  expect_no_warning(overlap_hmm(one, g = 0.97, F = "cell", F_passes = 1, n_cpu = 1))
  expect_error(overlap_hmm(one, g = 0.97, F = "cell", F_window = c(0, 0.5), n_cpu = 1), "one copy apart")
  expect_error(overlap_hmm(one, g = 0.97, F = "cell", F_passes = 0, n_cpu = 1), "F_passes")
})

# ---- 1.9.0 review fixes (S1, S2, E1/T1, E3, E4, E5, T4, T8) ----

test_that("overlap_hmm(F = 'cell') marks cells that ran out of F_passes (F_converged), with a message (review S1)", {
  # the aneuploid cell at F = 0.45 (seed 508) is still moving after the default 3 passes: F_cell about 0.18,
  # about 10 SE from the truth, with status "ok" and hmm_ploidy about 3.3 (truth 2.9); it converges at pass 6
  s <- cof_sce(list(a = cof_well(cof_aneu(), 0.45, 508)))
  expect_message(o3 <- overlap_hmm(s, g = 0.97, F = "cell", n_cpu = 1), "1 cell\\(s\\) did not converge .*\\(a;")
  expect_false(o3$F_converged)
  expect_equal(o3$F_status, "ok")                       # the status alone does not show it
  expect_equal(o3$F_passes_used, 3L)
  expect_gt(abs(o3$F_cell - 0.45), 3 * o3$F_cell_se)
  expect_equal(S4Vectors::metadata(o3)$cell_offset_F$n_not_converged, 1L)
  o6 <- overlap_hmm(s, g = 0.97, F = "cell", F_passes = 6, n_cpu = 1)
  expect_true(o6$F_converged)
  expect_lt(abs(o6$F_cell - 0.45), 3 * o6$F_cell_se)
  expect_lt(abs(o6$hmm_ploidy - mean(cof_aneu())), 0.05)
  expect_equal(S4Vectors::metadata(o6)$cell_offset_F$n_not_converged, 0L)
  # F_passes = 1: not converged, unless the next offset would be 0
  d <- cof_sce(list(dip_0.45 = cof_well(2, 0.45, 601)))
  expect_message(p1 <- overlap_hmm(d, g = 0.97, F = "cell", F_passes = 1, n_cpu = 1), "did not converge")
  expect_false(p1$F_converged)
  # a cell that converges within the passes: TRUE, no message
  expect_no_message(c3 <- overlap_hmm(cof_sce(list(dip = cof_well(2, 0.17, 611))), g = 0.97, F = "cell", n_cpu = 1))
  expect_true(c3$F_converged)
})

test_that("F_cells_per_well carries the N of F_cell to cell_overlap_summary, ploidy_call and plot_F_hopping (review S2)", {
  s <- cof_sce(list(w3 = cof_well(6, 0.17, 702, N = 3)))
  o <- overlap_hmm(s, g = 0.97, F = "cell", cells_per_well = "n_cells", n_cpu = 1)
  expect_equal(o$F_cells_per_well, 3)
  expect_equal(cell_offset_F(o, cells_per_well = "n_cells")$F_cells_per_well, 3)
  # cell_overlap_summary(F = "F_cell"): N defaults to F_cells_per_well (before: N = 1, wc_v 6.26, N stored as 1)
  expect_message(cs <- cell_overlap_summary(o, F = "F_cell"), "F_cells_per_well")
  expect_lt(abs(cs$wc_v - 6), 0.1)
  expect_equal(cs$wc_cells_per_well, 3)
  expect_warning(cell_overlap_summary(o, F = "F_cell", cells_per_well = 1), "differs from colData F_cells_per_well")
  expect_no_warning(cell_overlap_summary(o, F = "F_cell", cells_per_well = "n_cells"))
  # ploidy_call(F = "cell"): the same default and warning
  expect_message(pc <- ploidy_call(cs, "none", F = "cell", s_col = NULL, qc_col = NULL), "F_cells_per_well")
  expect_equal(pc$dna_content, cs$wc_v)
  expect_equal(pc$ploidy_class, "multi")
  expect_warning(suppressMessages(ploidy_call(cs, "none", F = "cell", cells_per_well = 1, s_col = NULL, qc_col = NULL)),
                 "differs from colData F_cells_per_well")
  # plot_F_hopping without wc_cells_per_well: x uses F_cells_per_well (before: N = 1, x three times too large)
  d <- data.frame(cell_id = "w3", experiment = "A", F_cell = o$F_cell, contam_line = 0.01,
                  F_modal_state = o$F_modal_state, F_cells_per_well = o$F_cells_per_well)
  f <- withr::local_tempfile(fileext = ".pdf")
  expect_message(res <- plot_F_hopping(d, f), "N = F_cells_per_well")
  expect_equal(res$N, 3)
  expect_equal(res$x, (6 / 0.99^2 - 6) / 3)
  d$wc_cells_per_well <- 1
  expect_warning(suppressMessages(plot_F_hopping(d, f)), "differ from F_cells_per_well")
})

test_that("a downward wrap labels the whole cell one copy lower (documented limit, review E1/T1)", {
  # a diploid at F = -0.15: K_m 1.85 wraps to k* = 1 with F_cell about 0.85 ("unreliable"); the next pass runs at
  # that offset and calls every bin 1 copy. qc_overall fails it, but its corr.ploidy is about 1. With F = 0: 2
  s <- cof_sce(list(dip_m0.15 = cof_well(2, -0.15, 901)))
  pc <- ploidy_correction(s, g = 0.97, F = "cell", n_cpu = 1, method = "overlap")
  expect_equal(pc$F_status, "unreliable")
  expect_equal(pc$F_modal_state, 1L)
  expect_lt(pc$corr.ploidy, 1.5)
  q <- qc_overall(pc)
  expect_equal(q$qc_overall, "fail")
  expect_match(q$qc_overall_flags, "F_unreliable")
  p0 <- ploidy_correction(s, g = 0.97, n_cpu = 1, method = "overlap")
  expect_lt(abs(p0$corr.ploidy - 2), 0.15)
  # g 2% too high wraps a G2 cell (true F 0) to k - 1 = 3, where it is unreliable and its HMM reads 3 copies
  g2 <- suppressMessages(overlap_hmm(cof_sce(list(g2 = cof_well(4, 0, 1501))), g = 0.97 * 1.02, F = "cell", n_cpu = 1))
  expect_equal(g2$F_status, "unreliable")
  expect_equal(g2$F_modal_state, 3L)
  expect_lt(g2$hmm_ploidy, 3.1)
})

test_that("a rerun without F = 'cell' removes the per-cell F of the earlier run (review E3)", {
  s <- cof_sce(list(dip_0.70 = cof_well(2, 0.70, 603), dip_0.17 = cof_well(2, 0.17, 612)))
  first <- overlap_hmm(s, g = 0.97, F = "cell", n_cpu = 1)
  expect_equal(first$F_status, c("unreliable", "ok"))
  expect_message(second <- overlap_hmm(first, g = 0.97, n_cpu = 1), "removed the per-cell F columns of an earlier run")
  cd <- names(SummarizedExperiment::colData(second))
  expect_false(any(OFFSET_F_COLUMNS %in% cd))
  expect_null(S4Vectors::metadata(second)$cell_offset_F)
  # qc_overall no longer fails the first cell on a stale F_status; ploidy_call(F = "cell") needs a new F_cell
  q <- qc_overall(second)
  expect_false(any(grepl("F_unreliable", q$qc_overall_flags)))
  expect_error(ploidy_call(second, "none", g = 0.97, F = "cell"), "needs colData F_cell")
  # ploidy_correction does the same
  expect_message(pc <- ploidy_correction(first, g = 0.97, n_cpu = 1, method = "overlap"), "removed the per-cell F columns")
  expect_null(pc$F_status)
  # F = "F_cell" reruns the HMM at the stored per-cell F: that column and its N are kept, the rest is removed
  expect_message(third <- overlap_hmm(first, g = 0.97, F = "F_cell", n_cpu = 1), "removed the per-cell F columns")
  expect_equal(third$F_cell, first$F_cell)
  expect_equal(third$F_cells_per_well, first$F_cells_per_well)
  expect_null(third$F_status)
  expect_gt(mean(SummarizedExperiment::assay(third, "hmm_cn") == SummarizedExperiment::assay(first, "hmm_cn")), 0.99)
  # an object without per-cell F: no message
  expect_no_message(overlap_hmm(s, g = 0.97, n_cpu = 1))
})

test_that("a cell whose hmm_overlap fails does not affect the other cells, whatever n_cpu (review E4)", {
  wells <- list(c1 = cof_well(2, 0.45, 21), c2 = cof_well(2, 0.17, 22), c3 = cof_well(2, 0.20, 23),
                c4 = cof_well(2, 0.30, 24), c5 = cof_well(4, 0.10, 25), c6 = cof_well(2, 0.25, 26))
  s <- cof_sce(wells)
  H <- function(o) SummarizedExperiment::assay(o, "hmm_cn")
  ref0 <- overlap_hmm(s, g = 0.97, n_cpu = 2)
  refc <- overlap_hmm(s, g = 0.97, F = "cell", n_cpu = 2)
  # hmm_overlap fails for cell c1 only (identified by its overlap counts); with mclapply's prescheduling on 2 cores
  # c1 shares its core with c3 and c5, which used to fail with it; with 1 core the error used to stop the call
  target <- sum(SummarizedExperiment::assay(s, "overlap_C")[, 1])
  expect_equal(sum(colSums(SummarizedExperiment::assay(s, "overlap_C")) == target), 1L)
  real <- .hmm_overlap
  testthat::local_mocked_bindings(.hmm_overlap = function(C, ...) {
    if (sum(C) == target) stop("synthetic failure") else real(C, ...)
  }, .package = "Songbird")
  for (nc in 1:2) {
    expect_warning(m0 <- overlap_hmm(s, g = 0.97, n_cpu = nc),
                   "1 cell\\(s\\) failed in hmm_overlap \\(c1\\); first error: synthetic failure")
    expect_true(all(is.na(H(m0)[, 1])))
    expect_true(is.na(m0$hmm_ploidy[1]))
    expect_identical(H(m0)[, -1], H(ref0)[, -1])
    expect_equal(m0$hmm_ploidy[-1], ref0$hmm_ploidy[-1])
  }
  expect_warning(mc <- overlap_hmm(s, g = 0.97, F = "cell", n_cpu = 2), "in at least one pass \\(c1\\)")
  expect_identical(H(mc)[, -1], H(refc)[, -1])
  expect_equal(mc$F_cell[-1], refc$F_cell[-1])
  expect_equal(mc$F_status[1], "no_estimate")
})

test_that("overlap_hmm takes one g per cell, aligned with the cells (review E5)", {
  s <- cof_sce(list(a = cof_well(2, 0.1, 1101), b = cof_well(2, 0.1, 1102), c = cof_well(4, 0.1, 1103)))
  # cell b's overlaps are drawn at g = 0.90 (the others at 0.97)
  SummarizedExperiment::assay(s, "overlap_C")[, 2] <-
    SummarizedExperiment::assay(cof_sce(list(b = cof_well(2, 0.1, 1102)), g_true = 0.90), "overlap_C")[, 1]
  a <- s[, c(1, 3)]
  gv <- c(0.97, 0.90, 0.97)
  v <- overlap_hmm(s, g = gv, F = "cell", n_cpu = 1)
  for (j in 1:3) {
    one <- overlap_hmm(s[, j], g = gv[j], F = "cell", n_cpu = 1)
    expect_identical(unname(SummarizedExperiment::assay(v, "hmm_cn")[, j]),
                     unname(SummarizedExperiment::assay(one, "hmm_cn")[, 1]))
    expect_equal(v$F_cell[j], one$F_cell)
    expect_equal(v$hmm_ploidy[j], one$hmm_ploidy)
    expect_equal(v$pooled_ploidy[j], one$pooled_ploidy)
  }
  expect_equal(v$overlap_g, gv)
  expect_equal(S4Vectors::metadata(v)$cell_offset_F$g, gv)
  expect_lt(abs(v$F_cell[2] - 0.1), 3 * v$F_cell_se[2])
  expect_lt(abs(v$hmm_ploidy[2] - 2), 0.02)
  # a scalar g is stored as one value, as before
  expect_equal(S4Vectors::metadata(overlap_hmm(a, g = 0.97, F = "cell", n_cpu = 1))$cell_offset_F$g, 0.97)
  expect_error(overlap_hmm(s, g = c(0.97, 0.9), n_cpu = 1), "one value per cell")
  expect_error(overlap_hmm(s, g = NA_real_, n_cpu = 1), "finite")
  expect_error(overlap_hmm(s, g = -1, n_cpu = 1), "> 0")
  expect_error(hmm_overlap(1:10, rep(5, 10), rep("1", 10), g = c(1, 1)), "one finite number > 0")
})

test_that("ploidy_call(F = 'cell') on the F_cell of the same object: dna_content is F_modal_state in flat cells (review T4)", {
  # F_cell comes from the same overlap counts as wc_r: when every usable bin is in the modal state,
  # v = K - (K_m - k*) = k* exactly, and z = 0 whatever the depth (documented)
  s <- cof_sce(list(d1 = cof_well(2, 0.3, 1301), d2 = cof_well(2, 0.1, 1302), g2 = cof_well(4, 0.2, 1303)))
  o <- overlap_hmm(s, g = 0.97, F = "cell", n_cpu = 1)
  expect_equal(o$F_modal_bins, rep(2400L, 3))
  pc <- suppressMessages(ploidy_call(o, "none", g = 0.97, F = "cell", s_col = NULL, qc_col = NULL))
  expect_equal(pc$dna_content, as.numeric(o$F_modal_state), tolerance = 1e-8)
  expect_lt(max(abs(pc$ploidy_z)), 1e-6)
  expect_equal(pc$ploidy_class, rep("continuous", 3))
})

test_that("a 2-cell well with a per-cell F of 0.8 reads as a smaller F at one copy more (documented limit, review T8)", {
  # well offset 1.6 above 4 own copies: K_m 5.6 gives k* = 5 and o = 0.6, so F_cell = 0.3 with status "ok"
  s <- cof_sce(list(w2 = cof_well(4, 0.8, 1401, N = 2)))
  o <- overlap_hmm(s, g = 0.97, F = "cell", cells_per_well = "n_cells", n_cpu = 1)
  expect_equal(o$F_status, "ok")
  expect_equal(o$F_modal_state, 5L)
  expect_lt(o$F_cell, 0.45)
  expect_equal(o$F_cells_per_well, 2)
})
