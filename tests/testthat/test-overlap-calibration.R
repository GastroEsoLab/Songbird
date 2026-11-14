# Cross-cell g (fit_overlap_g_pairs) and the offset F (fit_offset_F) (R/overlapCalibration.R). Synthetic data only.

# ---- helpers ----

# a strongly non-uniform start density shared by all cells and copies (as the p7_gcal.R test mode): capture
# probability per 1 kb block, lognormal levels, mean about 0.47
gp_weight <- function() {
  w <- withr::with_seed(31, exp(stats::rnorm(2000, sd = 0.7)))
  w <- pmin(1, w / exp(1.28 * 0.7))
  function(x) w[pmin(length(w), x %/% 1000 + 1)]
}

# fragments of synthetic cells: 2 chromosomes x 2 Mb, a share s of the fragments sequenced (times `weight`);
# optional foreign fragments (a share `foreign` of the cell's fragments, drawn from other simulated genomes)
gp_frags <- function(ks, seeds, foreign = 0, fpool = NULL, s = 0.5, weight = NULL) {
  lapply(seq_along(ks), function(i) {
    fr <- sim_cell(cn_profile(cn = ks[i], n_chr = 2, chr_len = 2e6), s = s, seed = seeds[i], weight = weight)
    if (foreign > 0) {
      nf <- round(foreign / (1 - foreign) * nrow(fr))
      fr <- rbind(fr, fpool[withr::with_seed(seeds[i] + 5000, sample.int(nrow(fpool), nf))])
      data.table::setorder(fr, Chr, Start, End)
    }
    fr
  })
}

# songbird-like object built as process.batch builds it: bedpe files, per-cell length caps, the first pass
# (all-pairs counts and the start pool) and the package's second pass (add_overlap_expectations) for the
# assays overlap_N, overlap_C, overlap_E_panel and overlap_E_mask on 500 kb bins
gp_sce <- function(frags, dir, bin = 5e5, chr_len = 2e6, n_chr = 2, nse = 10L) {
  files <- file.path(dir, paste0("cell", seq_along(frags), ".bam.bedpe"))
  nbc <- chr_len / bin
  chr <- rep(as.character(seq_len(n_chr)), each = nbc)
  start <- rep(seq(1, by = bin, length.out = nbc), n_chr)
  pool <- new_start_pool()
  res <- vector("list", length(frags))
  for (i in seq_along(frags)) {
    write_bedpe(frags[[i]], files[i], seed = i)
    bed <- load.preprocess.bed(files[i], 10, 0)
    ml <- min(max(bed$Length), stats::quantile(bed$Length, 0.99, names = FALSE))
    fr <- overlap_fragments(bed, ml, nse)
    pool_add(pool, start_tile_counts(fr))
    x <- data.frame(chromosome = chr, start = start)
    attr(x, "overlap") <- list(pairs = count_fragment_pairs(fr, bin, nse), max_length = ml)
    res[[i]] <- x
  }
  res <- add_overlap_expectations(res, files, pool, bin, 10, 0, nse, 1)
  asy <- function(a) do.call(cbind, lapply(res, function(x) x[[a]]))
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(
    overlap_N = asy("overlap_N"), overlap_C = asy("overlap_C"),
    overlap_E_panel = asy("overlap_E_panel"), overlap_E_mask = asy("overlap_E_mask")))
  SummarizedExperiment::rowData(sce)$chr <- chr
  SummarizedExperiment::rowData(sce)$start <- start
  SummarizedExperiment::rowData(sce)$end <- start + bin - 1
  SummarizedExperiment::rowData(sce)$overlap_bin_set <- TRUE
  colnames(sce) <- paste0("cell", seq_along(frags))
  sce$bedpe_file <- files
  sce$overlap_max_length <- vapply(res, function(x) attr(x, "overlap")$max_length, numeric(1))
  sce
}

# within-cell overlap rate / ((k - 1)/k) of some cells of known k (what a G2-cell fit of g sees)
within_g <- function(sce, cells, k, expectation = "panel") {
  C <- SummarizedExperiment::assay(sce, "overlap_C")[, cells]
  E <- SummarizedExperiment::assay(sce, paste0("overlap_E_", expectation))[, cells]
  ok <- is.finite(C) & is.finite(E)
  sum(C[ok]) / sum(E[ok]) / ((k - 1) / k)
}

# songbird-like object whose cells read C ~ Poisson(g (k + F - 1)/(k + F) E), with a per-cell rate scatter, flat
# read depth and same-molecule neighbours of k own copies (adjacency label G1 / G2 as in profile_sce)
f_sce <- function(ks, F = 0.2, g = 0.97, sd_cell = 0.015, seed = 1, n_per_copy = 300, e_per_copy2 = 40, mu = 200) {
  nb <- 600; L <- 5e5
  cols <- lapply(seq_along(ks), function(i) withr::with_seed(seed + i, {
    k <- ks[i]
    E <- rep(e_per_copy2 * k^2, nb)
    rate <- g * (k + F - 1) / (k + F) * exp(stats::rnorm(1, 0, sd_cell))
    N <- rep(n_per_copy * k, nb)
    list(E = E, C = stats::rpois(nb, rate * E), N = N, Ds = mu * N * (N - 1) / L / k + 3, Db = rep(26, nb),
         seg = rep(1.7 * k, nb))
  }))
  mk <- function(a) do.call(cbind, lapply(cols, `[[`, a))
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(
    overlap_N = mk("N"), overlap_C = mk("C"), overlap_E_panel = mk("E"), overlap_E_mask = mk("E"),
    overlap_D_sig = mk("Ds"), overlap_D_bg = mk("Db"), segmented = mk("seg")))
  SummarizedExperiment::rowData(sce)$chr <- rep(as.character(1:4), each = 150)
  SummarizedExperiment::rowData(sce)$start <- rep(seq(1, by = L, length.out = 150), 4)
  SummarizedExperiment::rowData(sce)$end <- SummarizedExperiment::rowData(sce)$start + L - 1
  SummarizedExperiment::rowData(sce)$overlap_bin_set <- TRUE
  colnames(sce) <- paste0("cell", seq_along(ks))
  sce
}

# ---- module 4: cross-cell g ----

test_that("cross_cell_CE counts only the overlaps between the two cells", {
  # A: 1000 (300 bp) and 1150 (300 bp) overlap each other; B: 1100 (300 bp) covers A's 1150 and is covered by
  # A's 1000. Cross-cell overlaps: 2; within A: 1.
  A <- data.table::data.table(Chr = "chr1", Start = c(1000L, 1150L), Length = 300L, Strandedness = "+/-")
  B <- data.table::data.table(Chr = "chr1", Start = 1100L, Length = 300L, Strandedness = "-/+")
  other <- data.table::data.table(Chr = "chr1", Start = as.integer(seq(100, 3000, by = 20)), Length = 200L)
  pool <- new_start_pool()
  for (f in list(A, B, other)) pool_add(pool, start_tile_counts(f))
  x <- cross_cell_CE(A, B, pool, 5e5, 10L, 0, "chr1_1")
  expect_equal(x$C_x, 2)
  expect_true(x$ok)
  expect_gt(x$E_x, 0)
  # pool_minus removes starts and ignores tiles beyond the pool
  p2 <- pool_minus(pool, rbind(A, data.table::data.table(Chr = "chr1", Start = 9e6L, Length = 300L, Strandedness = "+/-")))
  expect_equal(sum(get("chr1", envir = p2)), sum(get("chr1", envir = pool)) - 2L)
  expect_equal(length(get("chr1", envir = p2)), length(get("chr1", envir = pool)))
})

test_that("pairs: disjoint pairs are consecutive cells of the shuffle, more pairs add to fewer; seed is checked", {
  sh <- calib_with_seed(7L, sample.int(30))
  p12 <- calib_with_seed(7L, calib_draw_pairs(1:30, 12, "disjoint"))
  expect_equal(p12, matrix(sh[1:24], ncol = 2, byrow = TRUE))
  expect_equal(calib_with_seed(7L, calib_draw_pairs(1:30, 13, "disjoint"))[1:12, ], p12)
  expect_message(p <- calib_with_seed(7L, calib_draw_pairs(1:5, 3, "disjoint")), "capped at 2")
  expect_equal(dim(p), c(2L, 2L))
  r8 <- calib_with_seed(7L, calib_draw_pairs(1:10, 8, "reuse"))
  expect_equal(calib_with_seed(7L, calib_draw_pairs(1:10, 6, "reuse")), r8[1:6, ])
  expect_equal(nrow(unique(t(apply(r8, 1, sort)))), 8L)
  # seed: checked before any file is read or pair scored
  sce0 <- SummarizedExperiment::SummarizedExperiment(matrix(0, 1, 1))
  expect_error(fit_overlap_g_pairs(sce0, seed = NULL), "seed")
  expect_error(fit_overlap_g_pairs(sce0, seed = .Machine$integer.max + 1), "seed")
  expect_error(fit_overlap_g_pairs(sce0, seed = c(1, 2)), "seed")
  expect_error(fit_offset_F(sce0, g = 0.97, seed = NA), "seed")
  expect_equal(calib_check_seed(.Machine$integer.max), .Machine$integer.max)
})

test_that("process.batch settings come from metadata()$songbird; mismatches are reported", {
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(x = matrix(0, 1, 4)))
  colnames(sce) <- c("a", "b", "c", "d")
  st <- calib_run_settings(sce, c("a", "b"), list())
  expect_equal(st$values, list(tag_overlap = 10L, dup_window = 0L, near_start_exclusion = 10L))
  expect_equal(unname(st$source), rep("default", 3))
  expect_equal(st$n_runs, 0L)
  run <- function(cells, dup) list(tag_overlap = 10, dup_window = dup, near_start_exclusion = 12, bin.size = 5e5, cells = cells)
  S4Vectors::metadata(sce)$songbird <- run(c("a", "b"), 2)
  st <- calib_run_settings(sce, c("a", "b"), list(tag_overlap = 10))
  expect_equal(unlist(st$values), c(tag_overlap = 10, dup_window = 2, near_start_exclusion = 12))
  expect_equal(st$source, c(tag_overlap = "argument", dup_window = "metadata", near_start_exclusion = "metadata"))
  expect_equal(st$bin_size, 5e5)
  expect_warning(st <- calib_run_settings(sce, c("a", "b"), list(near_start_exclusion = 10)), "differs")
  expect_equal(st$values$near_start_exclusion, 10)
  expect_error(calib_run_settings(sce, "a", list(dup_window = -1)), ">= 0")
  # two runs (cbind): the runs of the cells used; runs that differ need the argument
  md <- list(songbird = run(c("a", "b"), 2), songbird = run(c("c", "d"), 0))
  S4Vectors::metadata(sce) <- md
  expect_equal(calib_run_settings(sce, c("c", "d"), list())$values$dup_window, 0)
  expect_equal(calib_run_settings(sce, c("c", "d"), list())$n_runs, 1L)
  expect_error(calib_run_settings(sce, c("a", "d"), list()), "different dup_window")
  expect_warning(st2 <- calib_run_settings(sce, c("a", "d"), list(dup_window = 1), defaults = list(dup_window = 0L)),
                 "differs")
  expect_equal(st2$n_runs, 2L)
  expect_equal(st2$values$dup_window, 1)
})

test_that("fit_overlap_g_pairs recovers g = 1 on synthetic cells, unchanged by 3% foreign DNA", {
  dir <- withr::local_tempdir()
  ks <- c(2, 4, 2, 4, 2, 4, 2, 4); seeds <- 700 + seq_along(ks)
  sub_dir <- function(name) { d <- file.path(dir, name); dir.create(d); d }
  sce <- gp_sce(gp_frags(ks, seeds), sub_dir("clean"))
  expect_message(fit <- fit_overlap_g_pairs(sce, n_pairs = 12, min_fragments = 1e4, B = 500, n_cpu = 2), "capped at 4")
  expect_equal(fit$n_pairs, 4L)
  expect_equal(fit$n_cells, 8L)
  expect_equal(length(unique(c(fit$pairs$cell_a, fit$pairs$cell_b))), 8L)       # disjoint
  pr <- suppressMessages(calib_with_seed(7L, calib_draw_pairs(1:8, 12, "disjoint")))
  expect_equal(fit$pairs$cell_a, paste0("cell", pr[, 1]))                         # the drawn pairs, in order
  expect_equal(fit$pairs$cell_b, paste0("cell", pr[, 2]))
  expect_lt(abs(fit$g - 1), 0.01)
  expect_true(fit$lo <= fit$g && fit$g <= fit$hi)
  expect_equal(fit$params$n_pool_cells, 8L)
  expect_true(all(fit$pairs$bins == 8L))
  expect_equal(unname(fit$params$settings_source), rep("default", 3))           # no metadata in this object

  # the same cells with 3% foreign fragments: the cross-cell g does not move, a within-cell k = 4 fit does
  fpool <- data.table::rbindlist(lapply(1:10, function(i) sim_cell(cn_profile(cn = 2, n_chr = 2, chr_len = 2e6), s = 0.5, seed = 9000 + i)))
  sce_f <- gp_sce(gp_frags(ks, seeds, foreign = 0.03, fpool = fpool), sub_dir("foreign"))
  fit_f <- suppressMessages(fit_overlap_g_pairs(sce_f, n_pairs = 4, min_fragments = 1e4, B = 500, n_cpu = 2))
  expect_equal(fit_f$pairs[, c("cell_a", "cell_b")], fit$pairs[, c("cell_a", "cell_b")])  # same seed, same pairs
  expect_true(fit_f$g >= fit$lo && fit_f$g <= fit$hi)
  expect_lt(abs(fit_f$g / fit$g - 1), 0.005)
  g4_clean <- within_g(sce, which(ks == 4), 4); g4_foreign <- within_g(sce_f, which(ks == 4), 4)
  expect_gt(g4_foreign / g4_clean - 1, 0.01)                                       # predicted (2f - f^2)/3 = 2%
})

test_that("fit_overlap_g_pairs on a non-uniform density: E as process.batch, expectation, reuse, pool and eligibility", {
  dir <- withr::local_tempdir()
  ks <- c(2, 4, 2, 4, 2, 4); seeds <- 800 + seq_along(ks)
  sce <- gp_sce(gp_frags(ks, seeds, s = 1, weight = gp_weight()), dir)
  # the rebuilt pool gives each cell the object's expectation (add_overlap_expectations of process.batch)
  rb <- calib_read_cells(sce$bedpe_file, sce$overlap_max_length, 1:6, c(1, 4), 10L, 0L, 10L, 1L)
  expect_equal(rb$n_pooled, 6L)
  bk <- calib_bin_key(sce)
  for (i in c(1, 4)) {
    expect_equal(bin_CE(rb$frag[[i]], rb$pool, bk$bin_size, 10L, bk$id, "E_panel")$E,
                 unname(SummarizedExperiment::assay(sce, "overlap_E_panel")[, i]))
  }
  # reuse pairing; g agrees with the within-cell rate at known k under the panel density, the mask density
  # (wrong for this start density) gives another g, so the expectation reaches the fit
  fit <- fit_overlap_g_pairs(sce, n_pairs = 6, pairing = "reuse", min_fragments = 1e4, B = 300, n_cpu = 2)
  expect_equal(fit$n_pairs, 6L)
  expect_equal(nrow(unique(t(apply(fit$pairs[, c("cell_a", "cell_b")], 1, sort)))), 6L)   # distinct pairs
  expect_gt(max(table(c(fit$pairs$cell_a, fit$pairs$cell_b))), 1)                        # cells recur
  expect_lt(abs(fit$g - 1), 0.01)
  expect_lt(abs(fit$g / within_g(sce, which(ks == 2), 2) - 1), 0.01)
  expect_lt(abs(fit$g / within_g(sce, which(ks == 4), 4) - 1), 0.01)
  expect_true(fit$lo < fit$g && fit$g < fit$hi)
  expect_equal(fit$pairing, "reuse")
  fit_m <- fit_overlap_g_pairs(sce, n_pairs = 3, expectation = "mask", min_fragments = 1e4, B = 100, n_cpu = 3)
  expect_gt(fit_m$g / fit$g - 1, 0.05)                                                     # 1.108 vs 1.001
  expect_equal(fit_m$params$expectation, "mask")
  # reproducible at another n_cpu, and the caller's RNG is left alone
  set.seed(5); before <- stats::runif(1); set.seed(5)
  fit2 <- fit_overlap_g_pairs(sce, n_pairs = 6, pairing = "reuse", min_fragments = 1e4, B = 300, n_cpu = 3)
  expect_equal(stats::runif(1), before)
  expect_equal(fit2$g, fit$g)
  expect_equal(fit2$boot, fit$boot)
  # eligibility: cells above range or below min_fragments are not paired; the pool can be restricted
  sce$ploidy_source <- c("above_range", rep("hmm", 5))
  fit3 <- suppressMessages(fit_overlap_g_pairs(sce, n_pairs = 3, cells = 1:5, pool_cells = 2:6, min_fragments = 1e4, B = 100, n_cpu = 2))
  expect_equal(fit3$n_pairs, 2L)
  expect_false(any(c(fit3$pairs$cell_a, fit3$pairs$cell_b) %in% c("cell1", "cell6")))
  expect_equal(fit3$params$n_pool_cells, 5L)
  expect_lt(abs(fit3$g - 1), 0.015)
  # cells outside pool_cells are not paired (their own starts are not in the pool: E too low, g 2.6% too high);
  # settings from metadata; the largest seed works
  S4Vectors::metadata(sce)$songbird <- list(tag_overlap = 10, dup_window = 0, near_start_exclusion = 10,
                                            bin.size = 5e5, cells = colnames(sce))
  expect_message(fit4 <- fit_overlap_g_pairs(sce, n_pairs = 1, cells = 1:4, pool_cells = 3:6, min_fragments = 1e4,
                                             B = 100, n_cpu = 2, seed = .Machine$integer.max), "outside pool_cells")
  expect_equal(fit4$params$n_eligible, 2L)                                                 # cell2 is left out
  expect_equal(sort(c(fit4$pairs$cell_a, fit4$pairs$cell_b)), c("cell3", "cell4"))
  expect_lt(abs(fit4$g - 1), 0.01)
  expect_equal(unname(fit4$params$settings_source), rep("metadata", 3))
  expect_error(suppressMessages(fit_overlap_g_pairs(sce, cells = 1:2, pool_cells = 3:6, min_fragments = 1e4, n_cpu = 1)),
               "in the pool")
  # a pool from several process.batch runs, a setting that differs from the recorded one
  S4Vectors::metadata(sce) <- list(songbird = list(near_start_exclusion = 10, cells = colnames(sce)[1:3]),
                                   songbird = list(near_start_exclusion = 10, cells = colnames(sce)[4:6]))
  expect_warning(fit5 <- fit_overlap_g_pairs(sce, n_pairs = 1, cells = 3:4, pool_cells = 3:6, min_fragments = 1e4,
                                             B = 20, n_cpu = 2), "2 process.batch runs")
  expect_equal(fit5$params$n_runs, 2L)
  expect_error(fit_overlap_g_pairs(sce, min_fragments = 1e9, n_cpu = 1), "eligible")
  sce$bedpe_file[2] <- file.path(dir, "moved.bedpe")
  expect_error(suppressWarnings(suppressMessages(fit_overlap_g_pairs(sce, min_fragments = 1e4, n_cpu = 1))), "not found")
})

# ---- module 5: offset F ----

test_that("the F guards: agreement both ways, grid edges, interval edges", {
  ok <- list(n_max = 1, F_edge = FALSE, n4 = 15, min_g2 = 10, g = 0.97, g_lo = 0.96, g_hi = 0.98, g_edge = FALSE,
             F_hat = 0.2, F_lo = 0.18, F_hi = 0.22, F_shared = 0.21, F_shared_lo = 0.19, F_shared_hi = 0.23,
             sig_G1 = 0.02, v_G1 = 2.01)
  gd <- function(...) { a <- utils::modifyList(ok, list(...)); do.call(offset_guards, a) }
  expect_true(all(gd()))
  # the shared-sigma F inside the per-state interval, but the per-state F outside the shared interval
  expect_false(gd(F_shared_lo = 0.205, F_shared_hi = 0.215)[["shared_agree"]])
  # the per-state F inside the shared interval, but the shared F outside the per-state interval
  expect_false(gd(F_shared = 0.23, F_shared_lo = 0.19, F_shared_hi = 0.25)[["shared_agree"]])
  expect_false(gd(F_edge = TRUE)[["unimodal"]])                 # one maximum, at the grid edge
  expect_false(gd(n_max = 2)[["unimodal"]])
  expect_false(gd(g_edge = TRUE)[["g_in_ci"]])                  # g inside an interval cut by the grid
  expect_false(gd(n4 = 9)[["g2_cells"]])
  # interval and edges of a profile: argmax inside, interval reaching the first grid point
  p <- calib_profile_ci(1:5, c(-1, -0.5, 0, -3, -5))
  expect_equal(c(p$best, p$lo, p$hi), c(3, 1, 3))
  expect_false(p$best_edge)
  expect_true(p$ci_edge)
})

test_that("fit_offset_F (mixture) recovers a planted F and says why when it cannot", {
  sce <- f_sce(c(rep(2, 30), rep(4, 15)), F = 0.2, g = 0.97)
  fit <- fit_offset_F(sce, g = 0.97, method = "mixture")
  expect_true(fit$identified)
  expect_true(is.na(fit$reason))
  expect_true(fit$lo <= 0.2 && 0.2 <= fit$hi)
  expect_lt(abs(fit$F - 0.2), 0.03)
  expect_equal(c(fit$n_cells, fit$n_G1, fit$n_G2), c(45L, 30L, 15L))
  expect_true(all(fit$details$guards))
  expect_false(fit$details$F_ci_edge)
  expect_true(fit$details$g_lo <= 0.97 && 0.97 <= fit$details$g_hi)
  expect_gt(fit$details$dAIC_scale, 0)                    # additive offset preferred over a proportional one
  expect_lt(abs(fit$details$v_G1 - 2), 0.05)
  expect_equal(nrow(fit$details$posterior), 45L)
  # only G1 cells: not identified, too few G2
  g1 <- fit_offset_F(sce[, 1:30], g = 0.97, method = "mixture")
  expect_false(g1$identified)
  expect_equal(g1$reason, "insufficient_G2")
  # a g 3% off: the jointly fitted g excludes it
  off <- fit_offset_F(sce, g = 0.97 * 1.03, method = "mixture")
  expect_false(off$identified)
  expect_false(off$details$guards[["g_in_ci"]])
  # a g 7% off: the joint-g interval sits at the grid edge
  off7 <- fit_offset_F(sce, g = 0.97 * 1.07, method = "mixture", F_grid = seq(-0.4, 1.6, by = 0.02))
  expect_true(off7$details$g_edge)
  expect_equal(off7$reason, "g_mismatch")
  # the joint-g interval covers the whole (narrow) g grid around an inner maximum: g is inside it, but the
  # interval is cut by the grid, so the g guard fails
  nar <- fit_offset_F(sce, g = 0.9734, method = "mixture", g_range = 0.002, g_step = 0.001)
  expect_true(nar$details$g_hat > nar$details$g_lo && nar$details$g_hat < nar$details$g_hi)   # inner argmax
  expect_true(nar$details$g_lo <= 0.9734 && 0.9734 <= nar$details$g_hi)
  expect_true(nar$details$g_edge)
  expect_false(nar$details$guards[["g_in_ci"]])
  # the F grid ends below the planted F: the maximum sits at the edge, not unimodal
  edge <- fit_offset_F(sce, g = 0.97, method = "mixture", F_grid = seq(-0.4, 0.1, by = 0.01), g_range = 0.01)
  expect_equal(edge$F, 0.1)
  expect_true(edge$details$F_edge)
  expect_false(edge$details$guards[["unimodal"]])
  expect_equal(edge$reason, "multimodal")
  expect_equal(fit_offset_F(sce[, 1:4], g = 0.97)$reason, "too_few_cells")
})

test_that("fit_offset_F (pairs) recovers F with spacing 2, and the spacing check catches a wrong g", {
  sce <- f_sce(c(rep(2, 30), rep(4, 15)), F = 0.2, g = 0.97)
  # with 15 G2 cells and 1.5% per-cell scatter the pair medians are noisy (12 seeds: F 0.10-0.29, spacing
  # 1.92-2.10, g_spacing2 0.963-0.979); this seed: F 0.17, spacing 2.01
  fp <- fit_offset_F(sce, g = 0.97, method = "pairs", B = 300)
  expect_true(fp$identified)
  expect_true(fp$lo <= 0.2 && 0.2 <= fp$hi)
  expect_lt(abs(fp$F - 0.2), 0.1)
  expect_lt(abs(fp$details$spacing - 2), 0.1)
  expect_true(fp$details$spacing_lo < 2 && 2 < fp$details$spacing_hi)
  expect_equal(fp$details$n_pairs, 450L)
  expect_lt(abs(fp$details$g_spacing2 / 0.97 - 1), 0.01)
  expect_lt(abs(fp$details$F_G1 - 0.2), 0.03)
  expect_equal(fp$details$labels, "adjacency")
  # g 2% too high: G1 and G2 move together, the spacing drops to about 1.8
  bad <- fit_offset_F(sce, g = 0.97 * 1.02, method = "pairs", B = 100)
  expect_false(bad$identified)
  expect_equal(bad$reason, "spacing")
  expect_lt(bad$details$spacing, 1.9)
  # mixture labels and random pairs give the same answer
  fm <- fit_offset_F(sce, g = 0.97, method = "pairs", labels = "mixture", n_pairs = 100, B = 100)
  expect_equal(fm$details$n_pairs, 100L)
  expect_lt(abs(fm$F - fp$F), 0.03)
  expect_equal(c(fm$n_G1, fm$n_G2), c(30L, 15L))
  # n_pairs must be at least 1; no eligible cell is too_few_cells whatever the labels
  expect_error(fit_offset_F(sce, g = 0.97, method = "pairs", n_pairs = 0), "n_pairs")
  expect_equal(fit_offset_F(sce, g = 0.97, method = "pairs", min_fragments = 1e12)$reason, "too_few_cells")
})

test_that("fit_offset_F uses the expectation g was fitted with", {
  sce <- f_sce(c(rep(2, 30), rep(4, 15)), F = 0.2, g = 0.97)
  SummarizedExperiment::assay(sce, "overlap_E_mask") <- SummarizedExperiment::assay(sce, "overlap_E_panel") / 1.02
  # r_mask = 1.02 r_panel, so g_mask = 1.02 g_panel gives the same K and F
  g_mask <- list(g = 0.97 * 1.02, lo = 0.98, hi = 0.99, params = list(expectation = "mask"))
  fp <- fit_offset_F(sce, g = 0.97, method = "pairs", B = 100)
  fm <- fit_offset_F(sce, g = g_mask, method = "pairs", B = 100)
  expect_equal(fm$F, fp$F)
  expect_equal(fm$details$expectation, "mask")
  expect_true(is.na(fp$details$expectation))
  # colData summary from the other expectation: warned; from the same one: silent
  expect_warning(fit_offset_F(cell_overlap_summary(sce, g = 0.97), g = g_mask, method = "pairs", B = 20), "expectation")
  expect_warning(fit_offset_F(cell_overlap_summary(sce, g = 0.97 * 1.02, expectation = "mask"), g = g_mask,
                              method = "pairs", B = 20), NA)
})

test_that("fit_offset_F eligibility: S phase, multi-cell wells, excluded wells, flatness; g from fit_overlap_g_pairs", {
  sce <- f_sce(c(rep(2, 30), rep(4, 15)), F = 0.2, g = 0.97)
  sce$s_phase <- c(rep(FALSE, 40), rep(TRUE, 5))                 # 5 G2 cells in S phase
  sce$n_cells <- c(2, rep(1, 44))                                # a 2-cell well
  sce$bad <- c(FALSE, TRUE, rep(FALSE, 43))                      # an excluded well
  S <- SummarizedExperiment::assay(sce, "segmented"); S[1:300, 3] <- S[1:300, 3] * 2   # a non-flat cell
  SummarizedExperiment::assay(sce, "segmented") <- S
  fit <- fit_offset_F(sce, g = list(g = 0.97, lo = 0.96, hi = 0.98), method = "pairs", cells_per_well = "n_cells",
                      exclude_col = "bad", B = 100)
  expect_equal(fit$n_cells, 45L - 5L - 3L)
  expect_equal(c(fit$n_G1, fit$n_G2), c(27L, 10L))
  expect_false(any(c("cell1", "cell2", "cell3", paste0("cell", 41:45)) %in% fit$details$cells))
  expect_equal(fit$details$g_ci, c(0.96, 0.98))
  expect_true(fit$identified)
  # fewer G2 cells than min_g2
  expect_equal(fit_offset_F(sce, g = 0.97, method = "pairs", min_g2 = 12, B = 50)$reason, "insufficient_G2")
  expect_error(fit_offset_F(sce, g = NA), "positive")
  # the weighted median is the median of the repeated values; zero weights drop values
  expect_equal(calib_wmedian(c(3, 1, 2, 10), c(1, 1, 1, 1)), median(c(3, 1, 2, 10)))
  expect_equal(calib_wmedian(c(3, 1, 2), c(2, 0, 3)), median(c(3, 3, 2, 2, 2)))
  expect_equal(calib_wmedian_sorted(c(1, 2, 3, 4), c(0, 2, 0, 1)), 2)
  expect_true(is.na(calib_wmedian(c(1, 2), c(0, 0))))
})
