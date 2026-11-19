# 1.11.0 (TODO R3-R6, R8): the excess as A / k with one A per cell, the scale from the overlaps, and the
# descriptive Tn5 columns. Synthetic data only.

# cells x bins: 4 autosomes x 300 bins (+ chrX with 100 bins when x_copy is given). profiles: one integer copy
# vector (length 1200) per cell. N ~ Poisson(60 k); E = (60 k)^2 / 100; C ~ Poisson(g E (k - 1 + A) / k);
# segmented = 1.7 k with 1% jitter per run of constant copy number inside a chromosome.
excess_sce <- function(profiles, A = 0.1, g = 0.97, seed = 1, x_copy = NULL, index = NULL) {
  set.seed(seed)
  nc <- length(profiles); A <- rep_len(A, nc); chr <- rep(as.character(1:4), each = 300)
  one <- function(k, a, chr_k) {
    N <- stats::rpois(length(k), 60 * k); E <- (60 * k)^2 / 100
    C <- stats::rpois(length(k), g * E * (k - 1 + a) / k)
    run <- cumsum(c(TRUE, diff(k) != 0 | chr_k[-1] != chr_k[-length(k)]))
    seg <- 1.7 * k * (1 + stats::rnorm(max(run), 0, 0.01))[run]
    if (!is.null(index)) E <- E * (1 + (index - 1) / pmax(N, 1))   # an expectation that is too high, as with clustered counts
    list(N = N, C = C, E = E, seg = seg)
  }
  cells <- lapply(seq_len(nc), function(j) one(profiles[[j]], A[j], chr))
  mk <- function(what) vapply(cells, function(x) as.numeric(x[[what]]), numeric(1200))
  M <- list(overlap_N = mk("N"), overlap_C = mk("C"), overlap_E_panel = mk("E"), segmented = mk("seg"))
  if (!is.null(x_copy)) {                                # chrX is drawn after the autosomes: these do not change
    xc <- lapply(seq_len(nc), function(j) one(rep(x_copy, 100), A[j], rep("X", 100)))
    mx <- function(what) vapply(xc, function(x) as.numeric(x[[what]]), numeric(100))
    M <- Map(rbind, M, list(mx("N"), mx("C"), mx("E"), mx("seg"))); chr <- c(chr, rep("X", 100))
  }
  sce <- SingleCellExperiment::SingleCellExperiment(assays = M)
  SummarizedExperiment::rowData(sce)$chr <- chr
  SummarizedExperiment::rowData(sce)$overlap_bin_set <- TRUE
  colnames(sce) <- paste0("cell", seq_len(nc))
  if (!is.null(index)) sce$depth_index <- index
  sce
}
flat <- function(k) rep(k, 1200)
# the synthetic cells are small (about 1.4e5 fragments at 2 copies): lower the fragment limit of the package default
fit_A <- function(...) cell_excess_A(..., min_fragments = 1e4)
aneu <- c(rep(2, 300), rep(3, 300), rep(4, 150), rep(2, 150), rep(2, 300))   # chr1 2, chr2 3, chr3 4|2, chr4 2

test_that("flat diploid cells get the scale 2 and their excess", {
  out <- fit_A(excess_sce(rep(list(flat(2)), 16), A = 0.1, seed = 21), g = 0.97)
  expect_true(all(out$scale_k == 2))
  expect_true(all(out$A_status == "ok"))
  expect_equal(mean(out$A_cell), 0.1, tolerance = 0.1)
  expect_true(all(abs(out$A_cell - 0.1) < 0.05))
  expect_true(all(SummarizedExperiment::assay(out, "copy_A") == 2))
  expect_true(all(out$scale_posterior > 0.9))
})

test_that("noise segments of the depth do not change the scale or the copy numbers", {
  # as in real cells: a fifth of each diploid cell lies in segments whose depth is 30% too high or too low,
  # while their overlaps are those of 2 copies
  sce <- excess_sce(rep(list(flat(2)), 16), A = 0.1, seed = 31)
  S <- SummarizedExperiment::assay(sce, "segmented")
  for (j in 1:16) { S[101:160, j] <- S[101:160, j] * 1.3; S[401:460, j] <- S[401:460, j] * 0.7
    S[701:760, j] <- S[701:760, j] * 1.3; S[1001:1060, j] <- S[1001:1060, j] * 0.7 }
  SummarizedExperiment::assay(sce, "segmented") <- S
  out <- fit_A(sce, g = 0.97)
  expect_true(all(out$scale_k == 2))
  expect_true(all(abs(out$A_cell - 0.1) < 0.05))
  expect_gt(mean(SummarizedExperiment::assay(out, "copy_A") == 2), 0.99)
  expect_true(all(out$A_status == "ok"))
})

test_that("aneuploid cells: every copy state and a larger excess are recovered", {
  out <- fit_A(excess_sce(rep(list(aneu), 12), A = 0.2, seed = 22), g = 0.97)
  expect_true(all(out$scale_k == 2))
  expect_equal(mean(SummarizedExperiment::assay(out, "copy_A") == aneu), 1)
  expect_equal(mean(out$A_cell), 0.2, tolerance = 0.1)
  expect_true(all(out$A_states == 3))
  expect_equal(out$scale_ploidy, rep(mean(aneu), 12))
})

test_that("a flat cell at 4 copies is placed by the prior of its group", {
  prof <- c(rep(list(flat(2)), 16), rep(list(flat(4)), 3))
  out <- fit_A(excess_sce(prof, A = 0.1, seed = 23), g = 0.97)
  expect_equal(out$scale_k, c(rep(2, 16), rep(4, 3)))
  expect_true(all(abs(out$A_cell - 0.1) < 0.06))
  expect_true(all(out$A_status == "ok"))
  expect_equal(out$A_prior[17], stats::median(out$A_prior), tolerance = 1e-8)
})

test_that("a cell with high states only is flagged", {
  prof <- c(rep(list(flat(2)), 16), list(flat(6)))
  out <- fit_A(excess_sce(prof, A = 0.1, seed = 24), g = 0.97)
  expect_equal(out$scale_k[17], 6)
  # 6 against 7 copies is inside a 2% error of the rate: the cell is flagged, not called with confidence
  expect_true(out$A_status[17] %in% c("ambiguous", "no_low_state"))
  expect_true(all(out$A_status[1:16] == "ok"))
  # with a smaller error of the rate the scale is clear, and the missing low state is the flag
  out2 <- fit_A(excess_sce(prof, A = 0.1, seed = 24), g = 0.97, sigma = 0.002)
  expect_equal(out2$A_status[17], "no_low_state")
})

test_that("chrX is in no fit and gets its copy number afterwards (R3)", {
  with_x <- fit_A(excess_sce(rep(list(aneu), 8), A = 0.15, seed = 25, x_copy = 1), g = 0.97)
  no_x <- fit_A(excess_sce(rep(list(aneu), 8), A = 0.15, seed = 25), g = 0.97)
  expect_equal(with_x$A_cell, no_x$A_cell)
  expect_equal(with_x$scale_rpcn, no_x$scale_rpcn)
  expect_true(all(SummarizedExperiment::assay(with_x, "copy_A")[1201:1300, ] == 1))
})

test_that("an aneuploid cell with an excess far from its group is flagged, at the right scale", {
  # states 1, 2 and 3: the one-copy state fixes the scale, whatever the prior says
  aneu1 <- c(rep(1, 300), rep(2, 300), rep(3, 300), rep(2, 300))
  out <- fit_A(excess_sce(rep(list(aneu1), 13), A = c(rep(0.1, 12), 0.3), seed = 26), g = 0.97)
  expect_equal(out$scale_k[13], 2)
  expect_equal(out$A_status[13], "off_prior")
  expect_true(all(out$A_status[1:12] == "ok"))
})

test_that("the tau switch removes an expectation that is too high (R6)", {
  sce <- excess_sce(rep(list(aneu), 12), A = 0.15, seed = 27, index = 5)
  off <- fit_A(sce, g = 0.97)
  on <- fit_A(sce, g = 0.97, tau = "cell")
  expect_lt(mean(off$A_cell), 0.13)
  expect_equal(mean(on$A_cell), 0.15, tolerance = 0.1)
  sce$depth_index <- 1
  expect_equal(fit_A(sce, g = 0.97, tau = "cell")$A_cell, off$A_cell)
})

test_that("the rate switch and the covariates of the prior work", {
  sce <- excess_sce(rep(list(aneu), 12), A = 0.15, seed = 28)
  a0 <- fit_A(sce, g = 0.97)$A_cell
  a1 <- fit_A(sce, g = 0.97, rate = -0.02)$A_cell
  expect_true(all(a1 > a0))
  # an excess that follows a covariate: the prior centre follows it too
  hop <- seq(0.01, 0.04, length.out = 30)
  sce <- excess_sce(rep(list(flat(2)), 30), A = 0.05 + 5 * hop, seed = 29); sce$hop <- hop
  out <- fit_A(sce, g = 0.97, prior_covariates = "hop")
  expect_gt(stats::cor(out$A_prior, hop), 0.99)
  expect_true(all(out$scale_k == 2))
})

test_that("cell_excess_A checks its input and gives NA for cells without data", {
  sce <- excess_sce(rep(list(flat(2)), 8), seed = 30)
  expect_error(fit_A(sce, g = 0.97, tau = "cell"), "depth_index")
  expect_error(fit_A(sce, g = 0.97, group = "nope"), "group")
  expect_error(fit_A(sce, g = 0.97, prior_covariates = "nope"), "prior_covariates")
  N <- SummarizedExperiment::assay(sce, "overlap_N"); N[, 3] <- 0
  SummarizedExperiment::assay(sce, "overlap_N") <- N
  out <- fit_A(sce, g = 0.97)
  expect_equal(out$A_status[3], "no_estimate")
  expect_true(is.na(out$A_cell[3]))
  expect_true(all(is.na(SummarizedExperiment::assay(out, "copy_A")[, 3])))
  SummarizedExperiment::assays(sce)$segmented <- NULL
  expect_error(fit_A(sce, g = 0.97), "segmented")
})

test_that("the excess is not negative, and a cell at the lower limit is flagged (1.11.1)", {
  sce <- excess_sce(rep(list(aneu), 16), A = 0, seed = 32)
  out <- fit_A(sce, g = 0.97)
  expect_true(all(out$A_cell >= 0))
  expect_true(all(out$scale_k == 2))
  at <- out$A_cell <= 0.005
  expect_true(any(at))
  expect_true(all(out$A_status[at] %in% c("at_limit", "ambiguous", "no_low_state")))
  expect_true(any(out$A_status == "at_limit"))
  expect_false(any(out$A_status[!at] == "at_limit"))
  expect_true(all(is.na(out$A_cell_se[at])))
  # with the limit of 1.11.0 the estimates of these cells scatter around 0, far from that limit: no flag
  old <- fit_A(sce, g = 0.97, A_bounds = c(-0.05, 0.9))
  expect_true(any(old$A_cell < 0))
  expect_false(any(old$A_status == "at_limit"))
  # cells with a clear excess are not flagged
  expect_false(any(fit_A(excess_sce(rep(list(aneu), 8), A = 0.15, seed = 33), g = 0.97)$A_status == "at_limit"))
  # the flag follows the limit that is given, not the default: hand-set limit 0.05, cells with A = 0.05
  hand <- fit_A(excess_sce(rep(list(aneu), 16), A = 0.05, seed = 34), g = 0.97, A_bounds = c(0.05, 0.9), prior = c(0.15, 0.15))
  expect_true(all(hand$A_cell >= 0.05))
  expect_equal(hand$A_status == "at_limit", hand$A_cell <= 0.055)
  expect_error(fit_A(sce, g = 0.97, A_bounds = c(0.9, 0)), "A_bounds")
  expect_error(fit_A(sce, g = 0.97, A_bounds = c(0.2, 0.9)), "prior")
})

test_that("a flat cell with an excess far above its group: the scale with the limit 0 and with the old limit (1.11.1)", {
  # 16 flat diploid cells with A = 0.06 and one with a larger excess. Its rate at 2 copies, (1 + A) / 2, is close
  # to the rate of 3 copies with a negative excess. Counts over 4 seeds, because single seeds can flip.
  one <- function(a, s, ...) {
    sce <- excess_sce(c(rep(list(flat(2)), 16), list(flat(2))), A = c(rep(0.06, 16), a), seed = s)
    out <- fit_A(sce, g = 0.97, ...)
    list(k = out$scale_k[17], status = out$A_status[17], group_ok = all(out$scale_k[1:16] == 2))
  }
  seeds <- 101:104
  # A = 0.25: the old limit puts the cell at 3 copies with A = -0.05; the limit 0 keeps it at 2 copies
  old <- lapply(seeds, function(s) one(0.25, s, A_bounds = c(-0.05, 0.9)))
  new <- lapply(seeds, function(s) one(0.25, s))
  expect_gte(sum(vapply(old, function(x) x$k == 3, logical(1))), 3)
  expect_gte(sum(vapply(new, function(x) x$k == 2, logical(1))), 3)
  expect_true(all(vapply(new, function(x) x$group_ok, logical(1))))
  # A = 0.31: the cell stays at 3 copies (known limit of the fix), but it is now flagged
  far <- lapply(seeds, function(s) one(0.31, s))
  expect_gte(sum(vapply(far, function(x) x$k == 3 && x$status %in% c("at_limit", "ambiguous"), logical(1))), 3)
  expect_gte(sum(vapply(far, function(x) x$status == "at_limit", logical(1))), 3)
})

test_that("the prior of the second pass is not built from values cut at the limit (1.11.1)", {
  # a group with an excess of 0.02: half of the first-pass estimates would be cut at 0
  out <- fit_A(excess_sce(rep(list(aneu), 30), A = 0.02, seed = 35), g = 0.97)
  free <- fit_A(excess_sce(rep(list(aneu), 30), A = 0.02, seed = 35), g = 0.97, A_bounds = c(-0.5, 0.9))
  expect_equal(out$A_prior[1], free$A_prior[1], tolerance = 0.005)
  expect_equal(out$A_prior_sd[1], free$A_prior_sd[1], tolerance = 0.005)
  expect_true(all(out$scale_k == 2))
})

test_that("count_sisters counts same-orientation and opposite-orientation shared ends (R8)", {
  bed <- data.table::data.table(
    Chr = c("chr1", "chr1", "chr1", "chr1", "chr1", "chr1", "chr2"),
    Start = c(100, 100, 500, 500, 900, 800, 100),
    End = c(300, 250, 700, 650, 1000, 1000, 300),
    Strandedness = c("+/-", "+/-", "+/-", "-/+", "+/-", "+/-", "+/-"))
  s <- count_sisters(bed)
  expect_equal(unname(s[["fragments"]]), 7)
  expect_equal(unname(s[["same"]]), 2)       # one shared start, one shared end, same orientation
  expect_equal(unname(s[["opp"]]), 1)        # one start shared by the two orientations
  expect_true(is.na(count_sisters(bed[1])[["same"]]))
})

test_that("tn5_loading follows the hand calculation (R8)", {
  N <- matrix(100, 400, 3)
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(overlap_N = N, overlap_D_sig = N * 0.05, overlap_D_bg = N * 0))
  SummarizedExperiment::rowData(sce)$chr <- rep(c("1", "2"), each = 200)
  SummarizedExperiment::rowData(sce)$overlap_bin_set <- TRUE
  expect_error(tn5_loading(sce), "dup_rate")
  sce$dup_rate <- c(0.018, 0.009, NA)
  out <- tn5_loading(sce, capture_penalty = 0.6)
  expect_equal(out$tn5_capture, rep(0.05, 3))
  expect_equal(out$tn5_halfsite_rate, c(1, 0.5, NA))          # 0.018 / (0.05 x 0.36)
  expect_equal(out$tn5_poorly_loaded, c(0.5, 1 / 3, NA))
  expect_error(tn5_loading(sce, capture_penalty = 1.5), "capture_penalty")
})
