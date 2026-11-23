# HMM ceiling "cap-9" (1.9.0, design R1): identified bins, hmm_ploidy anchored on them, the above_range reasons,
# the copyCall anchor and the overlap_qc value. The scenarios are those of the 2026-11 prototype p6_cap8.R
# (cap_rule_v2), at the limit 9. Synthetic data only.
#
# Synthetic cells: chromosomes of 300 bins; copy numbers laid out in blocks of 40 bins in random order (as in
# p6_cap8.R); expected overlap count E per bin = e2 * (k / 2)^2 * a lognormal bin effect, i.e. E grows with the
# square of the fragments as in helper-qc.R (75 at 2 copies, 300 at 4, 1875 at 10); overlaps
# C ~ Poisson(g (k + F - 1)/(k + F) E) with g = 0.97 (given exactly to the HMM); 150 k fragments per bin;
# segmented read depth 120 k per bin with 3% noise. With E flat at 300 for every k (the prototype's choice of one
# real cell's E for all k) the diploid scenario met the 0.05 criterion in 17 of 20 seeds, against 20 of 20 here
# (p17_R1_robust.R).

cap9_layout <- function(k, w, seed, nb, block = 40) {
  kk <- rep(k, round(w * nb))
  kk <- c(kk, rep(k[length(k)], nb - length(kk)))[seq_len(nb)]
  blocks <- split(kk, ceiling(seq_along(kk) / block))
  withr::with_seed(seed, unlist(blocks[sample(length(blocks))], use.names = FALSE))
}
cap9_cell <- function(k, w = 1, seed, F_well = 0, n_per_copy = 150, nb = 2400) {
  list(k = cap9_layout(k, w, seed, nb), seed = seed, F_well = F_well, n_per_copy = n_per_copy)
}
# offset_in_depth = TRUE: the well offset also enters E, the fragments and the read depth (k + F_well copies of DNA,
# as in test-cell-offset-F.R), not only the overlap rate (review T2)
cap9_sce <- function(cells, g_true = 0.97, e2 = 75, rpc = 120, seg_sd = 0.03, offset_in_depth = FALSE) {
  nb <- length(cells[[1]]$k)
  chr <- rep(as.character(seq_len(nb / 300)), each = 300)
  bin_eff <- withr::with_seed(1, exp(stats::rnorm(nb, 0, 0.3)))
  mk <- function(f) do.call(cbind, lapply(cells, f))
  dna <- function(x) if (offset_in_depth) x$k + x$F_well else x$k
  Ef <- function(x) e2 * (dna(x) / 2)^2 * bin_eff
  E <- mk(Ef)
  C <- mk(function(x) withr::with_seed(x$seed, stats::rpois(nb, g_true * (x$k + x$F_well - 1) / (x$k + x$F_well) * Ef(x))))
  N <- mk(function(x) x$n_per_copy * dna(x))
  S <- mk(function(x) withr::with_seed(x$seed + 1, dna(x) * rpc * exp(stats::rnorm(nb, 0, seg_sd))))
  R <- mk(function(x) withr::with_seed(x$seed + 2, dna(x) * rpc * exp(stats::rnorm(nb, 0, 0.1))))
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(
    overlap_N = N, overlap_C = C, overlap_E_panel = E, overlap_E_mask = E, segmented = S, reads = R))
  SummarizedExperiment::rowData(sce)$chr <- chr
  SummarizedExperiment::rowData(sce)$overlap_bin_set <- TRUE
  SummarizedExperiment::rowData(sce)$overlap_use <- TRUE
  colnames(sce) <- names(cells)
  sce
}

test_that("cap-9: the p6_cap8.R scenarios at the limit 9", {
  sc <- list(dip = cap9_cell(c(2, 4, 10, 12), c(.6, .25, .1, .05), seed = 101),
             k4 = cap9_cell(4, seed = 102), k8 = cap9_cell(8, seed = 103),
             k6_9 = cap9_cell(c(6, 9), c(.8, .2), seed = 104),
             k12 = cap9_cell(12, seed = 105), k16 = cap9_cell(16, seed = 106))
  k <- vapply(sc, function(x) x$k, numeric(2400))
  truth <- colMeans(k)
  out <- ploidy_correction(cap9_sce(sc), g = 0.97, n_cpu = 1, method = "overlap")
  H <- SummarizedExperiment::assay(out, "hmm_cn")
  expect_equal(out$hmm_max_identified_state, rep(9, 6))
  expect_equal(out$hmm_identified_bins, unname(colSums(H <= 9)))
  expect_equal(out$hmm_unidentified_frac, unname(colMeans(H > 9)))
  expect_equal(out$hmm_ploidy_raw, unname(colMeans(H)))

  # diploid with 10% of bins at 10 and 5% at 12 (and 25% at 4): the ploidy is right, 15% of bins unidentified
  expect_equal(unname(out$ploidy_source[1]), "hmm")
  expect_lt(abs(out$hmm_ploidy[1] - truth[[1]]), 0.05)
  expect_lte(abs(out$hmm_unidentified_frac[1] - 0.15), 0.03)
  expect_lt(abs(out$hmm_rpcn[1] - 120), 2)
  expect_equal(out$corr.ploidy[1], out$hmm_ploidy[1])
  # by hand: identified bins keep their state, the others take round(segmented / hmm_rpcn)
  s <- SummarizedExperiment::assay(out, "segmented")[, 1]
  cn <- ifelse(H[, 1] <= 9, H[, 1], round(s / out$hmm_rpcn[1]))
  expect_equal(out$hmm_ploidy[1], mean(cn))

  # 4 and 8 everywhere: unchanged, not above range
  expect_equal(unname(out$ploidy_source[2:3]), c("hmm", "hmm"))
  expect_identical(out$hmm_ploidy[2], out$hmm_ploidy_raw[2])
  expect_lt(max(abs(out$hmm_ploidy[2:3] - c(4, 8))), 0.05)
  expect_lt(out$hmm_unidentified_frac[3], 0.01)

  # 6 with 20% at 9: the 9-copy bins stay identified
  expect_equal(unname(out$ploidy_source[4]), "hmm")
  expect_gt(mean(H[k[, 4] == 9, 4] == 9), 0.9)
  expect_lt(out$hmm_unidentified_frac[4], 0.05)
  expect_lt(abs(out$hmm_ploidy[4] - truth[[4]]), 0.1)

  # 12 and 16 everywhere: above range by the identified share (r/g < 1, so not reason (a)), no ploidy
  expect_equal(unname(out$ploidy_source[5:6]), rep("above_range", 2))
  expect_gt(min(out$hmm_unidentified_frac[5:6]), 0.9)
  expect_true(all(is.finite(out$pooled_ploidy[5:6])))
  expect_true(all(is.na(out$corr.ploidy[5:6])))

  # copyCall: no copy above range; the unidentified bins of the diploid take their copy number from read depth
  cc <- copyCall(out, n_cpu = 1)
  cp <- SummarizedExperiment::assay(cc, "copy")
  expect_equal(cc$copy_anchor, c(rep("hmm", 4), "none", "none"))
  expect_true(all(is.na(cp[, 5:6])))
  hi <- k[, 1] >= 10
  expect_gt(mean(cp[hi, 1] == k[hi, 1]), 0.75)
  expect_gt(mean(cp[!hi, 1] == k[!hi, 1]), 0.97)
  expect_gt(mean(cp[, 2] == 4), 0.99)

  # overlap_qc: qc_above_range follows ploidy_source; qc_unidentified_frac is the HMM's share
  q <- overlap_qc(cc, adjacency = FALSE)
  expect_equal(q$qc_above_range, c(rep(FALSE, 4), TRUE, TRUE))
  expect_equal(q$qc_unidentified_frac, out$hmm_unidentified_frac)
})

test_that("copyCall anchors on identified bins; an object of 1.8.0 uses all bins, with a message", {
  # 40% of bins at 2 copies, 60% at 10 copies that the HMM read as 12 (above the ceiling)
  k <- c(rep(2, 400), rep(10, 600))
  h <- ifelse(k == 10, 12, 2)
  seg <- cbind(k * 50, k * 50, k * 50)
  reads <- seg + withr::with_seed(8, matrix(stats::rnorm(length(seg), sd = 1), ncol = 3))
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(segmented = seg, reads = reads, hmm_cn = cbind(h, h, h)))
  sce$corr.ploidy <- 2
  sce$ploidy_source <- "hmm"
  sce$hmm_max_identified_state <- c(9, NA, 12)
  out <- copyCall(sce, n_cpu = 1)
  cp <- SummarizedExperiment::assay(out, "copy")
  all_bins <- round(k * 50 / stats::median(k * 50 / h))   # 1.8.0: reads per copy from all bins (= 500/12)
  expect_equal(unname(cp[, 1]), k)                         # identified bins only: reads per copy 50
  expect_equal(unname(cp[, 2]), all_bins)                  # NA setting: all bins
  expect_equal(unname(cp[, 3]), all_bins)                  # ceiling 12: every bin identified
  expect_equal(out$copy_anchor, rep("hmm", 3))
  # an object from 1.8.0 or earlier: all bins, as before, with a message
  sce$hmm_max_identified_state <- NULL
  expect_message(old <- copyCall(sce, n_cpu = 1), "hmm_max_identified_state is missing")
  expect_equal(unname(SummarizedExperiment::assay(old, "copy")[, 1]), all_bins)
})

test_that("cap-9 settings, and pooled-ratio cells whose DNA content K - N F is above the ceiling", {
  sc <- list(dip = cap9_cell(c(2, 4, 10, 12), c(.6, .25, .1, .05), seed = 111, nb = 1200),
             k12 = cap9_cell(12, seed = 112, nb = 1200),
             pooled10 = cap9_cell(10, seed = 113, n_per_copy = 10, nb = 1200),                # 120,000 fragments
             pooled_off = cap9_cell(8, seed = 114, F_well = 1.5, n_per_copy = 12, nb = 1200),  # 2-cell well, F = 0.75
             pooled3 = cap9_cell(3, seed = 115, n_per_copy = 40, nb = 1200))
  sce <- cap9_sce(sc)
  a <- overlap_hmm(sce, g = 0.97, n_cpu = 1)
  expect_equal(unname(a$ploidy_source), c("hmm", "above_range", "above_range", "above_range", "pooled_ratio"))
  expect_lt(abs(a$pooled_ploidy[3] - 10), 0.25)          # (c): finite, above 9
  expect_lt(abs(a$pooled_ploidy[4] - 9.5), 0.25)         # the well reads 8 + 1.5 copies

  # the well offset: pooled DNA content K - N F = 8, and the HMM reads the well's own copies
  b <- overlap_hmm(sce, g = 0.97, n_cpu = 1, F = c(0, 0, 0, 0.75, 0), cells_per_well = c(1, 1, 1, 2, 1))
  expect_equal(unname(b$ploidy_source), c("hmm", "above_range", "above_range", "pooled_ratio", "pooled_ratio"))
  expect_equal(b$pooled_ploidy[4], a$pooled_ploidy[4] - 1.5)
  expect_equal(b$pooled_ploidy[-4], a$pooled_ploidy[-4])
  Ha <- SummarizedExperiment::assay(a, "hmm_cn"); Hb <- SummarizedExperiment::assay(b, "hmm_cn")
  expect_identical(Hb[, -4], Ha[, -4])
  expect_gt(mean(Hb[, 4] == 8), 0.97)
  expect_lt(mean(Ha[, 4] == 8), 0.5)

  # a higher ceiling: no bin is unidentified, hmm_ploidy is the mean state of 1.8.0
  c12 <- overlap_hmm(sce, g = 0.97, n_cpu = 1, max_identified_state = 12)
  expect_equal(unname(c12$ploidy_source), c("hmm", "hmm", "pooled_ratio", "pooled_ratio", "pooled_ratio"))
  expect_equal(c12$hmm_unidentified_frac, rep(0, 5))
  expect_identical(c12$hmm_ploidy, c12$hmm_ploidy_raw)
  expect_equal(c12$hmm_max_identified_state, rep(12, 5))
  expect_identical(SummarizedExperiment::assay(c12, "hmm_cn"), Ha)   # the raw Viterbi assay does not change

  # a stricter identified share: the diploid with 15% of its bins above 9 is above range
  d <- overlap_hmm(sce, g = 0.97, n_cpu = 1, min_identified_share = 0.9)
  expect_equal(unname(d$ploidy_source[1]), "above_range")
})

test_that("without the segmented assay, hmm_ploidy is the mean state of the identified bins, with a message", {
  sc <- list(dip = cap9_cell(c(2, 4, 10, 12), c(.6, .25, .1, .05), seed = 121, nb = 1200))
  sce <- cap9_sce(sc)
  SummarizedExperiment::assays(sce)$segmented <- NULL
  expect_message(out <- overlap_hmm(sce, g = 0.97, n_cpu = 1), "no segmented assay")
  h <- SummarizedExperiment::assay(out, "hmm_cn")[, 1]
  expect_gt(out$hmm_unidentified_frac, 0.1)
  expect_equal(out$hmm_ploidy, mean(h[h <= 9]))
  expect_true(is.na(out$hmm_rpcn))
  expect_equal(unname(out$ploidy_source), "hmm")
})

test_that("identified_ploidy: depth for unidentified bins, NA where there is no depth", {
  h <- c(rep(2, 20), 12, 12, NA, 11)
  s <- c(rep(100, 20), 500, 0, 300, 1e-4)        # 50 reads per copy; bin 22 and 24 have no depth
  v <- identified_ploidy(h, s, 9)
  expect_equal(v[["rpcn"]], 50)
  expect_equal(v[["identified_bins"]], 20)
  expect_equal(v[["unidentified_frac"]], 3 / 23)
  expect_equal(v[["ploidy"]], mean(c(rep(2, 20), 10)))
  # fewer than 10 identified bins with depth: no reads per copy, unidentified bins left out
  v2 <- identified_ploidy(c(rep(2, 5), 12, 12), c(rep(100, 5), 500, 500), 9)
  expect_true(is.na(v2[["rpcn"]]))
  expect_equal(v2[["ploidy"]], 2)
  # no HMM bins
  expect_true(all(is.na(identified_ploidy(rep(NA_real_, 5), rep(1, 5), 9)[c("ploidy", "unidentified_frac")])))
})

# ---- 1.9.0 review fixes (E6, E9, T2, T6) ----

test_that("unidentified bins without usable depth: mean of the identified states, with a message (review E6)", {
  sc <- list(dip = cap9_cell(c(2, 4, 10, 12), c(.6, .25, .1, .05), seed = 101), k4 = cap9_cell(4, seed = 102),
             k12 = cap9_cell(12, seed = 105))
  sce <- cap9_sce(sc)
  SummarizedExperiment::assay(sce, "segmented")[, c(1, 3)] <- NA_real_
  # the message names the diploid, not the above_range cell (no ploidy anyway); before: no message
  expect_message(out <- overlap_hmm(sce, g = 0.97, n_cpu = 1), "1 cell\\(s\\) have unidentified bins .*hmm_rpcn NA: dip\\)")
  h <- SummarizedExperiment::assay(out, "hmm_cn")[, 1]
  expect_true(is.na(out$hmm_rpcn[1]))
  expect_equal(out$hmm_ploidy[1], mean(h[h <= 9], na.rm = TRUE))
  expect_gt(out$hmm_unidentified_frac[1], 0.1)
  expect_equal(unname(out$ploidy_source), c("hmm", "hmm", "above_range"))
  expect_true(is.finite(out$hmm_rpcn[2]))
})

test_that("copyCall works on a one-cell object (review E9)", {
  one <- ploidy_correction(cap9_sce(list(k4 = cap9_cell(4, seed = 102))), g = 0.97, n_cpu = 1, method = "overlap")
  cc <- copyCall(one, n_cpu = 1)                           # before: 'dim(X) must have a positive length'
  cp <- SummarizedExperiment::assay(cc, "copy")
  expect_equal(ncol(cp), 1L)
  expect_equal(cc$copy_anchor, "hmm")
  expect_gt(mean(cp[, 1] == 4), 0.99)
})

test_that("cap-9: the direction of the g sensitivity at 8 copies everywhere (documents it, review T6)", {
  # a g 1% low reads more copies, 1% high fewer (about +0.9 and -0.6 here); the cap-9 claims need a calibrated g
  sce <- cap9_sce(list(k8 = cap9_cell(8, seed = 103)))
  hp <- vapply(0.97 * c(0.99, 1, 1.01), function(g) overlap_hmm(sce, g = g, n_cpu = 1)$hmm_ploidy, numeric(1))
  expect_gt(hp[1], hp[2])
  expect_gt(hp[2], hp[3])
  expect_lt(abs(hp[2] - 8), 0.05)
})

test_that("cap-9 with a well offset in the depth too: hmm_ploidy reads low (documented limit, review T2)", {
  # 0.3 foreign copies also add read depth, so hmm_rpcn is inflated and the 10-12-copy bins read about one copy
  # low: hmm_ploidy about 0.15 below the truth here (beyond the 0.05 of the cap-9 criterion, which holds at F = 0).
  # F_cell itself is right.
  c1 <- cap9_cell(c(2, 4, 10, 12), c(.6, .25, .1, .05), seed = 101, F_well = 0.3)
  o <- ploidy_correction(cap9_sce(list(dip = c1), offset_in_depth = TRUE), g = 0.97, F = "cell", n_cpu = 1, method = "overlap")
  expect_lt(abs(o$F_cell - 0.3), 3 * o$F_cell_se)
  d <- o$hmm_ploidy - mean(c1$k)
  expect_lt(d, 0)
  expect_gt(d, -0.25)
})
