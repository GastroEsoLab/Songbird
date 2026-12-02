# 1.18.0 (TODO B1, B3, B4): the block model. cell_block_model() and its internals, the functions that prepare its
# inputs (dispense_blocks(), average_profile(), hop_donor_profile()) and ploidy_correction(), whose default method
# it is. Synthetic data only.

# The synthetic cells come from block_sce() in helper-block.R: they are drawn from the model with known A, phi, h
# and g. block_cells() = 3 dispense blocks of 12 cells; block_fit() = cell_block_model with the fragment limits of
# these small cells; block_fixed() = the same with the true constants given (no pass 1).
asy <- function(x, a) SummarizedExperiment::assay(x, a)
cdf <- function(x) as.data.frame(SummarizedExperiment::colData(x))
bmod <- function(x) S4Vectors::metadata(x)$block_model
truth_of <- function(x) S4Vectors::metadata(x)$truth
coarse <- seq(0, 0.4, by = 0.05)                               # a short grid of the ambient amount, for the small objects
ex_cols <- c("A_cell", "A_cell_se", "A_prior", "A_prior_sd", "scale_k", "scale_ploidy", "scale_rpcn", "scale_posterior",
             "A_states", "A_min_state", "A_status")
block_cols <- c("block_id", "block_A", "block_phi", "block_h", "block_pooled", "block_deep", "block_fragments", "f_ambient",
                "f_hopping", "scale_lead", "scale_lead_depth", "scale_lead_overlap", "overlap_misfit", "qc_low_depth")
# the columns that overlap_adjacency_qc writes for a fit of the block model
adj_qc_cols <- c("adjacency_scale", "overlap_agreement", "adjacency_agreement", "overlap_adjacency_share", "qc_overlap_adjacency")
# E-weighted mean of a profile q (one value per bin) over the bins of the fitted segments of cell j: the weights of
# f_ambient and f_hopping. For objects without masked or near-empty bins inside a segment.
seg_mean <- function(out, q, j) {
  s <- bmod(out)$segments; s <- s[s$cell == colnames(out)[j], ]
  r <- unlist(Map(seq, s$row_first, s$row_last)); E <- asy(out, "overlap_E_panel")[r, j]
  sum(E * q[r]) / sum(E)
}
# objects without assays that the functions under test do not read: wells of a chip
well_sce <- function(row, col, ids = NULL) {
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(x = matrix(0, 2, length(row))))
  colnames(sce) <- if (is.null(ids)) sprintf("SYN-A-R%02d-C%02d", row, col) else ids
  sce
}

# ---- cell_block_model: the two passes ----------------------------------------------------------------------------

test_that("the block constants are recovered and every cell is called at its ploidy and its copy numbers (1.18.0)", {
  sce <- block_cells(); tr <- truth_of(sce)
  out <- block_fitted()
  md <- bmod(out); con <- md$constants
  expect_equal(con$block, names(block_truth$phi))
  expect_equal(con$cells, rep(12L, 3))
  # the ambient amount of each block (0, 0.10, 0.25 copies), by profile likelihood
  expect_true(all(abs(con$phi_b - block_truth$phi) < 0.03))
  expect_equal(con$phi_at_bound, c(TRUE, FALSE, FALSE))                 # block 1 has no ambient DNA: the top is at 0
  expect_true(all(is.finite(con$phi_boot_sd)) && all(con$phi_boot_lo <= con$phi_boot_hi))
  # A of each block (0.03, 0.04, 0.06) from the crossings per fragment
  expect_equal(con$rho_b, as.numeric(tapply(sce$cross_pairs, sce$dispense_block, sum) /
                                       tapply(sce$cross_fragments, sce$dispense_block, sum)))
  expect_true(all(abs(con$A_b - block_truth$A) < 0.01))
  expect_false(any(con$pooled))
  expect_true(all(con$cells_ok >= 8L & con$cells_ok <= con$cells))
  # every cell at its true ploidy and copy numbers
  expect_true(all(is.finite(out$scale_rpcn)))
  expect_lt(max(abs(out$scale_ploidy - tr$ploidy)), 0.01)
  expect_equal(unname(asy(out, "copy_A")), tr$k)
  expect_equal(out$scale_k, apply(tr$k, 2, stats::median))               # copies of the reference depth level: 2 or 4
  expect_true(all(out$A_status[out$scale_k == 2] == "ok"))
  # the terms used for a cell are those of its block
  i <- match(sce$dispense_block, con$block)
  expect_equal(out$block_id, sce$dispense_block)
  expect_equal(out$block_A, con$A_b[i]); expect_equal(out$A_cell, out$block_A)
  expect_equal(out$block_phi, con$phi_b[i])
  expect_equal(out$block_h, sce$contam_hop)
  expect_true(all(out$block_deep)); expect_false(any(out$block_pooled)); expect_false(any(out$qc_low_depth))
  expect_lt(max(abs(out$overlap_misfit)), 0.03)                           # observed / expected overlaps - 1
  # one likelihood curve per block and one for all blocks; the top of each curve is its zero
  pr <- md$profile
  expect_named(pr, c("block", "phi", "ll", "rel", "cells"))
  expect_equal(unique(pr$block), c("b1", "b2", "b3", "(pooled)"))
  expect_equal(pr$phi, rep(md$settings$phi_grid, 4))
  expect_equal(as.numeric(tapply(pr$rel, pr$block, max)), rep(0, 4))
  top <- vapply(names(block_truth$phi), function(b) pr$phi[pr$block == b][which.max(pr$ll[pr$block == b])], 0)
  expect_true(all(abs(top - block_truth$phi) <= 0.025))
  expect_equal(unique(pr$cells[pr$block == "(pooled)"]), 36L)
  expect_named(md$pooled, c("rho", "A", "phi"))
  expect_equal(md$pooled$rho, sum(sce$cross_pairs) / sum(sce$cross_fragments))
  # what ran
  st <- md$settings
  expect_equal(st[c("A", "phi_b", "donor_profile", "block")], list(A = "crossings", phi_b = "profile", donor_profile = "sample",
                                                                 block = "dispense_block"))
  expect_true(st$hopping); expect_true(st$s_phase)
  expect_equal(c(st$cells_deep, st$cells_called), c(36, 36))
  expect_equal(st$phi_grid, seq(0, 0.6, by = 0.025))
  expect_equal(st[c("depth_sd", "depth_sd_deep")], list(depth_sd = 0.25, depth_sd_deep = 0.15))     # the defaults
  expect_equal(st$n_cells, 36L)                                          # cells of the object that was fitted
  # the fragments of each cell in the bins of the fit, as the fit counted them
  expect_equal(out$block_fragments, unname(colSums(asy(sce, "overlap_N"))))
})

test_that("cells whose ambient DNA has the shape of their block's average profile: phi_b is recovered (1.18.0)", {
  # all cells of the block have lost one copy of chromosome 1: the ambient DNA of the block has little of it
  k <- rep(2, 1200); k[1:300] <- 1
  prof <- lapply(1:12, function(i) { p <- k; p[600 + 20 * i + 0:99] <- 3; p })
  x <- block_sce(prof, A = 0.04, phi = 0.3, h = 0.02, seed = 41, q = "block")
  q <- truth_of(x)$q_avg[, 1]
  expect_lt(abs(mean(q[1:300]) / mean(q[301:600]) - 0.5), 0.02)
  expect_equal(average_profile(x, min_fragments = 1e5), q)               # the shape that the package builds
  out <- block_fit(x, phi_grid = coarse, n_boot = 0L)
  con <- bmod(out)$constants
  expect_lt(abs(con$phi_b - 0.3), 0.03)
  expect_lt(abs(con$A_b - 0.04), 0.01)
  expect_equal(unname(asy(out, "copy_A")), truth_of(x)$k)
  # the foreign DNA of a segment follows the shape. One block: the donors of the hopped DNA are the same cells, so
  # f = (phi_b + P h / (1 - h)) x the E-weighted mean of q over the bins of the segment
  seg <- bmod(out)$segments; j <- match(seg$cell, colnames(out)); E <- asy(x, "overlap_E_panel")
  qseg <- vapply(seq_len(nrow(seg)), function(i) {
    r <- seg$row_first[i]:seg$row_last[i]
    sum(E[r, j[i]] * q[r]) / sum(E[r, j[i]])
  }, 0)
  expect_equal(seg$f, (con$phi_b + out$scale_ploidy[j] * 0.02 / 0.98) * qseg)
  # the 1-copy segments (chromosome 1) hold half of the foreign DNA of the 2-copy segments
  expect_lt(abs(stats::median(seg$f[seg$k == 1]) / stats::median(seg$f[seg$k == 2]) - 0.5), 0.03)
})

test_that("fixed A and phi_b, as numbers or as vectors named by block, skip pass 1 and are used as given (1.18.0)", {
  sce <- block_cells(); tr <- truth_of(sce)
  bare <- sce; bare$cross_pairs <- NULL; bare$cross_fragments <- NULL    # a fixed A needs no crossings
  out <- block_fit(bare, A = block_truth$A, phi_b = block_truth$phi)
  md <- bmod(out); con <- md$constants
  expect_null(md$profile)
  expect_equal(md$settings[c("A", "phi_b")], list(A = "fixed", phi_b = "fixed"))
  expect_equal(con$A_b, unname(block_truth$A)); expect_equal(con$phi_b, unname(block_truth$phi))
  expect_true(all(is.na(con$rho_b))); expect_true(all(is.na(con$phi_at_bound))); expect_false(any(con$pooled))
  expect_equal(out$block_A, unname(block_truth$A[sce$dispense_block]))
  expect_equal(out$block_phi, unname(block_truth$phi[sce$dispense_block]))
  expect_equal(out$A_cell, out$block_A)
  expect_equal(md$pooled[c("A", "phi")], list(A = 0.04, phi = 0.10))     # for cells without a block: the median of the blocks
  expect_equal(unname(asy(out, "copy_A")), tr$k)
  # the names decide, not the order
  expect_identical(cdf(block_fit(bare, A = rev(block_truth$A), phi_b = rev(block_truth$phi))), cdf(out))
  # one number for all blocks
  one <- block_fit(bare, A = 0.05, phi_b = 0.2)
  expect_equal(one$block_A, rep(0.05, 36)); expect_equal(one$A_cell, rep(0.05, 36))
  expect_equal(one$block_phi, rep(0.2, 36)); expect_equal(bmod(one)$constants$phi_b, rep(0.2, 3))
  # fixed constants need no deep cell
  none <- block_fit(bare, A = 0.04, phi_b = 0.1, deep_fragments = 1e9)
  expect_true(all(is.finite(none$scale_rpcn))); expect_false(any(none$block_deep)); expect_true(all(none$qc_low_depth))
  expect_equal(bmod(none)$constants$cells, rep(0L, 3))
  # one of the two fixed: the other one is measured
  b2 <- sce[, 13:24]
  fa <- block_fit(bare[, 13:24], A = 0.04, phi_grid = coarse, n_boot = 0L)          # phi_b by profile; no crossings needed
  expect_equal(bmod(fa)$settings[c("A", "phi_b")], list(A = "fixed", phi_b = "profile"))
  expect_equal(bmod(fa)$constants$A_b, 0.04); expect_true(is.na(bmod(fa)$constants$rho_b))
  expect_lt(abs(bmod(fa)$constants$phi_b - 0.10), 0.03)
  expect_true(all(is.na(bmod(fa)$constants[c("phi_boot_lo", "phi_boot_hi", "phi_boot_sd")])))   # n_boot = 0: no range
  fp <- block_fit(b2, phi_b = 0.1)                                                  # A from the crossings
  expect_equal(bmod(fp)$settings[c("A", "phi_b")], list(A = "crossings", phi_b = "fixed"))
  expect_null(bmod(fp)$profile)
  expect_equal(bmod(fp)$constants$phi_b, 0.1); expect_lt(abs(bmod(fp)$constants$A_b - 0.04), 0.01)
  # a vector must name every block; A lies in [0, 1), phi_b is not negative
  expect_error(block_fit(bare, A = c(b1 = 0.03, b2 = 0.04), phi_b = 0.1), "named by block")
  expect_error(block_fit(bare, A = c(0.03, 0.04, 0.06), phi_b = 0.1), "named by block")
  expect_error(block_fit(bare, A = 0.04, phi_b = c(0, 0.1, 0.25)), "named by block")
  expect_error(block_fit(bare, A = 1, phi_b = 0.1), "A must lie in")
  expect_error(block_fit(bare, A = -0.01, phi_b = 0.1), "A must lie in")
  expect_error(block_fit(bare, A = "a", phi_b = 0.1), "A must lie in")
  expect_error(block_fit(bare, A = 0.04, phi_b = -0.1), "phi_b must be")
})

test_that("a block with too few deep cells, and cells without a block, take the pooled constants (1.18.0)", {
  x <- block_cells()[, 1:24]
  x$dispense_block[21:24] <- "b9"                                        # 4 deep cells: fewer than min_block_cells
  x$dispense_block[11:12] <- NA
  out <- block_fit(x, min_block_cells = 5L, phi_grid = coarse, n_boot = 0L)
  md <- bmod(out); con <- md$constants
  expect_equal(con$block, c("b1", "b2", "b9"))
  expect_equal(con$cells, c(10L, 8L, 4L))
  expect_equal(con$pooled, c(FALSE, FALSE, TRUE))
  # pooled: all deep cells of the object, the cells without a block included
  expect_equal(md$pooled$rho, sum(x$cross_pairs) / sum(x$cross_fragments))
  expect_equal(md$pooled$phi, block_vertex(coarse, md$profile$ll[md$profile$block == "(pooled)"]))
  expect_equal(unique(md$profile$cells[md$profile$block == "(pooled)"]), 24L)
  expect_true(md$pooled$phi > con$phi_b[1] && md$pooled$phi < con$phi_b[2])          # between the two large blocks
  expect_equal(con[3, c("rho_b", "A_b", "phi_b")], data.frame(rho_b = md$pooled$rho, A_b = md$pooled$A, phi_b = md$pooled$phi),
               ignore_attr = TRUE)
  # the large blocks keep their own constants
  expect_equal(con$rho_b[1:2], c(sum(x$cross_pairs[1:10]) / sum(x$cross_fragments[1:10]),
                                 sum(x$cross_pairs[13:20]) / sum(x$cross_fragments[13:20])))
  expect_lt(abs(con$phi_b[1] - 0), 0.03); expect_lt(abs(con$phi_b[2] - 0.10), 0.04)
  # the cells
  small <- 21:24; nob <- 11:12
  expect_equal(out$block_pooled, seq_len(24) %in% c(small, nob))
  expect_equal(out$block_phi[c(small, nob)], rep(md$pooled$phi, 6))
  expect_equal(out$block_A[c(small, nob)], rep(md$pooled$A, 6))
  expect_equal(out$block_id, x$dispense_block); expect_true(all(is.na(out$block_id[nob])))
  expect_true(all(is.finite(out$scale_rpcn)))                            # every cell is called
  expect_true(all(out$block_deep))                                       # and every deep cell entered a constant
  # with the default min_block_cells = 8 the block of 8 cells, 2 of them not "ok", takes the pooled A as well
  d <- block_fit(x, phi_grid = coarse, n_boot = 0L)
  expect_equal(bmod(d)$constants$cells_ok < 8L, bmod(d)$constants$pooled)
  expect_equal(bmod(d)$constants$A_b[bmod(d)$constants$pooled], rep(bmod(d)$pooled$A, sum(bmod(d)$constants$pooled)))
})

test_that("a block without deep cells, blocks that are all too small and a block without an \"ok\" cell take pooled constants (1.18.0)", {
  tiny <- c(0, 0.1, 0.2, 0.3)
  # block b2 holds three cells below deep_fragments only
  sh <- block_sce(block_profiles(15, seed = 5, every_4n = 6), block = rep(c("b1", "b2"), c(12, 3)), A = 0.04, phi = 0.1, h = 0.02,
                  depth = c(rep(1, 12), 0.5, 0.5, 0.5), seed = 21)
  out <- block_fit(sh, phi_grid = tiny, n_boot = 0L)
  md <- bmod(out); con <- md$constants
  expect_equal(con$block, c("b1", "b2")); expect_equal(con$cells, c(12L, 0L)); expect_equal(con$pooled, c(FALSE, TRUE))
  expect_equal(unlist(con[2, c("rho_b", "A_b", "phi_b")]), unlist(md$pooled[c("rho", "A", "phi")]), ignore_attr = TRUE)
  expect_equal(con[2, c("rho_b", "A_b", "phi_b")], con[1, c("rho_b", "A_b", "phi_b")], ignore_attr = TRUE)   # pooled = block 1 here
  expect_lt(abs(con$phi_b[2] - 0.10), 0.03); expect_lt(abs(con$A_b[2] - 0.04), 0.01)
  expect_equal(out$block_pooled, rep(c(FALSE, TRUE), c(12, 3)))
  expect_false(any(out$block_deep[13:15])); expect_true(all(out$qc_low_depth[13:15]))
  expect_equal(unname(asy(out, "copy_A")), truth_of(sh)$k)
  # without deep cells the block has no average profile of its own: its ambient DNA has the shape of the sample's
  # average profile (all deep cells outside S phase), not a flat one
  q_sample <- average_profile(sh, min_fragments = 1e5)
  expect_equal(out$f_ambient[13:15], md$pooled$phi * vapply(13:15, function(j) seg_mean(out, q_sample, j), 0))
  expect_false(isTRUE(all.equal(out$f_ambient[13:15], rep(md$pooled$phi, 3))))
  expect_false(isTRUE(all.equal(out$f_ambient[1:12], rep(con$phi_b[1], 12))))
  # three blocks of 5 deep cells: every block takes the constants of all 15 cells
  y <- block_cells()[, c(1:5, 13:17, 25:29)]
  o <- block_fit(y, phi_grid = tiny, n_boot = 0L)
  c3 <- bmod(o)$constants; pl <- bmod(o)$pooled
  expect_equal(c3$cells, rep(5L, 3)); expect_true(all(c3$pooled)); expect_true(all(o$block_pooled))
  expect_equal(c3$rho_b, rep(pl$rho, 3)); expect_equal(c3$A_b, rep(pl$A, 3)); expect_equal(c3$phi_b, rep(pl$phi, 3))
  expect_equal(pl$rho, sum(y$cross_pairs) / sum(y$cross_fragments))
  expect_equal(o$block_phi, rep(pl$phi, 15)); expect_equal(o$block_A, rep(pl$A, 15))
  expect_true(all(o$block_deep)); expect_true(all(is.finite(o$scale_rpcn)))
  pr <- bmod(o)$profile                                                 # one curve, that of all cells, for every block
  for (b in c("b1", "b2", "b3")) expect_equal(pr$ll[pr$block == b], pr$ll[pr$block == "(pooled)"], info = b)
  # no cell with the status "ok" (max_low_state = 0: no cell has such a state): A of all deep cells outside S phase
  z <- block_cells()[, 13:24]
  none_ok <- block_fit(z, phi_b = 0.1, max_low_state = 0)
  expect_true(all(none_ok$A_status %in% c("no_low_state", "ambiguous")))
  expect_equal(bmod(none_ok)$constants[c("cells", "cells_ok", "pooled")], data.frame(cells = 12L, cells_ok = 0L, pooled = TRUE),
               ignore_attr = TRUE)
  expect_equal(bmod(none_ok)$constants$A_b, bmod(none_ok)$pooled$A)
  expect_lt(abs(bmod(none_ok)$constants$A_b - 0.04), 0.01)
})

test_that("an object whose cells all lack a block is called with the pooled constants (1.18.0)", {
  x <- block_cells()[, 13:24]; x$dispense_block <- NA_character_
  expect_message(out <- cell_block_model(x, g = 0.97, min_fragments = 1e4, deep_fragments = 1e5, phi_grid = coarse, n_boot = 0L,
                                         n_cpu = 1),
                 "no cell has a block label; all cells take the pooled constants")
  expect_true(all(out$block_pooled)); expect_true(all(is.finite(out$scale_rpcn)))
  expect_true(all(is.na(out$block_id)))
  expect_equal(nrow(bmod(out)$constants), 0L)                             # no block: a table without rows
  expect_named(bmod(out)$constants, c("block", "cells", "cells_ok", "rho_b", "A_b", "phi_b", "phi_at_bound", "phi_boot_lo",
                                      "phi_boot_hi", "phi_boot_sd", "pooled"))
  expect_equal(unique(bmod(out)$profile$block), "(pooled)")
  expect_lt(abs(bmod(out)$pooled$phi - 0.10), 0.03); expect_lt(abs(bmod(out)$pooled$A - 0.04), 0.01)
  expect_equal(out$block_A, rep(bmod(out)$pooled$A, 12)); expect_equal(out$block_phi, rep(bmod(out)$pooled$phi, 12))
  expect_equal(out$A_cell, out$block_A)
  expect_equal(unname(asy(out, "copy_A")), truth_of(x)$k[, 13:24])
  expect_equal(c(bmod(out)$settings$cells_deep, bmod(out)$settings$cells_called), c(12, 12))
  # the pooled constants are those of the same cells in one block, and so is every number of a cell
  own <- block_fit(block_cells()[, 13:24], phi_grid = coarse, n_boot = 0L)
  expect_equal(bmod(out)$pooled, bmod(own)$pooled)
  expect_equal(unlist(bmod(out)$pooled), unlist(bmod(own)$constants[c("rho_b", "A_b", "phi_b")]), ignore_attr = TRUE)
  same <- c(ex_cols, setdiff(block_cols, c("block_id", "block_pooled")))
  expect_identical(cdf(out)[same], cdf(own)[same])
  # an empty label is no label
  e <- x; e$dispense_block <- ""
  expect_message(em <- cell_block_model(e, g = 0.97, min_fragments = 1e4, deep_fragments = 1e5, phi_grid = coarse, n_boot = 0L,
                                        n_cpu = 1), "no cell has a block label")
  expect_true(all(is.na(em$block_id))); expect_identical(cdf(em)[c(ex_cols, block_cols)], cdf(out)[c(ex_cols, block_cols)])
  # an A that is given is the A of every cell; the ambient amount is that of all cells
  fa <- block_fit(x, A = 0.05, phi_grid = coarse, n_boot = 0L)
  expect_equal(fa$block_A, rep(0.05, 12)); expect_equal(bmod(fa)$pooled$A, 0.05); expect_true(is.na(bmod(fa)$pooled$rho))
  expect_equal(fa$block_phi, rep(bmod(fa)$pooled$phi, 12))
  expect_true(all(fa$block_pooled)); expect_equal(nrow(bmod(fa)$constants), 0L)
  expect_equal(unname(asy(fa, "copy_A")), truth_of(x)$k[, 13:24])
})

test_that("an object whose cells all lack a block is called with an ambient amount that is given (1.18.0)", {
  x <- block_cells()[, 13:24]; x$dispense_block <- NA_character_
  fx <- block_fit(x, A = 0.04, phi_b = 0.1)
  expect_equal(fx$block_A, rep(0.04, 12)); expect_equal(fx$block_phi, rep(0.1, 12))
  expect_true(all(fx$block_pooled)); expect_equal(nrow(bmod(fx)$constants), 0L)
  expect_equal(bmod(fx)$pooled[c("A", "phi")], list(A = 0.04, phi = 0.1))
  expect_null(bmod(fx)$profile)
  expect_equal(unname(asy(fx, "copy_A")), truth_of(x)$k[, 13:24])
  fp <- block_fit(x, phi_b = 0.1)                                        # A from the crossings of all cells
  expect_equal(fp$block_phi, rep(0.1, 12)); expect_equal(bmod(fp)$pooled$rho, sum(x$cross_pairs) / sum(x$cross_fragments))
  expect_lt(abs(bmod(fp)$pooled$A - 0.04), 0.01); expect_equal(fp$block_A, rep(bmod(fp)$pooled$A, 12))
  expect_equal(nrow(bmod(fp)$constants), 0L)
})

test_that("block = NULL and an absent default column give one block; another column can hold the blocks (1.18.0)", {
  x <- block_cells()[, 13:24]
  call_it <- function(obj, ...) cell_block_model(obj, g = 0.97, A = 0.04, phi_b = 0.1, min_fragments = 1e4, deep_fragments = 1e5,
                                                 n_cpu = 1, ...)
  a <- block_fit(x, block = NULL, A = 0.04, phi_b = 0.1)
  expect_equal(a$block_id, rep("all", 12)); expect_equal(bmod(a)$constants$block, "all")
  expect_true(is.na(bmod(a)$settings$block))
  expect_no_message(call_it(x, block = NULL))                           # asked for: nothing to say
  y <- x; y$dispense_block <- NULL
  expect_message(b <- call_it(y), "dispense_block")
  expect_equal(b$block_id, rep("all", 12))
  expect_identical(asy(b, "copy_A"), asy(a, "copy_A")); expect_identical(b$scale_rpcn, a$scale_rpcn)
  # with one block the constants are those of all cells
  one <- block_fit(x, block = NULL, phi_grid = coarse, n_boot = 0L)
  own <- block_fit(x, phi_grid = coarse, n_boot = 0L)                    # the same cells, all in "b2"
  expect_equal(bmod(one)$constants[-1], bmod(own)$constants[-1], ignore_attr = TRUE)
  # another column
  x$plate_part <- rep(c("p", "q"), each = 6)
  o <- block_fit(x, block = "plate_part", A = c(q = 0.05, p = 0.03), phi_b = 0.1)
  expect_equal(o$block_id, x$plate_part); expect_equal(bmod(o)$constants$block, c("p", "q"))
  expect_equal(o$block_A, rep(c(0.03, 0.05), each = 6))
  expect_error(block_fit(x, block = "nope", A = 0.04, phi_b = 0.1), "not a colData column")
  expect_error(block_fit(x, block = 3, A = 0.04, phi_b = 0.1), "block must be NULL or the name")
})

test_that("cells below deep_fragments are called with the constants of their block; below min_fragments there is no estimate (1.18.0)", {
  dp <- c(rep(1, 12), 0.5, 0.5, 0.5, 0.05, 0.05)                         # about 145k, 73k and 7k fragments at 2 copies
  sh <- block_sce(block_profiles(17, seed = 5, every_4n = 6), A = 0.04, phi = 0.1, h = 0.02, depth = dp, seed = 21)
  deep <- 1:12; low <- 13:15; none <- 16:17
  out <- block_fit(sh, phi_grid = coarse, n_boot = 0L)
  md <- bmod(out); con <- md$constants
  expect_equal(con$cells, 12L)
  expect_lt(abs(con$phi_b - 0.10), 0.03); expect_lt(abs(con$A_b - 0.04), 0.01)
  expect_equal(out$block_deep, seq_len(17) %in% deep)
  expect_equal(out$qc_low_depth, c(rep(FALSE, 12), rep(TRUE, 3), NA, NA))
  # the shallow cells: the constants of the deep cells of their block, and the right calls
  expect_equal(out$block_A[low], rep(con$A_b, 3)); expect_equal(out$A_cell[low], rep(con$A_b, 3))
  expect_equal(out$block_phi[low], rep(con$phi_b, 3))
  expect_false(any(out$block_pooled))
  expect_true(all(out$A_status[low] %in% c("ok", "ambiguous", "no_low_state")))
  expect_equal(unname(asy(out, "copy_A"))[, c(deep, low)], truth_of(sh)$k[, c(deep, low)])
  expect_lt(max(abs(out$scale_ploidy[low] - truth_of(sh)$ploidy[low])), 0.01)
  # they are in no constant: the deep cells alone give the same
  alone <- block_fit(sh[, deep], phi_grid = coarse, n_boot = 0L)
  expect_equal(bmod(alone)$constants, con)
  expect_identical(asy(alone, "copy_A"), asy(out, "copy_A")[, deep])
  # no estimate below min_fragments
  expect_equal(out$A_status[none], rep("no_estimate", 2))
  for (v in c("scale_k", "scale_ploidy", "scale_rpcn", "scale_posterior", "A_cell", "A_states", "A_min_state", "scale_lead",
              "scale_lead_depth", "scale_lead_overlap", "f_ambient", "f_hopping", "overlap_misfit")) {
    expect_true(all(is.na(out[[v]][none])), info = v)
    expect_true(all(is.finite(out[[v]][c(deep, low)])), info = v)
  }
  expect_true(all(is.na(asy(out, "copy_A")[, none])))
  expect_false(any(colnames(out)[none] %in% md$segments$cell))
  expect_setequal(md$segments$cell, colnames(out)[c(deep, low)])
  expect_equal(c(md$settings$cells_deep, md$settings$cells_called), c(12, 15))
  # the limits are arguments: with min_fragments above every cell nobody is called
  nobody <- block_fit(sh, A = 0.04, phi_b = 0.1, min_fragments = 1e6, deep_fragments = 1e6)
  expect_equal(nobody$A_status, rep("no_estimate", 17)); expect_true(all(is.na(asy(nobody, "copy_A"))))
  expect_null(bmod(nobody)$segments)
})

test_that("cells in S phase are called, but their overlaps and their depth enter no block constant (1.18.0)", {
  x <- block_cells()[, 13:24]; x$s_phase[1:3] <- TRUE
  a <- block_fit(x, phi_grid = coarse, n_boot = 0L)
  expect_equal(a$block_deep, rep(c(FALSE, TRUE), c(3, 9)))
  expect_true(all(is.finite(a$scale_rpcn)))
  expect_equal(unname(asy(a, "copy_A")), truth_of(x)$k[, 13:24])
  expect_equal(bmod(a)$constants$cells, 9L)
  expect_equal(bmod(a)$settings$cells_deep, 9); expect_true(bmod(a)$settings$s_phase)
  expect_false(any(a$qc_low_depth))                                     # deep cells all the same
  # their overlap counts and their read depth are in no likelihood sum and in no profile
  y <- x
  C <- asy(y, "overlap_C"); C[, 1:3] <- round(1.5 * C[, 1:3]); SummarizedExperiment::assay(y, "overlap_C") <- C
  R <- asy(y, "reads"); R[1:300, 1:3] <- 3 * R[1:300, 1:3]; SummarizedExperiment::assay(y, "reads") <- R
  b <- block_fit(y, phi_grid = coarse, n_boot = 0L)
  expect_identical(bmod(b)$constants, bmod(a)$constants)
  expect_identical(bmod(b)$profile, bmod(a)$profile)
  expect_identical(cdf(b)[4:12, ], cdf(a)[4:12, ])
  expect_false(isTRUE(all.equal(b$overlap_misfit[1:3], a$overlap_misfit[1:3])))
  # without the flag they do enter
  z <- x; z$s_phase <- FALSE
  expect_false(isTRUE(all.equal(bmod(block_fit(z, phi_grid = coarse, n_boot = 0L))$profile$ll, bmod(a)$profile$ll)))
  # the flag as one value per cell or as another column; an absent default column leaves out no cell
  fl <- rep(c(TRUE, FALSE), c(3, 9)); z$s_phase <- NULL; z$S <- fl
  expect_equal(block_fit(z, s_phase = fl, A = 0.04, phi_b = 0.1)$block_deep, !fl)
  expect_equal(block_fit(z, s_phase = "S", A = 0.04, phi_b = 0.1)$block_deep, !fl)
  expect_message(n <- cell_block_model(z, g = 0.97, A = 0.04, phi_b = 0.1, min_fragments = 1e4, deep_fragments = 1e5, n_cpu = 1),
                 "S-phase")
  expect_true(all(n$block_deep)); expect_false(bmod(n)$settings$s_phase)
  # the errors name the argument (the message starts with it)
  expect_error(block_fit(z, s_phase = "nope", A = 0.04, phi_b = 0.1), "^s_phase \"nope\" is not a colData column")
  expect_error(block_fit(z, s_phase = c(TRUE, FALSE), A = 0.04, phi_b = 0.1),
               "^s_phase must be a colData column name or one value per cell")
})

test_that("the crossings per fragment of a block pool all its deep cells, those in S phase included; A_b is the median over the cells outside S phase (1.18.0)", {
  # design of 1.18.0: crossings do not depend on the copy number, so rho_b = sum of crossings / sum of fragments over
  # ALL deep cells of the block. Cells in S phase are left out of the profiles, of the sums that give phi_b and of
  # the median that gives A_b.
  x <- block_cells()[, 13:24]; x$s_phase[1:3] <- TRUE
  a <- block_fit(x, phi_b = 0.1)
  con <- bmod(a)$constants
  expect_equal(con$rho_b, sum(x$cross_pairs) / sum(x$cross_fragments))                    # 12 cells, 3 of them in S phase
  expect_false(isTRUE(all.equal(con$rho_b, sum(x$cross_pairs[4:12]) / sum(x$cross_fragments[4:12]))))
  expect_equal(bmod(a)$pooled$rho, con$rho_b)
  expect_equal(con[c("cells", "cells_ok", "pooled")], data.frame(cells = 9L, cells_ok = 9L, pooled = FALSE), ignore_attr = TRUE)
  expect_equal(a$block_deep, rep(c(FALSE, TRUE), c(3, 9)))
  # A of a cell = rho_b sum(k N) / sum(g E) over its segments; A_b = the median over the "ok" cells outside S phase
  seg <- bmod(a)$segments; N <- asy(x, "overlap_N")
  A_of <- function(j) {
    s <- seg[seg$cell == colnames(x)[j], ]
    kN <- vapply(seq_len(nrow(s)), function(i) s$k[i] * sum(N[s$row_first[i]:s$row_last[i], j]), 0)
    con$rho_b * sum(kN) / sum(0.97 * s$E)
  }
  Aj <- vapply(1:12, A_of, 0)
  expect_equal(a$A_status, rep("ok", 12))
  expect_equal(con$A_b, stats::median(Aj[4:12]))
  expect_false(isTRUE(all.equal(con$A_b, stats::median(Aj))))                             # not the median of all 12 cells
  # three times the crossings in the S-phase cells: rho_b follows, and A_b with it (the calls are the same)
  y <- x; y$cross_pairs[1:3] <- 3 * y$cross_pairs[1:3]
  b <- block_fit(y, phi_b = 0.1)
  cb <- bmod(b)$constants
  expect_equal(cb$rho_b, sum(y$cross_pairs) / sum(y$cross_fragments))
  expect_gt(cb$rho_b, 1.5 * con$rho_b)
  expect_identical(asy(b, "copy_A"), asy(a, "copy_A"))
  expect_equal(cb$A_b / con$A_b, cb$rho_b / con$rho_b)
  expect_equal(b$block_A, rep(cb$A_b, 12))
})

# ---- cell_block_model: index hopping and the donor profile -----------------------------------------------------------

test_that("the hopped share comes from a column, one value per cell or one number; absent, it is 0 (1.18.0)", {
  x <- block_cells()[, c(1:6, 13:18)]                                   # two blocks of 6 cells
  h <- x$contam_hop
  fit <- function(obj, ...) block_fixed(obj, donor_profile = rep(1, nrow(obj)), ...)
  d <- fit(x)                                                           # the default: colData contam_hop
  expect_equal(d$block_h, h)
  expect_equal(d$f_hopping, d$scale_ploidy * h / (1 - h))                # flat donor shape: P h / (1 - h) copies
  expect_true(bmod(d)$settings$hopping)
  y <- x; y$my_hop <- rev(h); y$contam_hop <- NULL
  expect_equal(fit(y, hop = "my_hop")$block_h, rev(h))
  expect_equal(fit(x, hop = rev(h))$block_h, rev(h))
  n1 <- fit(x, hop = 0.05)
  expect_equal(n1$block_h, rep(0.05, 12)); expect_equal(n1$f_hopping, n1$scale_ploidy * 0.05 / 0.95)
  # more hopped DNA, fewer expected same-copy pairs: the expected overlaps rise, the calls stay
  expect_true(all(fit(x, hop = 0.05)$overlap_misfit < fit(x, hop = 0)$overlap_misfit))
  # an absent default column: no hopping, with a message
  y$my_hop <- NULL
  expect_message(z <- cell_block_model(y, g = 0.97, A = block_truth$A, phi_b = block_truth$phi, min_fragments = 1e4,
                                       deep_fragments = 1e5, n_cpu = 1), "contam_hop")
  expect_equal(z$block_h, rep(0, 12)); expect_equal(z$f_hopping, rep(0, 12)); expect_false(bmod(z)$settings$hopping)
  expect_identical(z$scale_rpcn, block_fixed(x, hop = 0)$scale_rpcn)
  # hop = NULL: no hopping either, and nothing to say (it was asked for)
  expect_no_message(n0 <- cell_block_model(x, g = 0.97, A = block_truth$A, phi_b = block_truth$phi, hop = NULL,
                                           min_fragments = 1e4, deep_fragments = 1e5, n_cpu = 1))
  expect_equal(n0$block_h, rep(0, 12)); expect_equal(n0$f_hopping, rep(0, 12)); expect_false(bmod(n0)$settings$hopping)
  expect_identical(cdf(n0), cdf(block_fixed(x, hop = 0)))
  expect_identical(cdf(n0)[c(ex_cols, block_cols)], cdf(z)[c(ex_cols, block_cols)])     # as without the column
  # missing values take the median of their block
  hn <- h; hn[c(2, 9)] <- NA
  m <- fit(x, hop = hn)
  expect_equal(m$block_h[c(2, 9)], c(stats::median(h[c(1, 3:6)]), stats::median(h[c(7, 8, 10:12)])))
  expect_equal(m$block_h[-c(2, 9)], h[-c(2, 9)])
  expect_equal(fit(x, hop = NA_real_)$block_h, rep(0, 12))               # nothing known: 0
  # a share is at least 0 and below 1
  expect_error(fit(x, hop = 1), "[0, 1)", fixed = TRUE)
  expect_error(fit(x, hop = -0.01), "[0, 1)", fixed = TRUE)
  expect_error(fit(x, hop = "nope"), "not a colData column")
  expect_error(fit(x, hop = c(0.01, 0.02)), "hop")
})

test_that("a hopped share on the scale \"twin_share\" is a lower bound: a warning with the default column, and the scale is recorded (1.18.0)", {
  x <- block_cells()[, c(1:6, 13:18)]
  ref <- block_fixed(x)                                                 # no colData contam_scale: the scale is not known
  expect_true(is.na(bmod(ref)$settings$hop_scale)); expect_type(bmod(ref)$settings$hop_scale, "character")
  expect_equal(bmod(ref)$settings$n_cells, 12L)
  # the scale of fit_chip_contamination without the read totals of the wells: twins only
  tw <- x; tw$contam_scale <- "twin_share"
  expect_warning(a <- block_fixed(tw), "contam_hop is on the scale \"twin_share\": a lower bound of the hopped share")
  expect_equal(bmod(a)$settings$hop_scale, "twin_share")
  expect_identical(cdf(a)[names(cdf(ref))], cdf(ref))                    # a warning only: the shares are used as they are
  expect_identical(bmod(a)$segments, bmod(ref)$segments)
  # the scale "foreign" is the share of the well's fragments: nothing to warn about
  fo <- x; fo$contam_scale <- "foreign"
  expect_no_warning(b <- block_fixed(fo))
  expect_equal(bmod(b)$settings$hop_scale, "foreign")
  expect_identical(cdf(b)[names(cdf(ref))], cdf(ref))
  # cells of two fits, one of them on the lower-bound scale
  mx <- x; mx$contam_scale <- rep(c("foreign", "twin_share"), each = 6)
  expect_warning(m <- block_fixed(mx), "lower bound")
  expect_match(bmod(m)$settings$hop_scale, "foreign", fixed = TRUE); expect_match(bmod(m)$settings$hop_scale, "twin_share", fixed = TRUE)
  # the warning belongs to the default column: a share that is given in another way is taken as it is
  tw$my_hop <- tw$contam_hop
  expect_no_warning(o1 <- block_fixed(tw, hop = "my_hop"))
  expect_no_warning(o2 <- block_fixed(tw, hop = tw$contam_hop))
  expect_no_warning(o3 <- block_fixed(tw, hop = 0.02))
  expect_no_warning(o4 <- block_fixed(tw, hop = NULL))
  for (o in list(o1, o2, o3, o4)) expect_true(is.na(bmod(o)$settings$hop_scale))
  expect_equal(o1$block_h, x$contam_hop); expect_equal(o4$block_h, rep(0, 12))
})

test_that("the donor profile is the sample's average profile, a vector per bin or a matrix bins x cells (1.18.0)", {
  x <- block_cells()[, c(1:6, 13:18)]
  d0 <- block_fixed(x, hop = 0.1)                                       # NULL: the average profile of the object's deep cells
  qs <- average_profile(x, min_fragments = 1e5)
  d1 <- block_fixed(x, hop = 0.1, donor_profile = qs)
  d2 <- block_fixed(x, hop = 0.1, donor_profile = matrix(qs, nrow(x), ncol(x)))
  expect_identical(cdf(d1), cdf(d0)); expect_identical(cdf(d2), cdf(d0))
  expect_identical(bmod(d1)$segments, bmod(d0)$segments); expect_identical(bmod(d2)$segments, bmod(d0)$segments)
  expect_equal(vapply(list(d0, d1, d2), function(o) bmod(o)$settings$donor_profile, ""), c("sample", "given", "per cell"))
  # the shape is used: a donor with twice (vector) or with a cell's own multiple (matrix) of the flat amount
  flat <- block_fixed(x, hop = 0.1, donor_profile = rep(1, nrow(x)))
  two <- block_fixed(x, hop = 0.1, donor_profile = rep(2, nrow(x)))
  expect_equal(flat$f_hopping, flat$scale_ploidy * 0.1 / 0.9)
  expect_equal(two$f_hopping, 2 * two$scale_ploidy * 0.1 / 0.9)
  mult <- rep(c(0.5, 1.5), 6)
  per <- block_fixed(x, hop = 0.1, donor_profile = matrix(mult, nrow(x), ncol(x), byrow = TRUE))
  expect_equal(per$f_hopping, mult * per$scale_ploidy * 0.1 / 0.9)
  # a matrix with column names (hop_donor_profile writes them) is matched to the cells by name, in any column order
  named <- matrix(mult, nrow(x), ncol(x), byrow = TRUE, dimnames = list(NULL, colnames(x)))
  turned <- named[, rev(seq_len(ncol(x)))]
  by_name <- block_fixed(x, hop = 0.1, donor_profile = turned)
  expect_identical(cdf(by_name), cdf(per)); expect_identical(bmod(by_name)$segments, bmod(per)$segments)
  expect_equal(bmod(by_name)$settings$donor_profile, "per cell")
  # ... and every cell of the object must be named
  other <- named; colnames(other)[3] <- "another_cell"
  expect_error(block_fixed(x, hop = 0.1, donor_profile = other), "the columns of donor_profile do not name the cells of the object")
  # without column names, in the matrix or in the object, the columns are taken by position
  by_pos <- block_fixed(x, hop = 0.1, donor_profile = unname(turned))
  expect_equal(by_pos$f_hopping, rev(mult) * by_pos$scale_ploidy * 0.1 / 0.9)
  expect_false(isTRUE(all.equal(by_pos$f_hopping, per$f_hopping)))
  x0 <- x; colnames(x0) <- NULL
  no_ids <- block_fixed(x0, hop = 0.1, donor_profile = turned)
  expect_equal(no_ids$f_hopping, by_pos$f_hopping)
  # with the hopped shares of the cells (colData contam_hop): twice the donor DNA, more expected overlaps, the same calls
  one_h <- block_fixed(x, donor_profile = rep(1, nrow(x))); two_h <- block_fixed(x, donor_profile = rep(2, nrow(x)))
  expect_identical(asy(two_h, "copy_A"), asy(one_h, "copy_A"))
  expect_equal(two_h$f_hopping, 2 * one_h$f_hopping)
  expect_true(all(two_h$overlap_misfit < one_h$overlap_misfit))
  # a donor without DNA on chromosome 1: the segments there hold the ambient DNA only, the others P h / (1 - h) more
  no1 <- rep(1, nrow(x)); no1[1:300] <- 0
  with_hop <- block_fit(x, A = 0.04, phi_b = 0.2, hop = 0.1, donor_profile = no1, block = NULL)
  sg <- bmod(with_hop)$segments
  flat_amb <- bmod(block_fit(x, A = 0.04, phi_b = 0.2, hop = 0, block = NULL))$segments
  expect_identical(sg[c("cell", "row_first", "row_last")], flat_amb[c("cell", "row_first", "row_last")])   # the depth segments
  expect_true(any(sg$row_last <= 300))
  expect_equal(sg$f[sg$row_last <= 300], flat_amb$f[flat_amb$row_last <= 300])
  far <- sg$row_first > 300
  expect_equal(sg$f[far] - flat_amb$f[far], (with_hop$scale_ploidy[match(sg$cell, colnames(x))] * 0.1 / 0.9)[far])
  # values that are not finite count as 1
  gap <- rep(1, nrow(x)); gap[c(5, 700)] <- NA
  expect_identical(cdf(block_fixed(x, hop = 0.1, donor_profile = gap)), cdf(flat))
  # sizes
  expect_error(block_fixed(x, donor_profile = rep(1, 10)), "donor_profile")
  expect_error(block_fixed(x, donor_profile = matrix(1, nrow(x), 3)), "one row per bin and one column per cell")
  expect_error(block_fixed(x, donor_profile = matrix(1, 10, ncol(x))), "one row per bin and one column per cell")
  expect_error(block_fixed(x, donor_profile = rep("a", nrow(x))), "donor_profile")
})

# ---- cell_block_model: outputs and input checks ------------------------------------------------------------------------

test_that("the outputs: the colData of cell_excess_A, the block columns, copy_A and metadata block_model (1.18.0)", {
  x <- block_sce(block_profiles(12, seed = 8), A = 0.04, phi = 0.1, h = 0.02, seed = 31, x_copy = 1, adj_mu = 200)
  rd <- SummarizedExperiment::rowData(x)
  rd$arm_unit <- rd$chr
  rd$arm_excluded <- seq_len(nrow(x)) <= 20                              # an excluded arm, as annotate_arms writes it
  rd$overlap_bin_set <- !(seq_len(nrow(x)) %in% c(1:20, 401:405))        # ... and 5 masked bins inside a chromosome
  SummarizedExperiment::rowData(x) <- rd
  N <- asy(x, "overlap_N"); N[700:702, 1] <- 0; SummarizedExperiment::assay(x, "overlap_N") <- N    # near-empty bins of cell 1
  out <- block_fit(x, A = 0.04, phi_b = 0.1)
  ex <- cell_excess_A(x, g = 0.97, min_fragments = 1e4)
  cd <- cdf(out); k <- truth_of(x)$k
  # every column that cell_excess_A writes, with the same type: copyCall, the QC and the plots read them
  expect_setequal(setdiff(names(cdf(ex)), names(cdf(x))), ex_cols)
  expect_true(all(ex_cols %in% names(cd)))
  for (v in ex_cols) expect_identical(class(cd[[v]]), class(cdf(ex)[[v]]), info = v)
  expect_true(all(is.na(cd$A_cell_se)) && all(is.na(cd$A_prior)) && all(is.na(cd$A_prior_sd)))    # nothing is fitted per cell
  expect_true(all(cd$A_status %in% c("ok", "ambiguous", "no_low_state", "no_estimate")))
  expect_equal(cd$A_cell, rep(0.04, 12))
  expect_equal(cd$scale_k, apply(k[1:1200, ], 2, stats::median))
  expect_true(all(cd$scale_posterior > 0.5 & cd$scale_posterior <= 1))
  expect_equal(cd$scale_rpcn, rep(1.7, 12), tolerance = 0.06)             # segmented depth per copy
  # the columns of the block model
  expect_true(all(block_cols %in% names(cd)))
  expect_setequal(setdiff(names(cd), names(cdf(x))), c(ex_cols, block_cols))
  expect_type(cd$block_pooled, "logical"); expect_type(cd$block_deep, "logical"); expect_type(cd$qc_low_depth, "logical")
  expect_type(cd$block_id, "character")
  # block_fragments: the fragments in the bins of the fit (autosomal bins of overlap_bin_set), as the fit counted them
  expect_type(cd$block_fragments, "double")
  expect_equal(cd$block_fragments, unname(colSums(N[setdiff(1:1200, c(1:20, 401:405)), ])))
  expect_equal(cd$scale_lead, cd$scale_lead_depth + cd$scale_lead_overlap)   # lead over the next scale = depth part + overlap part
  expect_true(all(cd$scale_lead > 0))
  expect_equal(cd$scale_posterior > 0.9, cd$A_status == "ok")
  # copy_A: no call on the excluded arm; bins outside the fit take the call of their depth run; chrX from its depth
  cp <- unname(asy(out, "copy_A"))
  expect_equal(dim(cp), dim(k))
  expect_true(all(is.na(cp[1:20, ])))
  expect_equal(cp[-(1:20), ], k[-(1:20), ])
  expect_true(all(cp[1201:1300, ] == 1))
  # metadata
  md <- bmod(out)
  expect_named(md, c("constants", "profile", "segments", "pooled", "settings"))
  expect_named(md$constants, c("block", "cells", "cells_ok", "rho_b", "A_b", "phi_b", "phi_at_bound", "phi_boot_lo",
                               "phi_boot_hi", "phi_boot_sd", "pooled"))
  expect_true(all(c("depth_sd", "depth_sd_deep", "min_fragments", "deep_fragments", "phi_grid", "min_block_cells", "states_max",
                    "count_od", "rate_sd", "min_posterior", "max_low_state", "min_bin_fraction", "min_segment_bins",
                    "expectation", "n_boot", "seed", "A", "phi_b", "hopping", "donor_profile", "s_phase", "block",
                    "hop_scale", "n_cells", "cells_deep", "cells_called") %in% names(md$settings)))
  expect_equal(md$settings[c("min_fragments", "deep_fragments", "expectation")],
               list(min_fragments = 1e4, deep_fragments = 1e5, expectation = "panel"))
  expect_equal(md$settings$n_cells, 12L); expect_true(is.na(md$settings$hop_scale))
  # the segment table: one row per fitted segment of each cell
  seg <- md$segments
  expect_named(seg, c("cell", "segment", "row_first", "row_last", "n", "k", "depth_cn", "C", "E", "mu", "z", "f", "ovl",
                      "ovl_raw", "adj_s2", "adj_dex"))
  cell <- match(seg$cell, colnames(out))
  expect_false(anyNA(cell)); expect_equal(sort(unique(cell)), 1:12)
  expect_equal(seg$segment, sequence(as.integer(table(cell))))
  expect_true(all(seg$n >= 10))                                          # min_segment_bins
  expect_true(all(seg$row_first > 20 & seg$row_last <= 1200 & seg$row_first < seg$row_last))
  expect_equal(seg$k, k[cbind(seg$row_first, cell)]); expect_equal(seg$k, k[cbind(seg$row_last, cell)])
  expect_lt(max(abs(seg$depth_cn - seg$k) / seg$k), 0.05)
  per_cell_sum <- function(v) as.numeric(tapply(v, cell, sum))
  expect_equal(per_cell_sum(seg$n * seg$k) / per_cell_sum(seg$n), cd$scale_ploidy)
  # A_states and A_min_state: the copy states with at least 5% of the fitted bins (a state can hold fewer)
  share <- tapply(seg$n, list(cell, seg$k), sum); share[is.na(share)] <- 0; share <- share / rowSums(share)
  expect_equal(cd$A_states, unname(rowSums(share >= 0.05)))
  expect_equal(cd$A_min_state, unname(apply(share >= 0.05, 1, function(s) min(as.numeric(colnames(share))[s]))))
  expect_true(all(cd$A_states %in% 2:3))
  expect_equal(per_cell_sum(seg$C) / per_cell_sum(seg$mu) - 1, cd$overlap_misfit)
  expect_equal(per_cell_sum(seg$E * seg$f) / per_cell_sum(seg$E), cd$f_ambient + cd$f_hopping)
  expect_equal(seg$mu, 0.97 * seg$E * (1 - (1 - 0.04) * seg$k / (seg$k + seg$f)^2))
  expect_equal(seg$z, (seg$C - seg$mu) / sqrt(1.3 * seg$mu + (0.02 * seg$mu)^2))
  expect_equal(seg$ovl, block_inv_k(seg$C / (0.97 * seg$E), 0.04, seg$f))
  expect_equal(seg$ovl_raw, 1 / (1 - seg$C / (0.97 * seg$E)))            # without A and f: r = (k - 1) / k
  expect_gt(mean(abs(seg$ovl - seg$k) < 0.5), 0.9); expect_true(all(seg$ovl_raw > seg$ovl))
  expect_equal(200 * seg$adj_s2 / seg$adj_dex, seg$k)                    # adjacency copies (planted at k, scale 200)
  # the near-empty bins of cell 1 are in no segment sum, but in the rows that its segment spans
  s1 <- seg[cell == 1 & seg$row_first <= 700 & seg$row_last >= 702, ]
  expect_equal(nrow(s1), 1L)
  r1 <- setdiff(s1$row_first:s1$row_last, 700:702)
  expect_equal(s1$n, length(r1)); expect_equal(s1$C, sum(asy(x, "overlap_C")[r1, 1])); expect_equal(s1$E, sum(asy(x, "overlap_E_panel")[r1, 1]))
  # without adjacency counts the two sums are NA
  expect_true(all(is.na(bmod(block_fitted())$segments[c("adj_s2", "adj_dex")])))
  # arguments of the fit: the variance of an overlap count, the shortest segment, the highest scale that is tried
  alt <- bmod(block_fit(x, A = 0.04, phi_b = 0.1, count_od = 2, rate_sd = 0.05))$segments
  expect_equal(alt$z, (alt$C - alt$mu) / sqrt(2 * alt$mu + (0.05 * alt$mu)^2))
  long <- bmod(block_fit(x, A = 0.04, phi_b = 0.1, min_segment_bins = 120L))$segments
  expect_true(all(long$n >= 120)); expect_lt(nrow(long), nrow(seg)); expect_true(any(seg$n < 120))
  one <- block_fit(x, A = 0.04, phi_b = 0.1, states_max = 1L)
  expect_equal(one$scale_k, rep(1, 12)); expect_equal(one$scale_posterior, rep(1, 12))
  expect_true(all(is.na(cdf(one)[c("scale_lead", "scale_lead_depth", "scale_lead_overlap")])))    # no other scale to lead
  # the status follows min_posterior and max_low_state
  expect_equal(block_fit(x, A = 0.04, phi_b = 0.1, min_posterior = 1.1)$A_status, rep("ambiguous", 12))
  low <- block_fit(x, A = 0.04, phi_b = 0.1, min_posterior = 0, max_low_state = 1)
  expect_equal(low$A_status, ifelse(cd$A_min_state > 1, "no_low_state", "ok"))
  # a run of the block model removes the columns that overlap_adjacency_qc wrote for an earlier fit
  old <- out; old$qc_overlap_adjacency <- TRUE; old$adjacency_scale <- 1
  S4Vectors::metadata(old)$overlap_adjacency_qc <- list(1)
  new <- block_fit(old, A = 0.04, phi_b = 0.1)
  expect_false(any(c("qc_overlap_adjacency", "adjacency_scale") %in% names(cdf(new))))
  expect_null(S4Vectors::metadata(new)$overlap_adjacency_qc)
  expect_identical(cdf(new), cd)
  expect_identical(bmod(new), md)
  # ... and every earlier fit: after cbind() an object holds one metadata element block_model per object
  two <- SummarizedExperiment::cbind(old[, 1:6], old[, 7:12])            # (base cbind finds the method only once the packages are attached)
  expect_equal(sum(names(S4Vectors::metadata(two)) == "block_model"), 2L)
  expect_equal(sum(names(S4Vectors::metadata(two)) == "overlap_adjacency_qc"), 2L)
  again <- block_fit(two, A = 0.04, phi_b = 0.1)
  expect_equal(sum(names(S4Vectors::metadata(again)) == "block_model"), 1L)
  expect_false("overlap_adjacency_qc" %in% names(S4Vectors::metadata(again)))
  expect_false(any(adj_qc_cols %in% names(cdf(again))))
  expect_identical(bmod(again), md); expect_identical(cdf(again), cd)
  expect_identical(asy(again, "copy_A"), asy(out, "copy_A"))
})

test_that("copy_A: a bin outside the fit takes the call of its depth run; a bin with its own depth level its rounded depth (1.18.0)", {
  p <- rep(2, 1200); p[301:450] <- 3; p[901:1000] <- 1
  x <- block_sce(rep(list(p), 6), A = 0.04, phi = 0.1, h = 0.02, seed = 51, x_copy = 1)
  # cell 1: a noise segment of the depth, 30% too high over 70 bins of chromosome 3, with the overlaps of 2 copies;
  # cell 2: one bin with three times the depth (a focal amplification)
  S <- asy(x, "segmented"); S[651:720, 1] <- 1.3 * S[651:720, 1]; S[100, 2] <- 3 * S[100, 2]
  SummarizedExperiment::assay(x, "segmented") <- S
  SummarizedExperiment::rowData(x)$overlap_bin_set <- !(seq_len(nrow(x)) %in% 680:684)   # masked bins inside the noise segment
  N <- asy(x, "overlap_N"); N[700:702, 1] <- 0                           # ... and near-empty bins
  N[1101:1150, 3] <- round(0.3 * N[1101:1150, 3])                        # cell 3: 50 bins with 30% of its fragments
  SummarizedExperiment::assay(x, "overlap_N") <- N
  out <- block_fit(x, A = 0.04, phi_b = 0.1)
  cp <- unname(asy(out, "copy_A")); k <- truth_of(x)$k
  # by its depth the noise segment has 2.6 copies; depth and overlaps together give 2
  expect_equal(unname(round(S[651:720, 1] / out$scale_rpcn[1])), rep(3, 70))
  seg <- bmod(out)$segments
  noise <- seg[seg$cell == "cell1" & seg$row_first == 651, ]
  expect_equal(noise[c("row_last", "n", "k")], data.frame(row_last = 720, n = 62, k = 2), ignore_attr = TRUE)   # 70 - 5 - 3 bins
  expect_equal(noise$depth_cn, 2.6, tolerance = 0.03)
  # the masked and the near-empty bins inside it take the call of the segment, not round(2.6)
  expect_equal(cp[651:720, 1], rep(2, 70))
  expect_equal(cp[, 1], k[, 1])
  # the bin with its own depth level is in no fitted segment (shorter than min_segment_bins): its rounded depth
  expect_false(any(seg$cell == "cell2" & seg$row_first <= 100 & seg$row_last >= 100))
  expect_equal(cp[100, 2], 6)
  expect_equal(cp[-100, 2], k[-100, 2])
  expect_equal(cp[, 3:6], k[, 3:6])
  expect_true(all(cp[1201:1300, ] == 1))                                 # chrX: from the depth and the scale
  # min_bin_fraction: with 0.5 the thin bins of cell 3 leave its segment on chromosome 4, and keep the call of that segment
  chr4 <- function(o) { s <- bmod(o)$segments; s[s$cell == "cell3" & s$row_first == 1001, c("row_last", "n", "k")] }
  half <- block_fit(x, A = 0.04, phi_b = 0.1, min_bin_fraction = 0.5)
  expect_equal(chr4(out), data.frame(row_last = 1200, n = 200, k = 2), ignore_attr = TRUE)
  expect_equal(chr4(half), data.frame(row_last = 1200, n = 150, k = 2), ignore_attr = TRUE)
  expect_equal(unname(asy(half, "copy_A"))[, 3], k[, 3])
  expect_equal(bmod(half)$settings$min_bin_fraction, 0.5)
})

test_that("cell_block_model checks its input (1.18.0)", {
  x <- block_cells()[, 13:24]
  # assays
  for (a in c("overlap_N", "overlap_C", "overlap_E_panel", "segmented", "reads")) {
    y <- x; SummarizedExperiment::assay(y, a) <- NULL
    expect_error(block_fit(y, A = 0.04, phi_b = 0.1), "needs the assays", info = a)
  }
  expect_error(block_fit(x, A = 0.04, phi_b = 0.1, expectation = "mask"), "overlap_E_mask")
  expect_error(block_fit(x, A = 0.04, phi_b = 0.1, expectation = "other"), "should be one of")
  y <- x; SummarizedExperiment::assay(y, "overlap_E_mask") <- 2 * asy(x, "overlap_E_panel")
  mask <- block_fit(y, A = 0.04, phi_b = 0.1, expectation = "mask")       # the expectation that is asked for is read
  expect_equal(bmod(mask)$settings$expectation, "mask")
  expect_equal(bmod(mask)$segments$E, 2 * bmod(block_fit(y, A = 0.04, phi_b = 0.1))$segments$E)
  # g: a number, one value per cell, the list of fit_overlap_g_pairs, or colData overlap_g
  expect_error(cell_block_model(x, A = 0.04, phi_b = 0.1), "needs g")
  num <- block_fit(x, A = 0.04, phi_b = 0.1)
  expect_identical(cdf(block_fit(x, A = 0.04, phi_b = 0.1, g = rep(0.97, 12))), cdf(num))
  expect_identical(cdf(block_fit(x, A = 0.04, phi_b = 0.1, g = list(g = 0.97, se = 0.002))), cdf(num))
  y <- x; y$overlap_g <- 0.97
  expect_identical(cdf(block_fit(y, A = 0.04, phi_b = 0.1, g = NULL))[names(cdf(num))], cdf(num))
  expect_error(block_fit(x, A = 0.04, phi_b = 0.1, g = c(0.97, 0.96)), "g must be")
  gv <- seq(0.94, 0.99, length.out = 12)                                 # each cell with its own g
  sg <- bmod(block_fit(x, A = 0.04, phi_b = 0.1, g = gv))$segments
  expect_equal(sg$mu, gv[match(sg$cell, colnames(x))] * sg$E * (1 - (1 - 0.04) * sg$k / (sg$k + sg$f)^2))
  nog <- block_fit(x, A = 0.04, phi_b = 0.1, g = c(NA, rep(0.97, 11)))    # a cell without g: no estimate
  expect_equal(nog$A_status[1], "no_estimate"); expect_identical(nog$scale_rpcn[-1], num$scale_rpcn[-1])
  # a g that is a number must be above 0, however it is given
  expect_error(block_fit(x, A = 0.04, phi_b = 0.1, g = 0), "g must be > 0")
  expect_error(block_fit(x, A = 0.04, phi_b = 0.1, g = -0.97), "g must be > 0")
  expect_error(block_fit(x, A = 0.04, phi_b = 0.1, g = c(0, rep(0.97, 11))), "g must be > 0")
  expect_error(block_fit(x, A = 0.04, phi_b = 0.1, g = list(g = 0, se = 0.002)), "g must be > 0")
  y <- x; y$overlap_g <- c(-1, rep(0.97, 11))
  expect_error(block_fit(y, A = 0.04, phi_b = 0.1, g = NULL), "g must be > 0")
  # states_max: one number, at least 1
  for (bad in list(0, -2, 0.5, c(2, 3), "a", NA_real_, Inf)) {
    expect_error(block_fit(x, A = 0.04, phi_b = 0.1, states_max = bad), "states_max must be one number >= 1")
  }
  # numbers
  expect_error(block_fit(x, phi_grid = c(0, 0.1)), "phi_grid")
  expect_error(block_fit(x, phi_grid = c(0, 0.1, 0.3)), "phi_grid")
  expect_error(block_fit(x, phi_grid = c(0.2, 0.1, 0)), "phi_grid")
  expect_error(block_fit(x, phi_grid = c(-0.1, 0, 0.1)), "phi_grid")
  expect_error(block_fit(x, phi_grid = c(0, NA, 0.2)), "phi_grid")
  expect_error(block_fit(x, phi_grid = "a"), "phi_grid")
  expect_error(block_fit(x, min_fragments = 2e5, deep_fragments = 1e5), "deep_fragments must be at least min_fragments")
  expect_error(block_fit(x, min_fragments = -1), "deep_fragments")
  expect_error(block_fit(x, depth_sd = 0), "depth_sd"); expect_error(block_fit(x, depth_sd = c(0.1, 0.2)), "depth_sd")
  expect_error(block_fit(x, seed = "a"), "seed")
  # too few deep cells and no fixed constants
  expect_error(block_fit(x, deep_fragments = 1e9), "cannot be measured")
  expect_error(block_fit(x, deep_fragments = 1e9, A = 0.04), "cannot be measured")
  expect_error(block_fit(x, deep_fragments = 1e9, phi_b = 0.1), "cannot be measured")
  expect_error(block_fit(x[, 1:2]), "2 cell\\(s\\) with at least")
  sph <- x; sph$s_phase <- c(rep(TRUE, 10), FALSE, FALSE)
  expect_error(block_fit(sph), "outside S phase")
  # no crossings and no fragment files to count them from: the way out is named
  y <- x; y$cross_pairs <- NULL
  msg <- tryCatch(block_fit(y), error = function(e) conditionMessage(e))
  expect_match(msg, "count_crossings()", fixed = TRUE)
  expect_match(msg, "give A as a number", fixed = TRUE)
  expect_match(msg, "ploidy_correction(method = \"excess\")", fixed = TRUE)
  y$bedpe_file <- file.path(withr::local_tempdir(), paste0(colnames(y), ".bedpe"))          # files that are not on disk
  expect_error(block_fit(y), "count_crossings")
  y <- x; y$cross_pairs <- NA_real_
  expect_error(block_fit(y), "no deep cell has a crossing count")
})

# ---- the internals -----------------------------------------------------------------------------------------------------

test_that("block_mu is the rate formula: (k - 1) / k without A and foreign DNA, (k - 1 + A) / k without foreign DNA (1.18.0)", {
  k <- c(1, 2, 3, 4, 6, 9); g <- 0.97
  sg <- data.frame(E = c(500, 800, 1200, 2000, 300, 4000), N = c(900, 1500, 2600, 4100, 1300, 9000), qa = 1, qd = 1)
  par <- function(...) utils::modifyList(list(mode = "fixed", rho_b = NA_real_, A = 0, phi_b = 0, hh = 0), list(...))
  # A = 0, phi_b = 0, h = 0: the plain rate; a segment with one copy has no overlaps (floor 0.5 for the variance)
  expect_equal(block_mu(k, 2.5, sg, g, par()), pmax(g * sg$E * (k - 1) / k, 0.5))
  # phi_b = 0, h = 0: the model of cell_excess_A
  for (A in c(0.04, 0.1, 0.3)) expect_equal(block_mu(k, 2.5, sg, g, par(A = A)), g * sg$E * (k - 1 + A) / k)
  # foreign DNA: f = phi_b q_avg + P h / (1 - h) q_donor
  sg$qa <- c(0.5, 1, 1.5, 1, 0.8, 1.2); sg$qd <- c(1, 1.2, 0.9, 1, 1.1, 0.7)
  P <- 3.2; h <- 0.05
  f <- 0.2 * sg$qa + P * h / (1 - h) * sg$qd
  expect_equal(block_mu(k, P, sg, g, par(A = 0.04, phi_b = 0.2, hh = h / (1 - h))), g * sg$E * (1 - (1 - 0.04) * k / (k + f)^2))
  # foreign DNA raises the rate, as A does
  expect_true(all(block_mu(k, P, sg, g, par(phi_b = 0.2)) > block_mu(k, P, sg, g, par())))
  # pass 1: A of a segment from the crossings per fragment, A = k rho N / (g E)
  rho <- 0.02
  expect_equal(block_mu(k, P, sg, g, list(mode = "cell", rho_b = rho, A = NA_real_, phi_b = 0.2, hh = 0)),
               g * sg$E * (1 - (1 - k * rho * sg$N / (g * sg$E)) * k / (k + 0.2 * sg$qa)^2))
  # the overlap term of a segment: (C - mu)^2 / V + log V, V = count_od mu + (rate_sd mu)^2
  sg$C <- c(1, 380, 800, 1400, 250, 3500)
  mu <- block_mu(k, P, sg, g, par(A = 0.04))
  expect_equal(block_ovl_terms(k, P, sg, g, par(A = 0.04), 1.3, 0.02),
               (sg$C - mu)^2 / (1.3 * mu + (0.02 * mu)^2) + log(1.3 * mu + (0.02 * mu)^2))
})

test_that("block_inv_k inverts the rate formula and block_vertex finds the top of a profile (1.18.0)", {
  gr <- expand.grid(k = c(1, 2, 3, 4, 6, 9), A = c(0, 0.03, 0.1), f = c(0, 0.1, 0.3, 0.6))
  r <- 1 - (1 - gr$A) * gr$k / (gr$k + gr$f)^2
  expect_equal(block_inv_k(r, gr$A, gr$f), gr$k, tolerance = 1e-9)
  expect_equal(block_inv_k(c(0, 0.5, 2 / 3, 0.75)), c(1, 2, 3, 4))        # without A and f: 1 / (1 - r)
  expect_equal(block_inv_k(c(0.95, 1, 1.2)), rep(12, 3))                  # capped
  expect_equal(block_inv_k(0.95, kmax = 30), 20)
  expect_true(is.na(block_inv_k(NA_real_)))
  expect_equal(block_inv_k(-0.5), 1 / 1.5)
  # no root with k > f (a rate below that of the foreign DNA alone): f
  expect_equal(block_inv_k(0.2, 0, 0.5), 0.5)
  # block_vertex
  grid <- seq(0, 0.6, by = 0.025)
  expect_equal(block_vertex(grid, -(grid - 0.13)^2), 0.13)               # the parabola through the top and its neighbours
  expect_equal(block_vertex(grid, -50 * (grid - 0.4871)^2 + 3), 0.4871)
  expect_equal(block_vertex(grid, -(grid + 0.2)^2), 0)                   # top at the first value: the grid value
  expect_equal(block_vertex(grid, -(grid - 0.9)^2), 0.6)                 # ... and at the last
  expect_equal(block_vertex(c(0, 0.1, 0.2, 0.3), c(0, 1, 1, 0)), 0.15)   # two equal tops: half-way
  expect_equal(block_vertex(c(0, 0.1, 0.2), c(-Inf, 0, -Inf)), 0.1)      # no parabola: the grid value
  expect_equal(block_vertex(c(0, 0.1, 0.2), c(1, 1, 1)), 0)
})

test_that("without foreign DNA the block model is the model of cell_excess_A, and without A the plain rate (k - 1) / k (1.18.0)", {
  # cells drawn from the model of cell_excess_A, C ~ Poisson(g E (k - 1 + A) / k) with A = 0.1 (excess_sce, helper-excess.R)
  aneu <- c(rep(2, 300), rep(3, 300), rep(4, 150), rep(2, 150), rep(2, 300))
  sce <- excess_sce(rep(list(aneu), 8), A = 0.1, seed = 22)
  SummarizedExperiment::assay(sce, "reads") <- asy(sce, "segmented")
  fit <- function(...) block_fit(sce, phi_b = 0, hop = 0, block = NULL, s_phase = NULL, ...)
  bl <- fit(A = 0.1)
  sg <- bmod(bl)$segments
  expect_equal(sg$mu, 0.97 * sg$E * (sg$k - 1 + 0.1) / sg$k)
  expect_equal(sg$f, rep(0, nrow(sg))); expect_equal(bl$f_ambient, rep(0, 8)); expect_equal(bl$f_hopping, rep(0, 8))
  expect_false(bmod(bl)$settings$hopping)
  # the same scales and the same calls as cell_excess_A, which fits A per cell
  ex <- cell_excess_A(sce, g = 0.97, min_fragments = 1e4)
  expect_identical(asy(bl, "copy_A"), asy(ex, "copy_A"))
  expect_equal(unname(asy(bl, "copy_A")), matrix(aneu, 1200, 8))
  expect_equal(bl$scale_k, ex$scale_k); expect_equal(bl$scale_rpcn, ex$scale_rpcn); expect_equal(bl$scale_ploidy, ex$scale_ploidy)
  expect_equal(bl$A_states, ex$A_states); expect_equal(bl$A_min_state, ex$A_min_state)
  expect_lt(max(abs(bl$overlap_misfit)), 0.02)
  # A = 0 as well: the expected overlaps of a segment are g E (k - 1) / k, and the overlap copies are 1 / (1 - rate)
  plain <- bmod(fit(A = 0))$segments
  expect_equal(plain$mu, pmax(0.97 * plain$E * (plain$k - 1) / plain$k, 0.5))
  expect_equal(plain$f, rep(0, nrow(plain))); expect_equal(plain$ovl, plain$ovl_raw)
})

test_that("the depth SD is used, the result does not depend on n_cpu, and the caller's random numbers are kept (1.18.0)", {
  sce <- block_cells()
  # one depth SD for every cell (depth_sd_deep = NULL): 0.25 and 0.15
  a <- block_fixed(sce, depth_sd_deep = NULL); b <- block_fixed(sce, depth_sd = 0.15, depth_sd_deep = NULL)
  expect_equal(c(bmod(a)$settings$depth_sd, bmod(b)$settings$depth_sd), c(0.25, 0.15))    # 0.25 is the default
  # the same calls and the same next-best scale: the depth part of the lead goes with 1 / SD^2
  expect_identical(asy(b, "copy_A"), asy(a, "copy_A"))
  expect_equal(b$scale_lead_depth / a$scale_lead_depth, rep((0.25 / 0.15)^2, 36))
  expect_equal(b$scale_lead_overlap, a$scale_lead_overlap)
  expect_true(all(b$scale_posterior > a$scale_posterior))
  # the defaults: 0.25 for the cells below deep_fragments, 0.15 for the deep cells. All 36 cells are deep here
  expect_equal(c(formals(cell_block_model)$depth_sd, formals(cell_block_model)$depth_sd_deep), c(0.25, 0.15))
  d <- block_fixed(sce)
  expect_equal(bmod(d)$settings[c("depth_sd", "depth_sd_deep")], list(depth_sd = 0.25, depth_sd_deep = 0.15))
  expect_identical(cdf(d), cdf(b))
  # one core and two cores
  x <- sce[, 13:24]
  withr::with_seed(99, {
    before <- .Random.seed
    one <- block_fit(x, phi_grid = coarse, n_boot = 20L, n_cpu = 1)
    after <- .Random.seed
  })
  expect_identical(after, before)                                        # the bootstrap has its own seed
  withr::with_seed(99, {
    two <- block_fit(x, phi_grid = coarse, n_boot = 20L, n_cpu = 2)
    after2 <- .Random.seed
  })
  expect_identical(after2, before)
  # a session without a random number state has none afterwards
  withr::with_preserve_seed({
    if (exists(".Random.seed", envir = globalenv())) rm(".Random.seed", envir = globalenv())
    block_fit(x, phi_grid = c(0, 0.1, 0.2), n_boot = 5L)
    expect_false(exists(".Random.seed", envir = globalenv()))
  })
  expect_identical(cdf(two), cdf(one))
  expect_identical(asy(two, "copy_A"), asy(one, "copy_A"))
  expect_identical(bmod(two), bmod(one))
  # the range of phi_b from resampled cells: the same in every run, another one with another seed
  con <- bmod(one)$constants
  expect_true(is.finite(con$phi_boot_sd) && con$phi_boot_sd > 0 && con$phi_boot_lo < con$phi_boot_hi)
  expect_true(abs(con$phi_b - (con$phi_boot_lo + con$phi_boot_hi) / 2) < 3 * con$phi_boot_sd)
  other <- bmod(block_fit(x, phi_grid = coarse, n_boot = 20L, seed = 1L))$constants
  expect_equal(other$phi_b, con$phi_b)
  expect_false(isTRUE(all.equal(other$phi_boot_sd, con$phi_boot_sd)))
  expect_equal(bmod(one)$settings[c("n_boot", "seed")], list(n_boot = 20L, seed = 20261126L))
})

test_that("depth_sd_deep is the depth SD of the cells with at least deep_fragments fragments, depth_sd that of the cells below (1.18.0)", {
  dp <- c(rep(1, 12), 0.5, 0.5, 0.5, 0.05)                               # 12 deep cells, 3 below deep_fragments, 1 below min_fragments
  sh <- block_sce(block_profiles(16, seed = 5, every_4n = 6), A = 0.04, phi = 0.1, h = 0.02, depth = dp, seed = 21)
  deep <- 1:12; low <- 13:15
  fit <- function(...) block_fit(sh, phi_grid = c(0, 0.1, 0.2, 0.3), n_boot = 0L, ...)
  mix <- fit(depth_sd = 0.25, depth_sd_deep = 0.15)
  a15 <- fit(depth_sd = 0.15, depth_sd_deep = NULL); a25 <- fit(depth_sd = 0.25, depth_sd_deep = NULL)   # one SD for every cell
  # both values are recorded; with depth_sd_deep = NULL it is depth_sd
  expect_equal(bmod(mix)$settings[c("depth_sd", "depth_sd_deep")], list(depth_sd = 0.25, depth_sd_deep = 0.15))
  expect_equal(bmod(a15)$settings[c("depth_sd", "depth_sd_deep")], list(depth_sd = 0.15, depth_sd_deep = 0.15))
  expect_equal(bmod(a25)$settings[c("depth_sd", "depth_sd_deep")], list(depth_sd = 0.25, depth_sd_deep = 0.25))
  # 0.25 and 0.15 are the defaults
  def <- fit()
  expect_identical(cdf(def), cdf(mix)); expect_identical(bmod(def), bmod(mix))
  expect_identical(asy(def, "copy_A"), asy(mix, "copy_A"))
  # the deep cells, which are the cells of pass 1: exactly the fits of depth_sd = 0.15 for all cells
  expect_identical(bmod(mix)$constants, bmod(a15)$constants)
  expect_identical(bmod(mix)$profile, bmod(a15)$profile)
  expect_false(isTRUE(all.equal(bmod(mix)$profile$ll, bmod(a25)$profile$ll)))
  expect_identical(cdf(mix)[deep, ], cdf(a15)[deep, ])
  expect_identical(asy(mix, "copy_A")[, deep], asy(a15, "copy_A")[, deep])
  expect_identical(mix$scale_lead_depth[deep], a15$scale_lead_depth[deep])
  expect_equal(mix$scale_lead_depth[deep] / a25$scale_lead_depth[deep], rep((0.25 / 0.15)^2, 12))
  # the cells below deep_fragments: the fits of depth_sd = 0.25 with these constants
  con <- bmod(mix)$constants
  b25 <- block_fit(sh, A = con$A_b, phi_b = con$phi_b, depth_sd = 0.25, depth_sd_deep = NULL)
  expect_identical(cdf(mix)[low, ], cdf(b25)[low, ])
  expect_identical(asy(mix, "copy_A")[, low], asy(b25, "copy_A")[, low])
  expect_identical(mix$scale_lead_depth[low], b25$scale_lead_depth[low])
  expect_equal(mix$scale_lead_depth[low] / a15$scale_lead_depth[low], rep((0.15 / 0.25)^2, 3))
  expect_true(all(mix$qc_low_depth[low])); expect_equal(mix$A_status[16], "no_estimate")
  # the segments of each cell as well
  seg_of <- function(o, cells) { s <- bmod(o)$segments; s[s$cell %in% colnames(sh)[cells], ] }
  expect_equal(seg_of(mix, deep), seg_of(a15, deep), ignore_attr = TRUE)
  expect_equal(seg_of(mix, low), seg_of(b25, low), ignore_attr = TRUE)
  # NULL is depth_sd for every cell
  same <- fit(depth_sd_deep = 0.25)
  expect_identical(cdf(same), cdf(a25)); expect_identical(asy(same, "copy_A"), asy(a25, "copy_A"))
  expect_identical(bmod(same), bmod(a25))
  # the limit is deep_fragments, also for a cell in S phase and when the constants are given (no pass 1)
  s1 <- sh; s1$s_phase[1] <- TRUE
  fx <- function(...) block_fit(s1, A = 0.04, phi_b = 0.1, ...)
  f15 <- fx(depth_sd = 0.15, depth_sd_deep = NULL); f25 <- fx(depth_sd = 0.25, depth_sd_deep = NULL)
  fm <- fx(depth_sd = 0.25, depth_sd_deep = 0.15)
  expect_false(fm$block_deep[1])
  expect_identical(cdf(fm)[deep, ], cdf(f15)[deep, ]); expect_identical(cdf(fm)[low, ], cdf(f25)[low, ])
  expect_false(isTRUE(all.equal(f15$scale_lead_depth[c(deep, low)], f25$scale_lead_depth[c(deep, low)])))
  all_deep <- fx(depth_sd = 0.25, depth_sd_deep = 0.15, deep_fragments = 5e4)      # the cells of 73,000 fragments are deep now
  expect_identical(cdf(all_deep)[1:15, ], cdf(fx(depth_sd = 0.15, depth_sd_deep = NULL, deep_fragments = 5e4))[1:15, ])
  # one number above 0
  for (bad in list(0, -0.1, c(0.1, 0.2), "a", NA_real_)) {
    expect_error(fx(depth_sd_deep = bad), "depth_sd_deep must be NULL or one number > 0")
  }
})

# ---- ploidy_correction ---------------------------------------------------------------------------------------------------

# 12 cells of the three blocks; cell 4 thinned to about 4e4 fragments (too shallow), cell 8 without g (no estimate)
pc_cells <- function() {
  raw <- block_cells()[, c(1:4, 13:16, 25:28)]
  N <- asy(raw, "overlap_N"); N[, 4] <- round(N[, 4] * 0.3)
  SummarizedExperiment::assay(raw, "overlap_N") <- N
  raw
}
pc_g <- c(rep(0.97, 7), NA, rep(0.97, 4))
pc_args <- list(A = block_truth$A, phi_b = block_truth$phi, deep_fragments = 1e5)

test_that("ploidy_correction runs the block model by default and writes what copyCall and the QC read (1.18.0)", {
  raw <- pc_cells()
  out <- suppressMessages(ploidy_correction(raw, g = pc_g, n_cpu = 1, block_args = pc_args))
  md <- S4Vectors::metadata(out)
  expect_equal(md$ploidy_method, "excess")                              # the family: the scale from the excess of the rate
  expect_equal(md$ploidy_model, "block")
  src <- rep("excess", 12); src[4] <- "too_shallow"; src[8] <- "no_estimate"
  expect_equal(out$ploidy_source, src)
  expect_equal(out$corr.ploidy, out$scale_ploidy)
  expect_true(all(is.na(out$corr.ploidy[c(4, 8)]))); expect_true(all(is.finite(out$corr.ploidy[-c(4, 8)])))
  expect_identical(out$overlap_g, pc_g)
  expect_equal(out$overlap_fragments, unname(colSums(asy(raw, "overlap_N"))))
  expect_equal(out$block_fragments, out$overlap_fragments)              # the count of the fit is the count of the limit
  expect_true(all(is.na(out$wgd)))
  expect_true(all(c(ex_cols, block_cols) %in% names(cdf(out))))
  expect_true("copy_A" %in% SummarizedExperiment::assayNames(out))
  # min_fragments = NULL: 1e5 for the block model. The cells have 1.4e5 to 2.7e5 fragments: all called but the thinned one
  expect_equal(md$block_model$settings$min_fragments, 1e5)
  expect_equal(md$block_model$settings[c("depth_sd", "depth_sd_deep")], list(depth_sd = 0.25, depth_sd_deep = 0.15))   # the defaults
  expect_true(all(out$overlap_fragments[-4] > 1e5 & out$overlap_fragments[-4] < 3e5)); expect_lt(out$overlap_fragments[4], 1e5)
  expect_equal(unname(asy(out, "copy_A"))[, -c(4, 8)], truth_of(raw)$k[, c(1:4, 13:16, 25:28)][, -c(4, 8)])
  # the same numbers as cell_block_model called directly
  direct <- suppressMessages(cell_block_model(raw, g = pc_g, A = block_truth$A, phi_b = block_truth$phi, min_fragments = 1e5,
                                              deep_fragments = 1e5, n_cpu = 1))
  expect_identical(asy(out, "copy_A"), asy(direct, "copy_A"))
  expect_identical(cdf(out)[names(cdf(direct))], cdf(direct))
  expect_identical(md$block_model, bmod(direct))
  # method = "block" by name is the same; min_fragments goes through
  named <- suppressMessages(ploidy_correction(raw, g = pc_g, n_cpu = 1, method = "block", block_args = pc_args))
  expect_identical(cdf(named), cdf(out))
  lower <- suppressMessages(ploidy_correction(raw, g = pc_g, n_cpu = 1, min_fragments = 1e4, block_args = pc_args))
  expect_equal(lower$ploidy_source[4], "excess"); expect_equal(bmod(lower)$settings$min_fragments, 1e4)
  expect_true(lower$qc_low_depth[4])
  # arguments of cell_block_model go through block_args; those that ploidy_correction owns are refused.
  # The called cells are all deep here: depth_sd_deep is their depth SD
  sds <- suppressMessages(ploidy_correction(raw, g = pc_g, n_cpu = 1, block_args = c(pc_args, list(depth_sd = 0.3, depth_sd_deep = 0.2))))
  expect_equal(bmod(sds)$settings[c("depth_sd", "depth_sd_deep")], list(depth_sd = 0.3, depth_sd_deep = 0.2))
  expect_false(isTRUE(all.equal(sds$scale_lead_depth, out$scale_lead_depth)))
  # depth_sd is that of the cells below deep_fragments: of the thinned cell alone
  low_sd <- suppressMessages(ploidy_correction(raw, g = pc_g, n_cpu = 1, min_fragments = 1e4, block_args = c(pc_args, list(depth_sd = 0.3))))
  expect_identical(cdf(low_sd)[-4, ], cdf(lower)[-4, ])
  expect_false(isTRUE(all.equal(low_sd$scale_lead_depth[4], lower$scale_lead_depth[4])))
  expect_error(ploidy_correction(raw, g = 0.97, n_cpu = 1, block_args = list(0.04)), "block_args must be named")
  expect_error(ploidy_correction(raw, g = 0.97, n_cpu = 1, block_args = list(A = 0.04, 0.1)), "block_args must be named")
  expect_error(ploidy_correction(raw, g = 0.97, n_cpu = 1, block_args = "A"), "block_args must be a list")
  for (v in c("sbird_sce", "g", "expectation", "min_fragments", "min_bin_fraction", "n_cpu")) {
    expect_error(ploidy_correction(raw, g = 0.97, n_cpu = 1, block_args = stats::setNames(list(1), v)),
                 "block_args must be named, and must not hold", info = v)
  }
  # group belongs to method "excess": a warning, and no effect
  expect_warning(w <- suppressMessages(ploidy_correction(raw, g = pc_g, n_cpu = 1, block_args = pc_args, group = "dispense_block")),
                 "group is an argument of method \"excess\"")
  expect_identical(cdf(w), cdf(out))
  # no cell above the limit: no call, no error (the constants are given)
  nobody <- suppressMessages(ploidy_correction(raw, g = 0.97, n_cpu = 1, min_fragments = 1e9,
                                               block_args = utils::modifyList(pc_args, list(deep_fragments = 1e9))))
  expect_equal(nobody$ploidy_source, rep("too_shallow", 12)); expect_true(all(is.na(nobody$corr.ploidy)))
})

test_that("ploidy_correction needs a calibration factor for the block model (1.18.0)", {
  raw <- block_cells()[, 13:24]
  run <- function(obj, ...) suppressMessages(ploidy_correction(obj, n_cpu = 1, block_args = list(A = 0.04, phi_b = 0.1, deep_fragments = 1e5), ...))
  # the default g = 1 is not used
  expect_error(run(raw), "needs the calibration factor g")
  num <- run(raw, g = 0.97)
  expect_equal(num$overlap_g, rep(0.97, 12)); expect_equal(num$ploidy_source, rep("excess", 12))
  # the list of fit_overlap_g_pairs
  lst <- run(raw, g = list(g = 0.97, se = 0.002))
  expect_identical(cdf(lst), cdf(num))
  # colData overlap_g when g is not given
  col <- raw; col$overlap_g <- 0.9
  from_col <- run(col)
  expect_equal(from_col$overlap_g, rep(0.9, 12))
  expect_identical(from_col$scale_rpcn, run(raw, g = 0.9)$scale_rpcn)
  expect_false(isTRUE(all.equal(from_col$overlap_misfit, num$overlap_misfit)))
  expect_equal(run(col, g = 0.97)$overlap_g, rep(0.97, 12))               # a g that is given wins
  # g = NULL is a g that is not given: colData overlap_g, or the error
  expect_identical(cdf(run(col, g = NULL)), cdf(from_col))
  expect_error(run(raw, g = NULL), "needs the calibration factor g")
  # an overlap_g of 1 in every cell is what an earlier run with the uncalibrated default wrote: not a fitted g
  one <- raw; one$overlap_g <- 1
  expect_error(run(one), "overlap_g holds 1 for every cell: the uncalibrated default of an earlier run")
  expect_error(run(one, g = NULL), "overlap_g holds 1 for every cell")
  expect_equal(run(one, g = 0.97)$overlap_g, rep(0.97, 12))               # the way out: give g
  expect_equal(run(one, g = 1)$overlap_g, rep(1, 12))                     # a g of 1 that is asked for is used
  part <- raw; part$overlap_g <- c(0.97, rep(1, 11))                     # not 1 in every cell: a g per cell
  expect_equal(run(part)$overlap_g, c(0.97, rep(1, 11)))
  # a g that is not above 0 is refused by the block model
  expect_error(run(raw, g = 0), "g must be > 0")
  # without deep cells (300,000 fragments by default) the constants cannot be measured: the error says what to do
  expect_error(suppressMessages(ploidy_correction(raw, g = 0.97, n_cpu = 1)), "give A and phi_b as numbers")
  # the other methods keep their limit of 300,000 fragments
  expect_equal(ploidy_correction(raw, g = 0.97, n_cpu = 1, method = "excess")$ploidy_source, rep("too_shallow", 12))
})

test_that("copyCall delivers the copy numbers of the block model; method \"excess\" afterwards removes its columns (1.18.0)", {
  raw <- pc_cells()
  out <- suppressMessages(ploidy_correction(raw, g = pc_g, n_cpu = 1, block_args = pc_args))
  cc <- copyCall(out, n_cpu = 1)
  anchor <- rep("excess", 12); anchor[c(4, 8)] <- "none"
  expect_equal(cc$copy_anchor, anchor)
  expect_identical(asy(cc, "copy")[, -c(4, 8)], asy(cc, "copy_A")[, -c(4, 8)])
  expect_true(all(is.na(asy(cc, "copy")[, c(4, 8)])))
  expect_equal(unname(asy(cc, "copy"))[, -c(4, 8)], truth_of(raw)$k[, c(1:4, 13:16, 25:28)][, -c(4, 8)])
  expect_equal(call_ploidy(cc)$ploidy, out$corr.ploidy)
  expect_equal(call_ploidy(cc)$called, anchor == "excess")
  # the estimate of 1.17.0 on the same object: the block columns and the segment table do not describe it
  expect_equal(S4Vectors::metadata(cc)$ploidy_model, "block")
  cc$qc_overlap_adjacency <- FALSE                                      # as overlap_adjacency_qc writes for the block fit
  S4Vectors::metadata(cc)$overlap_adjacency_qc <- list(1)
  ex <- ploidy_correction(cc, g = pc_g, min_fragments = 1e4, n_cpu = 1, method = "excess")
  expect_false(any(c(block_cols, "qc_overlap_adjacency") %in% names(cdf(ex))))
  expect_null(S4Vectors::metadata(ex)$block_model); expect_null(S4Vectors::metadata(ex)$overlap_adjacency_qc)
  expect_equal(S4Vectors::metadata(ex)$ploidy_method, "excess"); expect_equal(S4Vectors::metadata(ex)$ploidy_model, "cell")
  expect_true(all(ex_cols %in% names(cdf(ex))))
  expect_true(any(is.finite(ex$A_prior)))                               # A is fitted per cell again, with its prior
  expect_equal(ex$ploidy_source[c(4, 8)], c("excess", "no_estimate"))   # 1e4 fragments are enough here
  # and the block model again
  back <- suppressMessages(ploidy_correction(ex, g = pc_g, n_cpu = 1, block_args = pc_args))
  expect_equal(S4Vectors::metadata(back)$ploidy_model, "block")
  expect_identical(cdf(back)[c(ex_cols, block_cols)], cdf(out)[c(ex_cols, block_cols)])
  expect_identical(bmod(back), bmod(out))
})

test_that("ploidy_correction warns about the arguments of the method that does not run, and a call limit above deep_fragments raises it (1.18.0)", {
  raw <- pc_cells()
  out <- suppressMessages(ploidy_correction(raw, g = pc_g, n_cpu = 1, block_args = pc_args))
  # excess_args belong to method "excess": with the default method a warning, and no effect
  expect_warning(w <- suppressMessages(ploidy_correction(raw, g = pc_g, n_cpu = 1, block_args = pc_args,
                                                         excess_args = list(states_max = 3L))),
                 "excess_args are arguments of method \"excess\" \\(cell_excess_A\\) and are ignored by the default method \"block\"")
  expect_identical(cdf(w), cdf(out)); expect_identical(bmod(w), bmod(out))
  expect_no_warning(suppressMessages(ploidy_correction(raw, g = pc_g, n_cpu = 1, block_args = pc_args, excess_args = list())))
  # block_args belong to the default method: with method "excess" a warning, and no effect
  ex <- ploidy_correction(raw, g = pc_g, min_fragments = 1e4, n_cpu = 1, method = "excess")
  expect_warning(v <- ploidy_correction(raw, g = pc_g, min_fragments = 1e4, n_cpu = 1, method = "excess", block_args = pc_args),
                 "block_args are arguments of the default method \"block\" \\(cell_block_model\\) and are ignored by method \"excess\"")
  expect_identical(cdf(v), cdf(ex)); expect_identical(asy(v, "copy_A"), asy(ex, "copy_A"))
  expect_null(bmod(v))
  # min_fragments above the 300,000 fragments of deep_fragments: deep_fragments follows it, with a message
  fixed <- list(A = 0.04, phi_b = 0.1)
  expect_message(hi <- ploidy_correction(raw, g = 0.97, n_cpu = 1, min_fragments = 4e5, block_args = fixed),
                 "min_fragments \\(4e\\+05\\) is above the limit of the cells that give the block constants; block_args deep_fragments is set to it")
  expect_equal(bmod(hi)$settings[c("min_fragments", "deep_fragments")], list(min_fragments = 4e5, deep_fragments = 4e5))
  expect_equal(hi$ploidy_source, rep("too_shallow", 12))                 # the cells have fewer fragments: no call, no error
  # a deep_fragments that is given stays, and at 300,000 there is nothing to raise
  expect_no_message(given <- ploidy_correction(raw, g = 0.97, n_cpu = 1, min_fragments = 4e5,
                                               block_args = c(fixed, list(deep_fragments = 5e5))))
  expect_equal(bmod(given)$settings[c("min_fragments", "deep_fragments")], list(min_fragments = 4e5, deep_fragments = 5e5))
  expect_no_message(at <- ploidy_correction(raw, g = 0.97, n_cpu = 1, min_fragments = 3e5, block_args = fixed))
  expect_equal(bmod(at)$settings[c("min_fragments", "deep_fragments")], list(min_fragments = 3e5, deep_fragments = 3e5))
  # the other methods have no deep_fragments: no message
  expect_no_message(ploidy_correction(raw, g = 0.97, n_cpu = 1, min_fragments = 4e5, method = "excess"))
})

test_that("another estimate removes what only a fit of the block model wrote: cell_excess_A and the methods \"excess\", \"overlap\" and \"window\" (1.18.0)", {
  # 12 cells with adjacency counts; the block model, then overlap_adjacency_qc on its segments
  raw <- block_sce(block_profiles(12, seed = 8), A = 0.04, phi = 0.1, h = 0.02, seed = 31, adj_mu = 200)
  fit <- suppressMessages(ploidy_correction(raw, g = 0.97, n_cpu = 1, block_args = list(A = 0.04, phi_b = 0.1, deep_fragments = 1e5)))
  fit <- overlap_adjacency_qc(fit, min_fragments = 1e5, min_cells = 3L)
  only_block <- c(block_cols, adj_qc_cols)
  expect_true(all(only_block %in% names(cdf(fit))))
  expect_true(all(c("block_model", "overlap_adjacency_qc") %in% names(S4Vectors::metadata(fit))))
  expect_equal(S4Vectors::metadata(fit)$ploidy_model, "block")
  cleared <- function(o) {
    expect_false(any(only_block %in% names(cdf(o))))
    expect_false(any(c("block_model", "overlap_adjacency_qc") %in% names(S4Vectors::metadata(o))))
    expect_false(identical(S4Vectors::metadata(o)$ploidy_model, "block"))
    expect_identical(cdf(o)[names(cdf(raw))], cdf(raw))                  # what the object held before the fit stays
    expect_identical(truth_of(o), truth_of(raw))
  }
  # cell_excess_A called directly: its own estimate, and no record of the model "block"
  ex <- cell_excess_A(fit, g = 0.97, min_fragments = 1e4)
  cleared(ex)
  expect_null(S4Vectors::metadata(ex)$ploidy_model)
  expect_identical(cdf(ex)[ex_cols], cdf(cell_excess_A(raw, g = 0.97, min_fragments = 1e4))[ex_cols])
  # ploidy_correction with each of the other methods
  pe <- ploidy_correction(fit, g = 0.97, min_fragments = 1e4, n_cpu = 1, method = "excess")
  cleared(pe)
  expect_equal(S4Vectors::metadata(pe)[c("ploidy_method", "ploidy_model")], list(ploidy_method = "excess", ploidy_model = "cell"))
  expect_identical(cdf(pe)[ex_cols], cdf(ex)[ex_cols])
  po <- suppressMessages(ploidy_correction(fit, g = 0.97, min_fragments = 1e4, min_fragments_pooled = 5e3, n_cpu = 1, method = "overlap"))
  cleared(po)
  expect_equal(S4Vectors::metadata(po)$ploidy_method, "overlap"); expect_null(S4Vectors::metadata(po)$ploidy_model)
  expect_true("hmm_cn" %in% SummarizedExperiment::assayNames(po)); expect_true("hmm_ploidy" %in% names(cdf(po)))
  local_mocked_bindings(identify_subclones = function(sbird_sce, ...) {
    SummarizedExperiment::colData(sbird_sce)[["pc_groups"]] <- 1L; sbird_sce })
  win <- fit; win$est_ploidy <- 2 + seq(-0.05, 0.05, length.out = 12); win$total_reads <- 1e6
  pw <- ploidy_correction(win, method = "window")
  cleared(pw)
  expect_equal(S4Vectors::metadata(pw)$ploidy_method, "window"); expect_null(S4Vectors::metadata(pw)$ploidy_model)
  expect_equal(pw$ploidy_source, rep("window", 12))
  # the object of an estimate that is not the block model keeps its record of the model
  expect_equal(S4Vectors::metadata(cell_excess_A(pe, g = 0.97, min_fragments = 1e4))$ploidy_model, "cell")
})

# ---- dispense_blocks ---------------------------------------------------------------------------------------------------------

test_that("dispense_blocks groups the cells by blocks of rows in dispense order (1.18.0)", {
  g <- expand.grid(col = 1:5, row = 3:26)                               # 24 rows of 5 wells
  sce <- well_sce(g$row, g$col); sce$chip_row <- g$row; sce$chip_column <- g$col
  out <- dispense_blocks(sce)                                           # 8 rows per block, from the first row with cells
  expect_equal(out$dispense_block, c("b1_3-10", "b2_11-18", "b3_19-26")[(g$row - 3) %/% 8 + 1])
  expect_equal(as.integer(table(out$dispense_block)), c(40L, 40L, 40L))
  expect_equal(dispense_blocks(sce, block = 12)$dispense_block, c("b1_3-14", "b2_15-26")[(g$row - 3) %/% 12 + 1])
  # first = the position at which the dispense started; the last block (rows 25 and 26, 10 cells) joins the one before
  expect_equal(dispense_blocks(sce, first = 1)$dispense_block, c("b1_3-8", "b2_9-16", "b3_17-26")[pmin((g$row - 1) %/% 8, 2) + 1])
  expect_equal(dispense_blocks(sce, first = 1, min_cells = 10)$dispense_block,
               c("b1_3-8", "b2_9-16", "b3_17-24", "b4_25-26")[(g$row - 1) %/% 8 + 1])
  # blocks of columns
  expect_equal(dispense_blocks(sce, direction = "column", block = 2, min_cells = 1)$dispense_block,
               c("b1_1-2", "b2_3-4", "b3_5-5")[(g$col - 1) %/% 2 + 1])
  # by: the dispenses of a chip, each with its own blocks and its own start
  sce$smp <- ifelse(g$row <= 14, "N1", "T1")
  by <- dispense_blocks(sce, by = "smp", min_cells = 10)
  expect_equal(by$dispense_block, ifelse(g$row <= 10, "N1:b1_3-10", ifelse(g$row <= 14, "N1:b2_11-14",
                                                                         ifelse(g$row <= 22, "T1:b1_15-22", "T1:b2_23-26"))))
  sce$smp[1:3] <- NA
  expect_true(all(is.na(dispense_blocks(sce, by = "smp", min_cells = 10)$dispense_block[1:3])))
  # the name of the column; other columns stay
  nm <- dispense_blocks(sce, name = "blk")
  expect_equal(nm$blk, out$dispense_block); expect_null(nm$dispense_block); expect_equal(nm$chip_row, g$row)
  # cells without a position
  na <- sce; na$chip_row[c(1, 7, 120)] <- NA
  expect_equal(dispense_blocks(na)$dispense_block, replace(out$dispense_block, c(1, 7, 120), NA))
  expect_error(dispense_blocks(sce, block = 0), "block must be a number >= 1")
  expect_error(dispense_blocks(sce, by = "nope"), "no colData column nope")
  expect_error(dispense_blocks(sce, direction = "diagonal"), "should be one of")
})

test_that("dispense_blocks merges blocks with few cells: the first into the next, the others into the one before (1.18.0)", {
  wells <- c(1, 5, 1, 5, 1)                                             # wells per row in five blocks of 8 rows: 8, 40, 8, 40, 8 cells
  row <- rep(1:40, times = rep(wells, each = 8)); col <- sequence(rep(wells, each = 8))
  sce <- well_sce(row, col); sce$chip_row <- row; sce$chip_column <- col
  expect_equal(dispense_blocks(sce)$dispense_block, ifelse(row <= 24, "b1_1-24", "b2_25-40"))     # min_cells = 30
  expect_equal(dispense_blocks(sce, min_cells = 8)$dispense_block,
               c("b1_1-8", "b2_9-16", "b3_17-24", "b4_25-32", "b5_33-40")[(row - 1) %/% 8 + 1])
  expect_equal(dispense_blocks(sce, min_cells = 9)$dispense_block, ifelse(row <= 24, "b1_1-24", "b2_25-40"))
  expect_equal(unique(dispense_blocks(sce, min_cells = 1e4)$dispense_block), "b1_1-40")           # one block is left
  # a gap in the rows (rows 13 to 20 hold no cell): the labels give the rows that hold cells
  gap <- sce[, !(row %in% 13:20)]
  expect_equal(sort(unique(dispense_blocks(gap, min_cells = 4)$dispense_block)), c("b1_1-8", "b2_9-12", "b3_21-24", "b4_25-32", "b5_33-40"))
  # the third block now has 4 cells: with min_cells = 8 it joins the second, whose label spans the gap
  expect_equal(sort(unique(dispense_blocks(gap, min_cells = 8)$dispense_block)), c("b1_1-8", "b2_9-24", "b3_25-32", "b4_33-40"))
  expect_equal(as.integer(table(dispense_blocks(gap, min_cells = 8)$dispense_block)), c(8L, 24L, 40L, 8L))
})

test_that("dispense_blocks finds the positions: chip_row / chip_column, well_row / well_column, or the cell IDs (1.18.0)", {
  g <- expand.grid(col = 1:5, row = 3:26)
  lab <- c("b1_3-10", "b2_11-18", "b3_19-26")[(g$row - 3) %/% 8 + 1]
  plain <- paste0("cell", seq_len(nrow(g)))
  both <- well_sce(g$row, g$col, plain)
  both$chip_row <- g$row; both$chip_column <- g$col; both$well_row <- rev(g$row); both$well_column <- g$col
  expect_equal(dispense_blocks(both)$dispense_block, lab)               # the chip position first
  well <- well_sce(g$row, g$col, plain); well$well_row <- g$row; well$well_column <- g$col
  expect_equal(dispense_blocks(well)$dispense_block, lab)
  ids <- dispense_blocks(well_sce(g$row, g$col))                        # no colData: the -R##-C## suffix of the cell IDs
  expect_equal(ids$dispense_block, lab)
  expect_equal(names(SummarizedExperiment::colData(ids)), "dispense_block")
  expect_equal(dispense_blocks(well_sce(g$row, g$col), direction = "column", block = 2, min_cells = 1)$dispense_block,
               c("b1_1-2", "b2_3-4", "b3_5-5")[(g$col - 1) %/% 2 + 1])
  # no position anywhere: every label is NA, with a warning
  expect_warning(nowhere <- dispense_blocks(well_sce(g$row, g$col, plain)), "no cell has a chip position")
  expect_true(all(is.na(nowhere$dispense_block))); expect_length(nowhere$dispense_block, nrow(g))
  # an object without column names has no cell IDs to read: the same warning, no error
  anon <- well_sce(g$row, g$col); colnames(anon) <- NULL
  expect_warning(none <- dispense_blocks(anon), "no cell has a chip position")
  expect_true(all(is.na(none$dispense_block)))
  anon$chip_row <- g$row; anon$chip_column <- g$col                      # ... and with the positions in colData it has blocks
  expect_no_warning(pos <- dispense_blocks(anon))
  expect_equal(pos$dispense_block, lab)
  na_pos <- well_sce(g$row, g$col, plain); na_pos$chip_row <- NA_real_; na_pos$chip_column <- g$col
  expect_warning(dispense_blocks(na_pos), "every block label is NA")
  # columns by name
  own <- well_sce(g$row, g$col, plain); own$r <- g$row; own$k <- g$col
  expect_equal(dispense_blocks(own, row = "r", col = "k")$dispense_block, lab)
  expect_error(dispense_blocks(own, row = "r"), "give both row and col")
  expect_error(dispense_blocks(own, row = "r", col = "nope"), "no colData column nope")
  # ... also names that are not syntactic, for the positions, the dispenses and the column that is written
  odd <- well_sce(g$row, g$col, plain); cd <- SummarizedExperiment::colData(odd)
  cd[["chip-row"]] <- g$row; cd[["chip col"]] <- g$col; cd[["the sample"]] <- ifelse(g$row <= 14, "N1", "T1")
  SummarizedExperiment::colData(odd) <- cd
  expect_equal(dispense_blocks(odd, row = "chip-row", col = "chip col")$dispense_block, lab)
  by <- dispense_blocks(odd, row = "chip-row", col = "chip col", by = "the sample", min_cells = 10, name = "my-blocks")
  expect_equal(names(SummarizedExperiment::colData(by)), c("chip-row", "chip col", "the sample", "my-blocks"))
  expect_equal(SummarizedExperiment::colData(by)[["my-blocks"]],
               ifelse(g$row <= 10, "N1:b1_3-10", ifelse(g$row <= 14, "N1:b2_11-14", ifelse(g$row <= 22, "T1:b1_15-22", "T1:b2_23-26"))))
  expect_equal(dispense_blocks(odd, row = "chip-row", col = "chip col", direction = "column", block = 2, min_cells = 1)$dispense_block,
               c("b1_1-2", "b2_3-4", "b3_5-5")[(g$col - 1) %/% 2 + 1])
})

# ---- average_profile and hop_donor_profile -------------------------------------------------------------------------------

test_that("average_profile is the mean relative depth of the deep cells outside S phase, 1 outside the bins of the fit (1.18.0)", {
  x <- block_sce(block_profiles(8, seed = 4), seed = 5, x_copy = 1)
  rd <- SummarizedExperiment::rowData(x)
  rd$overlap_bin_set <- !(seq_len(nrow(x)) %in% 50:60)                   # masked bins
  rd$arm_excluded <- seq_len(nrow(x)) <= 10                              # an excluded arm that is still in the bin set
  SummarizedExperiment::rowData(x) <- rd
  x$s_phase[2] <- TRUE
  N <- asy(x, "overlap_N"); N[, 3] <- round(0.3 * N[, 3]); SummarizedExperiment::assay(x, "overlap_N") <- N     # cell 3 is shallow
  used <- setdiff(1:1200, c(1:10, 50:60)); R <- asy(x, "reads")
  by_hand <- function(cells) {
    Y <- sweep(R[, cells, drop = FALSE], 2, colMeans(R[used, cells, drop = FALSE]), "/")
    q <- rowMeans(Y); q <- q / mean(q[used])
    out <- rep(1, nrow(x)); out[used] <- q[used]; out
  }
  q <- average_profile(x, min_fragments = 1e5)
  expect_length(q, nrow(x))
  expect_equal(q, by_hand(c(1, 4:8)))                                    # without the S-phase cell and the shallow cell
  expect_equal(mean(q[used]), 1)
  expect_true(all(q[c(1:10, 50:60, 1201:1300)] == 1))                    # excluded arm, masked bins, chrX
  expect_gt(stats::sd(q[used]), 0.02)                                    # copy number changes of the cells show
  # the cells: indices, names or a logical; the two conditions still apply
  expect_equal(average_profile(x, cells = 4:8, min_fragments = 1e5), by_hand(4:8))
  expect_equal(average_profile(x, cells = colnames(x)[4:8], min_fragments = 1e5), by_hand(4:8))
  expect_equal(average_profile(x, cells = seq_len(8) >= 4, min_fragments = 1e5), by_hand(4:8))
  expect_equal(average_profile(x, cells = 1:5, min_fragments = 1e5), by_hand(c(1, 4, 5)))
  # the S-phase flag: a column, a logical per cell, or none
  expect_equal(average_profile(x, min_fragments = 1e5, s_phase = NULL), by_hand(c(1, 2, 4:8)))
  expect_equal(average_profile(x, min_fragments = 1e5, s_phase = seq_len(8) == 8), by_hand(c(1, 2, 4:7)))
  y <- x; y$s_phase <- NULL
  expect_equal(average_profile(y, min_fragments = 1e5), by_hand(c(1, 2, 4:8)))      # an absent column leaves out no cell
  expect_equal(average_profile(x, min_fragments = 1e4), by_hand(c(1, 3:8)))         # the fragment limit
  # fewer than 3 cells: flat
  expect_equal(average_profile(x, cells = 4:5, min_fragments = 1e5), rep(1, nrow(x)))
  expect_equal(average_profile(x), rep(1, nrow(x)))                      # default limit 300,000 fragments: no cell here
  # the depth of the cells that are left out does not matter
  R2 <- R; R2[, 2:3] <- 5 * R2[, 2:3] + 1; z <- x; SummarizedExperiment::assay(z, "reads") <- R2
  expect_equal(average_profile(z, min_fragments = 1e5), q)
  z <- x; SummarizedExperiment::assay(z, "reads") <- NULL
  expect_error(average_profile(z), "needs the assays reads and overlap_N")
  # the errors of the S-phase flag name the argument
  expect_error(average_profile(x, s_phase = "nope"), "^s_phase \"nope\" is not a colData column")
  expect_error(average_profile(x, s_phase = c(TRUE, FALSE)), "^s_phase must be a colData column name or one value per cell")
})

test_that("the ambient and the donor shapes of cell_block_model are the average profiles of the block and of the object (1.18.0)", {
  x <- block_cells()[, c(1:12, 25:36)]                                  # blocks b1 and b3
  out <- block_fit(x, A = 0.04, phi_b = 0.2, hop = 0.1)
  E <- asy(x, "overlap_E_panel")
  wmean <- function(q, j) sum(E[, j] * q) / sum(E[, j])                  # E-weighted mean over the bins of a cell
  qa <- list(b1 = average_profile(x, cells = 1:12, min_fragments = 1e5), b3 = average_profile(x, cells = 13:24, min_fragments = 1e5))
  qd <- average_profile(x, min_fragments = 1e5)
  expect_false(isTRUE(all.equal(qa$b1, qa$b3)))
  amb <- vapply(1:24, function(j) 0.2 * wmean(qa[[x$dispense_block[j]]], j), 0)
  hop <- vapply(1:24, function(j) out$scale_ploidy[j] * 0.1 / 0.9 * wmean(qd, j), 0)
  # (bins of segments shorter than 10 bins are in no segment: a small difference)
  expect_equal(out$f_ambient, amb, tolerance = 1e-3)
  expect_equal(out$f_hopping, hop, tolerance = 1e-3)
  # with the other block's shape the numbers do not agree as well
  swap <- vapply(1:24, function(j) 0.2 * wmean(qa[[setdiff(c("b1", "b3"), x$dispense_block[j])]], j), 0)
  expect_gt(max(abs(out$f_ambient - swap)), 10 * max(abs(out$f_ambient - amb)))
  # over the bins of the fitted segments the numbers are exact
  expect_equal(out$f_ambient, vapply(1:24, function(j) 0.2 * seg_mean(out, qa[[x$dispense_block[j]]], j), 0))
  expect_equal(out$f_hopping, vapply(1:24, function(j) out$scale_ploidy[j] * 0.1 / 0.9 * seg_mean(out, qd, j), 0))
})

test_that("a block with fewer than 3 deep cells outside S phase takes the sample's average profile as its ambient shape (1.18.0)", {
  x <- block_cells()[, c(1:12, 25:36)]                                  # blocks b1 and b3
  x$dispense_block[1:2] <- "two"                                        # a block of 2 deep cells
  x$dispense_block[13:17] <- "five"; x$s_phase[13:15] <- TRUE           # a block of 5 deep cells, 3 of them in S phase
  out <- block_fit(x, A = 0.04, phi_b = 0.2, hop = 0)
  amb <- function(q, cells) vapply(cells, function(j) 0.2 * seg_mean(out, q, j), 0)
  q_sample <- average_profile(x, min_fragments = 1e5)                    # the 21 deep cells of the object outside S phase
  expect_equal(q_sample, average_profile(x, cells = c(1:12, 16:24), min_fragments = 1e5, s_phase = NULL))
  small <- c(1:2, 13:17)
  expect_equal(out$f_ambient[small], amb(q_sample, small))
  # not a flat profile (which gives phi_b itself), and not the profile of the block's own deep cells
  expect_false(isTRUE(all.equal(out$f_ambient[small], rep(0.2, 7))))
  own5 <- average_profile(x, cells = 13:17, min_fragments = 1e5, s_phase = NULL)
  expect_false(isTRUE(all.equal(out$f_ambient[13:17], amb(own5, 13:17))))
  # the blocks with 3 or more such cells keep their own shape
  expect_equal(out$f_ambient[3:12], amb(average_profile(x, cells = 3:12, min_fragments = 1e5), 3:12))
  expect_equal(out$f_ambient[18:24], amb(average_profile(x, cells = 18:24, min_fragments = 1e5), 18:24))
  expect_false(isTRUE(all.equal(out$f_ambient[3:12], amb(q_sample, 3:12))))
  # with exactly 3 such cells the block has its own shape
  x$s_phase[15] <- FALSE
  three <- block_fit(x, A = 0.04, phi_b = 0.2, hop = 0)
  q3 <- average_profile(x, cells = 15:17, min_fragments = 1e5)
  expect_equal(three$f_ambient[13:17], vapply(13:17, function(j) 0.2 * seg_mean(three, q3, j), 0))
})

test_that("colData columns are found under the names they have, also names that are not syntactic (1.18.0)", {
  x <- block_cells()[, c(1:6, 13:18)]; x$s_phase[1] <- TRUE
  ref <- block_fixed(x)
  y <- x; cd <- SummarizedExperiment::colData(y)
  cd[["my-blocks"]] <- x$dispense_block; cd[["hop share"]] <- x$contam_hop; cd[["S phase"]] <- x$s_phase
  cd$dispense_block <- NULL; cd$contam_hop <- NULL; cd$s_phase <- NULL
  SummarizedExperiment::colData(y) <- cd
  out <- block_fixed(y, block = "my-blocks", hop = "hop share", s_phase = "S phase")
  expect_true(all(c("my-blocks", "hop share", "S phase") %in% names(SummarizedExperiment::colData(out))))   # kept as they are
  expect_equal(out$block_id, x$dispense_block); expect_equal(out$block_h, x$contam_hop)
  expect_equal(out$block_deep, seq_len(12) != 1)
  expect_equal(bmod(out)$settings[c("block", "s_phase", "hopping")], list(block = "my-blocks", s_phase = TRUE, hopping = TRUE))
  expect_identical(cdf(out)[c(ex_cols, block_cols)], cdf(ref)[c(ex_cols, block_cols)])
  expect_identical(bmod(out)$segments, bmod(ref)$segments); expect_identical(bmod(out)$constants, bmod(ref)$constants)
  expect_equal(average_profile(y, min_fragments = 1e5, s_phase = "S phase"), average_profile(x, min_fragments = 1e5))
  # the blocks of pass 1 as well: the constants are measured per block of the column
  m_ref <- block_fit(x, phi_grid = c(0, 0.1, 0.2, 0.3), n_boot = 0L, min_block_cells = 5L)
  m_out <- block_fit(y, block = "my-blocks", hop = "hop share", s_phase = "S phase", phi_grid = c(0, 0.1, 0.2, 0.3), n_boot = 0L,
                     min_block_cells = 5L)
  expect_equal(bmod(m_out)$constants$block, c("b1", "b2"))
  expect_identical(bmod(m_out)$constants, bmod(m_ref)$constants); expect_identical(bmod(m_out)$profile, bmod(m_ref)$profile)
})

test_that("hop_donor_profile mixes the samples' profiles by the exposure of the row and column mates (1.18.0)", {
  # a chip of 2 x 3 wells in the fit (experiments A and B) and one well outside the fit
  w <- data.frame(cell_id = c("w11", "w12", "w13", "w21", "w22", "w23", "w31"),
                  experiment = c("A", "A", "B", "A", "B", "B", "A"),
                  row = c(1, 1, 1, 2, 2, 2, 3), column = c(1, 2, 3, 1, 2, 3, 1),
                  in_fit = c(TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, FALSE),
                  x = c(1, 2, 3, 4, 5, 6, 7),
                  h_row = c(0.002, 0.002, 0.004, 0.002, 0.004, 0.004, 0.002),
                  h_col = c(0.001, 0.001, 0.001, 0.003, 0.001, 0.002, 0.001), stringsAsFactors = FALSE)
  # the documented formula, well by well: mates = the other wells of the fit in the same row / the same column
  share <- function(i) {
    rm <- setdiff(which(w$row == w$row[i] & w$in_fit), i); cm <- setdiff(which(w$column == w$column[i] & w$in_fit), i)
    num <- vapply(c("A", "B"), function(e) w$h_row[i] * sum(w$x[rm][w$experiment[rm] == e]) +
                    w$h_col[i] * sum(w$x[cm][w$experiment[cm] == e]), 0)
    num / sum(num)
  }
  S <- t(vapply(1:6, share, c(A = 0, B = 0)))
  expect_equal(S[1, ], c(A = 8 / 14, B = 6 / 14))                       # w11: 0.002 x (2 | 3) + 0.001 x (4 | 0), by hand
  expect_equal(S[3, ], c(A = 2 / 3, B = 1 / 3))                         # w13: 0.004 x (3 | 0) + 0.001 x (0 | 6)
  sce <- well_sce(rep(1, 9), 1:9, ids = c(w$cell_id, "zz", "w12"))       # the wells, a cell that the fit does not know, a repeat
  sce <- sce[rep(1, 5), ]; rownames(sce) <- paste0("bin", 1:5)
  pa <- c(1, 1.2, 0.8, 1, 1); pb <- c(0.5, 1.5, 1, 1, 1)
  out <- hop_donor_profile(sce, list(wells = w), list(A = pa, B = pb))
  sh <- attr(out, "shares")
  expect_equal(dim(out), c(5L, 9L)); expect_equal(dimnames(out), list(rownames(sce), colnames(sce)))
  expect_equal(dimnames(sh), list(colnames(sce), c("A", "B")))
  expect_equal(unname(rowSums(sh)), rep(1, 9))
  expect_equal(unname(sh[1:6, ]), unname(S))
  expect_equal(unname(sh[9, ]), unname(S[2, ]))
  # wells outside the fit, and cells without a well, take the median shares of the object's cells
  med <- apply(sh[c(1:6, 9), ], 2, stats::median); med <- med / sum(med)
  expect_equal(unname(sh[7, ]), unname(med)); expect_equal(unname(sh[8, ]), unname(med))
  # the profile of a cell = the profiles of the samples mixed by its shares
  expect_equal(out, outer(pa, sh[, "A"]) + outer(pb, sh[, "B"]), ignore_attr = TRUE)
  expect_equal(unname(out[, 1]), pa * 8 / 14 + pb * 6 / 14)
  # the order of the profiles does not matter, a profile too many neither; a data.table of wells is read as well
  expect_equal(hop_donor_profile(sce, list(wells = data.table::as.data.table(w)), list(C = pb, B = pb, A = pa)), out)
  # an object of one sample: the median over its own cells
  own <- hop_donor_profile(sce[, c(1, 2, 4, 7)], list(wells = w), list(A = pa, B = pb))
  m3 <- apply(S[c(1, 2, 4), ], 2, stats::median)
  expect_equal(unname(attr(own, "shares")[4, ]), unname(m3 / sum(m3)))
  # a well without hopping (rates 0) takes the median shares too
  w0 <- w; w0$h_row[2] <- 0; w0$h_col[2] <- 0
  s0 <- attr(hop_donor_profile(sce[, 1:6], list(wells = w0), list(A = pa, B = pb)), "shares")
  m0 <- apply(S[c(1, 3:6), ], 2, stats::median)
  expect_equal(unname(s0[2, ]), unname(m0 / sum(m0))); expect_equal(unname(s0[-2, ]), unname(S[-2, ]))
  # the result is a donor_profile of cell_block_model
  x <- block_cells()[, 13:18]
  wx <- w[1:6, ]; wx$cell_id <- colnames(x)
  dp <- hop_donor_profile(x, list(wells = wx), list(A = rep(1, 1200), B = rep(2, 1200)))
  fit <- block_fit(x, A = 0.04, phi_b = 0.1, hop = 0.1, donor_profile = dp)
  expect_equal(bmod(fit)$settings$donor_profile, "per cell")
  expect_equal(fit$f_hopping, fit$scale_ploidy * 0.1 / 0.9 * (S[, "A"] + 2 * S[, "B"]), ignore_attr = TRUE)
  # input checks
  expect_error(hop_donor_profile(sce, list(wells = w), list(A = pa)), "no profile for the experiment\\(s\\) B")
  expect_error(hop_donor_profile(sce, list(wells = w), list(pa, pb)), "named list")
  expect_error(hop_donor_profile(sce, list(wells = w), list(A = pa, B = pb[1:3])), "one value per row")
  expect_error(hop_donor_profile(sce, list(), list(A = pa, B = pb)), "fit_chip_contamination")
  expect_error(hop_donor_profile(sce, list(wells = w[, names(w) != "experiment"]), list(A = pa, B = pb)), "need the columns")
  wn <- w; wn$experiment <- NA_character_
  expect_error(hop_donor_profile(sce, list(wells = wn), list(A = pa, B = pb)), "no experiment label")
})
