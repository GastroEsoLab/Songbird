# overlap_adjacency_qc (1.18.0, TODO B6): the call of each segment of the block model against its read depth and
# its same-molecule neighbours (adjacency): the adjacency scale, the adjacency copies, the flag per segment and
# per cell, and the two agreement shares. Synthetic data only.
#
# The rule: a segment is flagged when its call k is at least min_excess above its depth copies while its
# adjacency copies are within max_adjacency_diff of the depth copies. The overlap copies (ovl) of the segment are
# not read for the flag; they only give overlap_agreement.
#
# Two kinds of objects:
#  - oaq_direct(): a small object with a hand-made segment table (the columns that cell_block_model writes), so
#    that the scale, the adjacency copies, the flags and the shares are known numbers;
#  - oaq_model_sce(): cells drawn from the block model with adjacency counts, run through cell_block_model.

OAQ_COLS <- c("adjacency_scale", "overlap_agreement", "adjacency_agreement", "overlap_adjacency_share",
              "qc_overlap_adjacency")

# ---- (i) hand-made segment tables ---------------------------------------------------------------------------

# the segments of one cell: bins n, called copies k, depth copies, overlap copies and the adjacency sums
# adj_s2 = sum N (N - 1) / L and adj_dex = sum (D_sig - 3/26 D_bg)
oaq_segs <- function(n, k, depth_cn = k, ovl = k, adj_s2, adj_dex) {
  data.frame(n = n, k = k, depth_cn = depth_cn, ovl = ovl, adj_s2 = adj_s2, adj_dex = adj_dex)
}
# a clean cell with 2, 3 and 1 copies whose own adjacency scale, sum(adj_dex) / sum(adj_s2 / k), is m
oaq_ref <- function(m) oaq_segs(n = c(100, 60, 40), k = c(2, 3, 1), adj_s2 = c(200, 180, 40), adj_dex = m * c(100, 60, 40))
# a cell of 100 bins; at the adjacency scale m its last b bins are a segment that the rule flags: called 3, depth
# 1 copy, overlaps 5 copies, adjacency 1 copy. Its own adjacency scale is m * 103 / 101
oaq_small <- function(b, m = 100) {
  oaq_segs(n = c(100 - b, b), k = c(2, 3), depth_cn = c(2, 1), ovl = c(2, 5), adj_s2 = c(200, 3), adj_dex = m * c(100, 3))
}
# fifteen segments (290 bins) around the limits of the rule. At the adjacency scale 100 the adjacency copies are
# 100 * adj_s2 / adj_dex = 2, 1, 1, 1.5, 1.5, 1.5, 1.49, 12 (no excess), 12 (negative excess), 12 (20, capped), 2,
# 2.49, 2.5, 1, 3. Segment:
#    1  the call at the depth, everything agrees
#    2  the pattern of the flag: called 3 at a depth of 1 copy, adjacency 1 copy (overlaps 5)
#    3  overlaps 5 copies, but the call stays at the depth (1): no excess of the call
#    4  the call exactly 1.5 above the depth (low overlap copies: they are not read)
#    5  the call 1.49 above the depth
#    6  the adjacency exactly 0.5 from the depth
#    7  the adjacency 0.49 from the depth
#    8, 9, 10  called 2 above the depth; the adjacency reads 12 (no excess, a negative excess, 20 copies capped)
#   11  called 2 above the depth, adjacency at the depth, no overlap copies (NA)
#   12, 13  called 1 above the depth; overlaps 0.5 and 0.49 from the call, adjacency 0.49 and 0.5 from the call
#   14  called 1 above the depth, adjacency at the depth
#   15  called 2 below the depth, adjacency at the depth
oaq_probe <- function() oaq_segs(
  n        = c(100,  30,  20,  10,   15,  25,  10,  10,  10,   10,  10,  10,   10,  10,  10),
  k        = c(  2,   3,   1,   3,    3,   3,   3,   4,   4,    4,   4,   2,    2,   2,   1),
  depth_cn = c(  2,   1,   1, 1.5, 1.51,   1,   1,   2,   2,    2,   2,   1,    1,   1,   3),
  ovl      = c(2.1,   5,   5,   1,    5,   5,   5,   9,   9,    4,  NA, 2.5, 2.49,   2,   1),
  adj_s2   = c(200, 100, 100, 150,  150, 150, 149, 100, 100, 2000, 200, 249,  250, 100, 300),
  adj_dex  = c(1e4, 1e4, 1e4, 1e4,  1e4, 1e4, 1e4,   0,  -5,  1e4, 1e4, 1e4,  1e4, 1e4, 1e4))

# The object: one cell per entry of segs (NULL = a cell without fitted segments), with A_status, the fragments as
# colData block_fragments (frag_col; the count that cell_block_model writes) and as the assay overlap_N (20
# autosomal bins, and 5 bins of chrX that are not counted), and the segment table in metadata block_model, with
# the columns of cell_block_model. The settings of the fit hold the depth SD only: no min_bin_fraction and no
# n_cells (the objects have column names).
oaq_direct <- function(segs, status = "ok", frags = 4e5, s_phase = NULL, frag_col = TRUE) {
  ids <- names(segs); n <- length(ids); frags <- rep_len(frags, n)
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(overlap_N = matrix(rep(frags / 20, each = 25), 25, n)))
  SummarizedExperiment::rowData(sce)$chr <- c(rep(c("1", "2"), each = 10), rep("X", 5))
  SummarizedExperiment::rowData(sce)$overlap_bin_set <- TRUE
  colnames(sce) <- ids
  sce$A_status <- rep_len(status, n)
  if (frag_col) sce$block_fragments <- frags
  if (!is.null(s_phase)) sce$s_phase <- rep_len(s_phase, n)
  tab <- do.call(rbind, lapply(ids, function(id) {
    s <- segs[[id]]
    if (is.null(s)) return(NULL)
    last <- cumsum(s$n)
    data.frame(cell = id, segment = seq_len(nrow(s)), row_first = last - s$n + 1, row_last = last, n = s$n, k = s$k,
               depth_cn = s$depth_cn, C = NA_real_, E = NA_real_, mu = NA_real_, z = NA_real_, f = 0, ovl = s$ovl,
               ovl_raw = s$ovl, adj_s2 = s$adj_s2, adj_dex = s$adj_dex, stringsAsFactors = FALSE)
  }))
  rownames(tab) <- NULL
  S4Vectors::metadata(sce)$block_model <- list(segments = tab, settings = list(depth_sd = 0.25))
  sce
}

# The standard object, 19 cells:
#   r01-r10  reference cells (status ok, 400,000 fragments, not in S phase) with the adjacency scales OAQ_M
#   p1       the probe (status ambiguous: assessed, no reference cell)
#   s1-s4    cells in S phase with 10 flagged bins of 100 (assessed, no reference cells)
#   l1       the same cell with 200,000 fragments (below the default limit)
#   b1, b2   5 and 6 flagged bins of 100 (status no_low_state): at and above the default max_share
#   n1       a cell without fitted segments
OAQ_M <- c(80, 96, 98, 100, 100, 100, 100, 102, 150, 160)          # median 100, mean 108.6
oaq_std <- function(frag_col = TRUE) {
  segs <- c(stats::setNames(lapply(OAQ_M, oaq_ref), sprintf("r%02d", 1:10)), list(p1 = oaq_probe()),
            stats::setNames(rep(list(oaq_small(10)), 4), paste0("s", 1:4)),
            list(l1 = oaq_small(10), b1 = oaq_small(5), b2 = oaq_small(6)), list(n1 = NULL))
  oaq_direct(segs, status = c(rep("ok", 10), "ambiguous", rep("ok", 5), "no_low_state", "no_low_state", "no_estimate"),
             frags = c(rep(4e5, 15), 2e5, 4e5, 4e5, 5e4), s_phase = c(rep(FALSE, 11), rep(TRUE, 4), rep(FALSE, 4)),
             frag_col = frag_col)
}
oaq_segments <- function(sce, cell = NULL) {
  sg <- S4Vectors::metadata(sce)$block_model$segments
  if (is.null(cell)) sg else sg[sg$cell %in% cell, , drop = FALSE]
}

test_that("the adjacency scale is the median over the reference cells of sum(adj_dex) / sum(adj_s2 / k) (1.18.0)", {
  out <- overlap_adjacency_qc(oaq_std())
  # one scale for all cells; the median (100), not the mean (108.6) of the ten reference cells
  expect_equal(out$adjacency_scale, rep(100, 19))
  sc <- S4Vectors::metadata(out)$overlap_adjacency_qc$scale
  expect_equal(sc, data.frame(group = "all", cells = 10L, adjacency_scale = 100, robust_cv = stats::mad(OAQ_M) / 100,
                              stringsAsFactors = FALSE))
  # the scale of one cell is the ratio of the two sums: (4500 + 12000 + 3000) / (100 / 2 + 300 / 3 + 50 / 1) = 97.5;
  # not the mean of the ratios per segment (90), nor their mean weighted by bins (93)
  one <- oaq_direct(list(w = oaq_segs(n = c(100, 60, 40), k = c(2, 3, 1), adj_s2 = c(100, 300, 50),
                                      adj_dex = c(4500, 12000, 3000))))
  expect_equal(overlap_adjacency_qc(one, min_cells = 1)$adjacency_scale, 97.5)
})

test_that("reference cells have the status ok, are not in S phase and have at least min_fragments fragments (1.18.0)", {
  n_ref <- function(x, ...) S4Vectors::metadata(overlap_adjacency_qc(x, ...))$overlap_adjacency_qc$scale$cells
  std <- oaq_std()
  expect_equal(n_ref(std), 10L)
  # every status "ok": the probe and the two cells b1, b2 become reference cells (n1 has no segments)
  ok <- std; ok$A_status <- "ok"
  expect_equal(n_ref(ok), 13L)
  # a lower fragment limit: the cell l1 becomes one
  expect_equal(n_ref(std, min_fragments = 1e5), 11L)
  # no S-phase flag: the four S-phase cells become reference cells, and the median moves (own scale 10300 / 101)
  nos <- std; nos$s_phase <- NULL
  o <- overlap_adjacency_qc(nos)
  expect_equal(S4Vectors::metadata(o)$overlap_adjacency_qc$scale$cells, 14L)
  expect_equal(o$adjacency_scale, rep((100 + 10300 / 101) / 2, 19))
  # a cell without an excess of adjacency signal over background (own scale 0) is not a reference cell; its
  # segments read the cap of 12 copies and are not flagged
  zero <- std
  sg <- S4Vectors::metadata(zero)$block_model$segments
  sg$adj_dex[sg$cell == "r10"] <- 0
  S4Vectors::metadata(zero)$block_model$segments <- sg
  expect_warning(overlap_adjacency_qc(zero), "group all has 9 reference cell")
  o <- overlap_adjacency_qc(zero, min_cells = 9)
  expect_equal(S4Vectors::metadata(o)$overlap_adjacency_qc$scale$cells, 9L)
  expect_equal(o$adjacency_scale, rep(100, 19))
  expect_equal(oaq_segments(o, "r10")$adj, rep(12, 3))
  expect_false(o$qc_overlap_adjacency[10])
  expect_equal(o$adjacency_agreement[10], 0)
  # an object without A_status has no reference cell
  nost <- std; nost$A_status <- NULL
  expect_warning(o <- overlap_adjacency_qc(nost), "group all has 0 reference cell")
  expect_true(all(is.na(o$adjacency_scale)))
  expect_true(all(is.na(o$qc_overlap_adjacency)))
})

test_that("adjacency copies of a segment are pmin(12, scale * adj_s2 / adj_dex), and 12 without an excess (1.18.0)", {
  out <- overlap_adjacency_qc(oaq_std())
  p <- oaq_segments(out, "p1")
  # segments 8 and 9: no excess of signal over background (adj_dex 0 or negative) reads 12; segment 10: 20, capped
  expect_equal(p$adj, c(2, 1, 1, 1.5, 1.5, 1.5, 1.49, 12, 12, 12, 2, 2.49, 2.5, 1, 3))
  expect_equal(p$adj, pmin(12, ifelse(p$adj_dex > 0, 100 * p$adj_s2 / p$adj_dex, 12)))
  # a reference cell whose own scale is 80: its adjacency copies are 100 / 80 times its calls
  expect_equal(oaq_segments(out, "r01")$adj, 1.25 * c(2, 3, 1))
  # the other columns of the segment table are kept, in their order; adj and flag are added
  before <- oaq_segments(oaq_std())
  after <- oaq_segments(out)
  expect_identical(names(after), c(names(before), "adj", "flag"))
  expect_identical(after[, names(before)], before)
})

test_that("a segment is flagged when its call is min_excess above its depth and the adjacency is near the depth (1.18.0)", {
  out <- overlap_adjacency_qc(oaq_std())
  p <- oaq_segments(out, "p1")
  # flagged: segment 2 (the pattern), 4 (a call exactly 1.5 above the depth), 7 (adjacency 0.49 from the depth) and
  # 11 (no overlap copies). Not flagged: 3 (overlaps 5 copies, the call at the depth), 5 (a call 1.49 above), 6
  # (adjacency exactly 0.5 from the depth), 8-10 (adjacency 12), 12-14 (a call 1 above), 15 (a call below)
  expect_equal(which(p$flag), c(2L, 4L, 7L, 11L))
  expect_type(p$flag, "logical")
  expect_false(anyNA(p$flag))
  # the rule, written out
  expect_identical(p$flag, p$k - p$depth_cn >= 1.5 & abs(p$adj - p$depth_cn) < 0.5)
  expect_false(any(oaq_segments(out, sprintf("r%02d", 1:10))$flag))
  expect_equal(oaq_segments(out, "b1")$flag, c(FALSE, TRUE))
  # the flag of a segment needs both conditions
  f <- function(...) which(oaq_segments(overlap_adjacency_qc(oaq_std(), ...), "p1")$flag)
  expect_equal(f(min_excess = 2), c(2L, 7L, 11L))
  expect_equal(f(min_excess = 2.01), integer(0))
  expect_equal(f(min_excess = 1), c(2L, 4L, 5L, 7L, 11L, 14L))
  expect_equal(f(max_adjacency_diff = 0.6), c(2L, 4L, 6L, 7L, 11L))
  expect_equal(f(max_adjacency_diff = 0), integer(0))
  # min_excess = 0: every segment called at or above its depth whose adjacency is near the depth; a call below
  # the depth (segment 15) is never flagged
  expect_equal(f(min_excess = 0), c(1L, 2L, 3L, 4L, 5L, 7L, 11L, 14L))
  expect_equal(f(min_excess = 0, max_adjacency_diff = 2), c(1:7, 11:14))
  # a wide adjacency window takes in the segments whose adjacency reads the cap of 12 copies (10 from the depth)
  expect_equal(f(max_adjacency_diff = 10.5), c(2L, 4L, 6:11))
})

test_that("the flag reads the call of a segment, not its overlap copies (1.18.0)", {
  std <- oaq_std()
  ref <- overlap_adjacency_qc(std)
  with_segments <- function(x, fun) {
    S4Vectors::metadata(x)$block_model$segments <- fun(S4Vectors::metadata(x)$block_model$segments)
    x
  }
  # other overlap copies in every segment (none, 9 copies, the depth): the same flags, shares and adjacency
  # agreement; only overlap_agreement follows them
  for (v in list(NA_real_, 9, NULL)) {
    o <- overlap_adjacency_qc(with_segments(std, function(sg) { sg$ovl <- if (is.null(v)) sg$depth_cn else v; sg }))
    expect_identical(oaq_segments(o)$flag, oaq_segments(ref)$flag)
    expect_identical(oaq_segments(o)$adj, oaq_segments(ref)$adj)
    expect_identical(o$overlap_adjacency_share, ref$overlap_adjacency_share)
    expect_identical(o$qc_overlap_adjacency, ref$qc_overlap_adjacency)
    expect_identical(o$adjacency_agreement, ref$adjacency_agreement)
    expect_identical(o$adjacency_scale, ref$adjacency_scale)
  }
  none <- overlap_adjacency_qc(with_segments(std, function(sg) { sg$ovl <- NA_real_; sg }))
  expect_equal(none$overlap_agreement, c(rep(0, 18), NA))
  # every call at the rounding of its depth: no segment is flagged, although the overlaps of the segments that
  # were flagged still read 5 copies at a depth of 1
  flat <- overlap_adjacency_qc(with_segments(std, function(sg) { sg$k <- pmax(round(sg$depth_cn), 1); sg }))
  expect_equal(flat$adjacency_scale, rep(100, 19))
  expect_true(any(oaq_segments(flat)$ovl - oaq_segments(flat)$depth_cn >= 1.5, na.rm = TRUE))
  expect_false(any(oaq_segments(flat)$flag, na.rm = TRUE))
  expect_equal(flat$overlap_adjacency_share, c(rep(0, 15), NA, 0, 0, NA))
  expect_false(any(flat$qc_overlap_adjacency, na.rm = TRUE))
  # and a call raised above the depth is flagged although the overlap copies of the segment stay at the depth:
  # the one-copy segment of the reference cell r04 (40 of 200 bins) called 3. (The own scale of that cell moves
  # to 20000 / (100 + 60 + 40 / 3) = 115.4; the median of the ten stays 100.)
  up <- overlap_adjacency_qc(with_segments(std, function(sg) { sg$k[sg$cell == "r04" & sg$depth_cn == 1] <- 3; sg }))
  expect_equal(up$adjacency_scale, rep(100, 19))
  r <- oaq_segments(up, "r04")
  expect_equal(r$ovl, r$depth_cn)
  expect_equal(r$flag, c(FALSE, FALSE, TRUE))
  expect_equal(up$overlap_adjacency_share[4], 0.2)
  expect_true(up$qc_overlap_adjacency[4])
  expect_identical(up$qc_overlap_adjacency[-4], ref$qc_overlap_adjacency[-4])
})

test_that("the share of a cell is weighted by bins, and the cell is flagged above max_share (1.18.0)", {
  out <- overlap_adjacency_qc(oaq_std())
  # probe: 30 + 10 + 10 + 10 flagged bins of 290 (the segments 2, 4, 7 and 11), not 4 segments of 15
  expect_equal(out$overlap_adjacency_share,
               c(rep(0, 10), 60 / 290, rep(0.1, 4), NA, 0.05, 0.06, NA))
  # all cells: the flagged bins of the segment table over the fitted bins (l1 is not assessed: NA)
  sg <- oaq_segments(out)
  cell <- match(sg$cell, colnames(out))
  expect_equal(as.numeric(tapply(sg$n * sg$flag, cell, sum) / tapply(sg$n, cell, sum)), out$overlap_adjacency_share[1:18])
  # a share of exactly max_share (b1) is not flagged
  expect_equal(out$qc_overlap_adjacency, c(rep(FALSE, 10), TRUE, rep(TRUE, 4), NA, FALSE, TRUE, NA))
  expect_type(out$qc_overlap_adjacency, "logical")
  s <- function(...) overlap_adjacency_qc(oaq_std(), ...)
  expect_equal(s(min_excess = 2)$overlap_adjacency_share[11], 50 / 290)
  expect_equal(s(max_adjacency_diff = 0.6)$overlap_adjacency_share[11], 85 / 290)
  expect_equal(s(min_excess = 1)$overlap_adjacency_share[11], 85 / 290)
  expect_equal(s(min_excess = 0)$overlap_adjacency_share[c(11, 12)], c(205 / 290, 1))
  none <- s(max_adjacency_diff = 0)
  expect_equal(none$overlap_adjacency_share[c(1:15, 17:18)], rep(0, 17))
  expect_false(any(none$qc_overlap_adjacency, na.rm = TRUE))
  expect_equal(s(max_share = 0.3)$qc_overlap_adjacency[c(11, 12, 18)], c(FALSE, FALSE, FALSE))
  expect_equal(s(max_share = 0.06)$qc_overlap_adjacency[c(17, 18)], c(FALSE, FALSE))
  # max_share = 0: every cell with a flagged segment, and no cell without one
  expect_equal(s(max_share = 0)$qc_overlap_adjacency, c(rep(FALSE, 10), rep(TRUE, 5), NA, TRUE, TRUE, NA))
})

test_that("overlap_agreement and adjacency_agreement are the bin-weighted shares of segments within 0.5 of the call (1.18.0)", {
  out <- overlap_adjacency_qc(oaq_std())
  # probe: overlaps within 0.5 copies of the call in the segments 1, 10, 13, 14 and 15 (2.5 against 2 is not
  # within; 2.49 is; NA is not): 100 + 4 x 10 bins of 290. Adjacency in the segments 1, 3 and 12 (2.49 against 2
  # is within; 2.5 is not): 100 + 20 + 10 bins
  expect_equal(out$overlap_agreement, c(rep(1, 10), 140 / 290, rep(0.9, 4), 0.9, 0.95, 0.94, NA))
  # reference cells: the adjacency copies are k * 100 / (own scale). At 80 (2.5, 3.75, 1.25), 150 and 160 only
  # the one-copy segment (40 of 200 bins) is within 0.5 of its call
  expect_equal(out$adjacency_agreement, c(0.2, rep(1, 7), 0.2, 0.2, 130 / 290, rep(0.9, 4), 0.9, 0.95, 0.94, NA))
  # written out from the segment table
  sg <- oaq_segments(out)
  cell <- match(sg$cell, colnames(out))
  bins <- tapply(sg$n, cell, sum)
  expect_equal(as.numeric(tapply(sg$n * (is.finite(sg$ovl) & abs(sg$ovl - sg$k) < 0.5), cell, sum) / bins), out$overlap_agreement[1:18])
  expect_equal(as.numeric(tapply(sg$n * (abs(sg$adj - sg$k) < 0.5), cell, sum) / bins), out$adjacency_agreement[1:18])
  # they are descriptions: the cell below the fragment limit (l1) has both, and no threshold of the flag moves them
  other <- overlap_adjacency_qc(oaq_std(), min_excess = 0, max_adjacency_diff = 3, max_share = 0.5)
  expect_identical(other$overlap_agreement, out$overlap_agreement)
  expect_identical(other$adjacency_agreement, out$adjacency_agreement)
})

test_that("cells below min_fragments are not assessed: NA for the share, the flag and the flags of their segments (1.18.0)", {
  out <- overlap_adjacency_qc(oaq_std())
  # l1: 200,000 fragments, the same segments as the flagged S-phase cells
  expect_true(is.na(out$overlap_adjacency_share[16]))
  expect_true(is.na(out$qc_overlap_adjacency[16]))
  expect_true(all(is.na(oaq_segments(out, "l1")$flag)))
  expect_equal(oaq_segments(out, "l1")$adj, c(2, 1))
  expect_false(anyNA(oaq_segments(out, setdiff(colnames(out), "l1"))$flag))
  # with a lower limit the cell is assessed, and flagged
  low <- overlap_adjacency_qc(oaq_std(), min_fragments = 1e5)
  expect_equal(low$overlap_adjacency_share[16], 0.1)
  expect_true(low$qc_overlap_adjacency[16])
  expect_equal(oaq_segments(low, "l1")$flag, c(FALSE, TRUE))
  # a cell without fitted segments is never assessed
  zero <- overlap_adjacency_qc(oaq_std(), min_fragments = 0)
  expect_true(is.na(zero$qc_overlap_adjacency[19]))
  expect_true(is.na(zero$overlap_agreement[19]))
  # a cell without a fragment count is not assessed
  nf <- oaq_std(); nf$block_fragments[12] <- NA
  expect_true(is.na(overlap_adjacency_qc(nf)$qc_overlap_adjacency[12]))
})

test_that("the fragments come from colData block_fragments, else from the assay overlap_N with the bin rule of the fit (1.18.0)", {
  with_col <- overlap_adjacency_qc(oaq_std())
  from_assay <- overlap_adjacency_qc(oaq_std(frag_col = FALSE))
  cd <- function(x) as.data.frame(SummarizedExperiment::colData(x))[, OAQ_COLS]
  expect_identical(cd(from_assay), cd(with_col))
  # the bins of chrX are not counted: l1 has 200,000 fragments in the autosomal bins and 50,000 on chrX
  expect_true(is.na(overlap_adjacency_qc(oaq_std(frag_col = FALSE), min_fragments = 2.2e5)$qc_overlap_adjacency[16]))
  expect_true(overlap_adjacency_qc(oaq_std(frag_col = FALSE), min_fragments = 2e5)$qc_overlap_adjacency[16])
  # the column is read when it is there
  x <- oaq_std(); x$block_fragments[16] <- 4e5
  expect_true(overlap_adjacency_qc(x)$qc_overlap_adjacency[16])
  # colData overlap_fragments (ploidy_correction, overlap_hmm) is not read: neither beside block_fragments nor in
  # place of the recount
  y <- oaq_std(); y$overlap_fragments <- 4e5
  expect_identical(cd(overlap_adjacency_qc(y)), cd(with_col))
  z <- oaq_std(frag_col = FALSE); z$overlap_fragments <- c(rep(1e3, 15), 4e5, rep(1e3, 3))
  expect_identical(cd(overlap_adjacency_qc(z)), cd(with_col))

  # the recount leaves out the near-empty bins as the fit did (settings min_bin_fraction; 0.1 when the fit holds
  # none). l1 with 16 bins of 20,000 fragments and 4 bins of 1,000 (5% of its median bin): 320,000 fragments at
  # 0.1 and 324,000 at 0.01
  ne <- oaq_std(frag_col = FALSE)
  N <- SummarizedExperiment::assay(ne, "overlap_N")
  N[1:20, 16] <- rep(c(2e4, 1e3), c(16, 4))
  SummarizedExperiment::assay(ne, "overlap_N") <- N
  l1 <- function(obj, min_fragments) overlap_adjacency_qc(obj, min_fragments = min_fragments)$qc_overlap_adjacency[16]
  expect_null(S4Vectors::metadata(ne)$block_model$settings$min_bin_fraction)
  expect_true(l1(ne, 3.2e5))
  expect_true(is.na(l1(ne, 3.22e5)))
  tenth <- ne; S4Vectors::metadata(tenth)$block_model$settings$min_bin_fraction <- 0.1
  expect_true(l1(tenth, 3.2e5))
  expect_true(is.na(l1(tenth, 3.22e5)))
  hundredth <- ne; S4Vectors::metadata(hundredth)$block_model$settings$min_bin_fraction <- 0.01
  expect_true(l1(hundredth, 3.22e5))
  expect_true(l1(hundredth, 3.24e5))
  expect_true(is.na(l1(hundredth, 3.25e5)))
})

test_that("cells in S phase are assessed, and the flag can be a column name or one value per cell (1.18.0)", {
  std <- oaq_std()
  out <- overlap_adjacency_qc(std)
  expect_equal(out$qc_overlap_adjacency[12:15], rep(TRUE, 4))
  expect_equal(out$overlap_adjacency_share[12:15], rep(0.1, 4))
  cd <- function(x) as.data.frame(SummarizedExperiment::colData(x))[, OAQ_COLS]
  flag <- std$s_phase
  bare <- std; bare$s_phase <- NULL
  # one value per cell, or another column
  expect_identical(cd(overlap_adjacency_qc(bare, s_phase = flag)), cd(out))
  other <- bare; other$replicating <- flag
  expect_identical(cd(overlap_adjacency_qc(other, s_phase = "replicating")), cd(out))
  # NULL, or the default column absent: no cell is left out of the reference cells
  expect_identical(cd(overlap_adjacency_qc(std, s_phase = NULL)), cd(overlap_adjacency_qc(bare)))
  expect_equal(overlap_adjacency_qc(std, s_phase = NULL)$adjacency_scale[1], (100 + 10300 / 101) / 2)
  # NA in the flag is "not in S phase"
  na <- std; na$s_phase[12:15] <- NA
  expect_identical(cd(overlap_adjacency_qc(na)), cd(overlap_adjacency_qc(bare)))
  expect_error(overlap_adjacency_qc(std, s_phase = "nope"), "not a colData column")
  expect_error(overlap_adjacency_qc(std, s_phase = c(TRUE, FALSE)), "one value per cell")
})

# 27 cells in three samples: A (10 reference cells, scale 100), B (10 reference cells, scale 200), C (3 reference
# cells, scale 50), and one probe per sample plus one without a sample (status ambiguous). The probes hold a
# segment that is flagged at the scale 200 (adjacency 1 copy) and not at 100 (0.5 copies) or 50 (0.25 copies).
OAQ_MB <- c(190, rep(200, 8), 230)
oaq_grouped <- function() {
  segs <- c(stats::setNames(lapply(OAQ_M, oaq_ref), sprintf("a%02d", 1:10)),
            stats::setNames(lapply(OAQ_MB, oaq_ref), sprintf("b%02d", 1:10)),
            stats::setNames(lapply(rep(50, 3), oaq_ref), paste0("c", 1:3)),
            stats::setNames(rep(list(oaq_small(10, 200)), 4), c("pA", "pB", "pC", "pN")))
  sce <- oaq_direct(segs, status = c(rep("ok", 23), rep("ambiguous", 4)))
  sce$sample <- c(rep("A", 10), rep("B", 10), rep("C", 3), "A", "B", "C", NA)
  sce
}

test_that("group gives one scale per group, and a group with too few reference cells a warning and NA (1.18.0)", {
  sce <- oaq_grouped()
  expect_warning(out <- overlap_adjacency_qc(sce, group = "sample"), "group C has 3 reference cell\\(s\\); no adjacency scale")
  expect_equal(out$adjacency_scale, c(rep(100, 10), rep(200, 10), rep(NA, 3), 100, 200, NA, NA))
  md <- S4Vectors::metadata(out)$overlap_adjacency_qc
  expect_equal(md$scale, data.frame(group = c("A", "B", "C"), cells = c(10L, 10L, 3L), adjacency_scale = c(100, 200, NA),
                                    robust_cv = c(stats::mad(OAQ_M) / 100, 0, NA), stringsAsFactors = FALSE))
  expect_equal(md$settings$group, "sample")
  # the probes: not flagged at the scale of A, flagged at the scale of B, not assessed in C and without a group
  expect_equal(out$overlap_adjacency_share[24:27], c(0, 0.1, NA, NA))
  expect_equal(out$qc_overlap_adjacency[24:27], c(FALSE, TRUE, NA, NA))
  expect_equal(oaq_segments(out, "pA")$adj, c(1, 0.5))
  expect_equal(oaq_segments(out, "pB")$adj, c(2, 1))
  expect_true(all(is.na(oaq_segments(out, c("pC", "pN", "c1"))$adj)))
  expect_true(all(is.na(oaq_segments(out, c("pC", "pN", "c1"))$flag)))
  expect_true(all(is.na(out$qc_overlap_adjacency[21:23])))
  # the overlap agreement needs no scale; the adjacency agreement does
  expect_equal(out$overlap_agreement[24:27], rep(0.9, 4))
  expect_equal(out$adjacency_agreement[24:27], c(0, 0.9, NA, NA))
  # a factor gives the same
  fac <- sce; fac$sample <- factor(fac$sample)
  expect_warning(of <- overlap_adjacency_qc(fac, group = "sample"), "group C")
  expect_identical(as.data.frame(SummarizedExperiment::colData(of))[, OAQ_COLS],
                   as.data.frame(SummarizedExperiment::colData(out))[, OAQ_COLS])

  # min_cells is the limit: with 3, group C gets its scale (the probe of C is assessed and not flagged)
  expect_no_warning(o3 <- overlap_adjacency_qc(sce, group = "sample", min_cells = 3))
  expect_equal(o3$adjacency_scale[c(21:23, 26)], rep(50, 4))
  expect_equal(o3$qc_overlap_adjacency[24:27], c(FALSE, TRUE, FALSE, NA))
  expect_equal(S4Vectors::metadata(o3)$overlap_adjacency_qc$settings$min_cells, 3)
  # with 11 no group has enough reference cells: one warning per group, nothing assessed
  w <- testthat::capture_warnings(o11 <- overlap_adjacency_qc(sce, group = "sample", min_cells = 11))
  expect_length(w, 3)
  expect_true(all(is.na(o11$qc_overlap_adjacency)))
  expect_true(all(is.na(o11$adjacency_agreement)))

  # without group all cells share one scale: the median of the 23 reference cells, 150. At that scale the segment
  # of the probes reads 0.75 copies by adjacency and is flagged in all four
  pooled <- overlap_adjacency_qc(sce)
  expect_equal(pooled$adjacency_scale, rep(150, 27))
  expect_equal(pooled$qc_overlap_adjacency[24:27], rep(TRUE, 4))
  expect_true(is.na(S4Vectors::metadata(pooled)$overlap_adjacency_qc$settings$group))
  expect_error(overlap_adjacency_qc(sce, group = "nope"), "group must be NULL or the name of one colData column")

  # the column is looked up by its name as it is
  odd <- sce; odd[["my-sample"]] <- odd$sample
  expect_warning(oo <- overlap_adjacency_qc(odd, group = "my-sample"), "group C has 3 reference cell")
  expect_identical(as.data.frame(SummarizedExperiment::colData(oo))[, OAQ_COLS],
                   as.data.frame(SummarizedExperiment::colData(out))[, OAQ_COLS])
  expect_equal(S4Vectors::metadata(oo)$overlap_adjacency_qc$settings$group, "my-sample")
})

test_that("a group column that is NA for every cell gives a warning, no assessed cell and an empty scale table (1.18.0)", {
  sce <- oaq_grouped()
  sce$sample <- NA_character_
  w <- testthat::capture_warnings(out <- overlap_adjacency_qc(sce, group = "sample"))
  expect_length(w, 1)
  expect_match(w, "every cell has NA in group \"sample\"; no cell is assessed")
  md <- S4Vectors::metadata(out)$overlap_adjacency_qc
  expect_identical(md$scale, data.frame(group = character(0), cells = integer(0), adjacency_scale = numeric(0),
                                        robust_cv = numeric(0), stringsAsFactors = FALSE))
  expect_equal(md$settings$group, "sample")
  expect_true(all(is.na(out$adjacency_scale)))
  expect_true(all(is.na(out$overlap_adjacency_share)))
  expect_true(all(is.na(out$qc_overlap_adjacency)))
  expect_type(out$qc_overlap_adjacency, "logical")
  expect_true(all(is.na(out$adjacency_agreement)))
  expect_true(all(is.na(oaq_segments(out)$adj)))
  expect_true(all(is.na(oaq_segments(out)$flag)))
  # the overlap agreement needs no scale
  expect_equal(out$overlap_agreement, c(rep(1, 23), rep(0.9, 4)))
  # a logical column of NA is the same
  lg <- sce; lg$sample <- NA
  expect_warning(ol <- overlap_adjacency_qc(lg, group = "sample"), "every cell has NA in group")
  expect_equal(nrow(S4Vectors::metadata(ol)$overlap_adjacency_qc$scale), 0L)
})

test_that("the settings and the scale table are recorded, and nothing else of the object is changed (1.18.0)", {
  std <- oaq_std()
  S4Vectors::metadata(std)$other <- "kept"
  out <- overlap_adjacency_qc(std, min_fragments = 2.5e5, min_excess = 2, max_adjacency_diff = 0.4, max_share = 0.1)
  md <- S4Vectors::metadata(out)
  expect_named(md$overlap_adjacency_qc, c("scale", "settings"))
  expect_equal(md$overlap_adjacency_qc$settings,
               list(group = NA_character_, min_fragments = 2.5e5, min_excess = 2, max_adjacency_diff = 0.4,
                    max_share = 0.1, min_cells = 10L))
  expect_named(md$overlap_adjacency_qc$scale, c("group", "cells", "adjacency_scale", "robust_cv"))
  expect_equal(md$other, "kept")
  expect_equal(md$block_model$settings, list(depth_sd = 0.25))
  # colData: the five columns are added, the others are unchanged
  before <- as.data.frame(SummarizedExperiment::colData(std))
  after <- as.data.frame(SummarizedExperiment::colData(out))
  expect_identical(setdiff(names(after), names(before)), OAQ_COLS)
  expect_identical(after[, names(before)], before)
  expect_identical(SummarizedExperiment::assay(out, "overlap_N"), SummarizedExperiment::assay(std, "overlap_N"))
  # a second run with the same settings gives the same object; other settings replace the columns
  again <- overlap_adjacency_qc(out, min_fragments = 2.5e5, min_excess = 2, max_adjacency_diff = 0.4, max_share = 0.1)
  expect_identical(SummarizedExperiment::colData(again), SummarizedExperiment::colData(out))
  expect_identical(S4Vectors::metadata(again), S4Vectors::metadata(out))
  def <- overlap_adjacency_qc(out)
  expect_identical(as.data.frame(SummarizedExperiment::colData(def)),
                   as.data.frame(SummarizedExperiment::colData(overlap_adjacency_qc(std))))
  expect_identical(names(oaq_segments(def)), names(oaq_segments(out)))
})

test_that("overlap_adjacency_qc checks the segment table, the adjacency counts, the thresholds and the group (1.18.0)", {
  std <- oaq_std()
  # an object on which cell_block_model has not run, or with a segment table without the adjacency sums
  bare <- std; S4Vectors::metadata(bare)$block_model <- NULL
  expect_error(overlap_adjacency_qc(bare), "needs the segment table of cell_block_model")
  nosg <- std; S4Vectors::metadata(nosg)$block_model$segments <- NULL
  expect_error(overlap_adjacency_qc(nosg), "needs the segment table of cell_block_model")
  part <- std; S4Vectors::metadata(part)$block_model$segments$adj_dex <- NULL
  expect_error(overlap_adjacency_qc(part), "needs the segment table of cell_block_model")
  # a fit without adjacency assays: the sums are NA in every segment
  noadj <- std
  S4Vectors::metadata(noadj)$block_model$segments$adj_s2 <- NA_real_
  S4Vectors::metadata(noadj)$block_model$segments$adj_dex <- NA_real_
  expect_error(overlap_adjacency_qc(noadj), "no adjacency counts")
  # the thresholds: one number >= 0 each (0 itself is allowed)
  for (arg in c("min_excess", "max_adjacency_diff", "max_share", "min_fragments")) {
    for (bad in list(-0.1, NA_real_, c(1, 2), "1", Inf, NULL)) {
      expect_error(do.call(overlap_adjacency_qc, c(list(std), stats::setNames(list(bad), arg))),
                   paste0(arg, " must be one number >= 0"))
    }
    expect_no_error(do.call(overlap_adjacency_qc, c(list(std), stats::setNames(list(0), arg))))
  }
  expect_error(overlap_adjacency_qc(std, group = "nope"), "group must be NULL or the name of one colData column")
})

test_that("a subset of the object is assessed on its own cells; the segments of dropped cells are ignored (1.18.0)", {
  std <- oaq_std()
  # five reference cells (scales 80, 96, 98, 150, 160: median 98), the probe and one S-phase cell, in another order
  keep <- c("p1", "r10", "r09", "s1", "r03", "r02", "r01")
  sub <- std[, keep]
  expect_warning(overlap_adjacency_qc(sub), "group all has 5 reference cell")
  out <- overlap_adjacency_qc(sub, min_cells = 5)
  expect_equal(out$adjacency_scale, rep(98, 7))
  expect_equal(S4Vectors::metadata(out)$overlap_adjacency_qc$scale$cells, 5L)
  # the segment table holds the kept cells only, and the values follow the cells, not their positions
  expect_setequal(unique(oaq_segments(out)$cell), keep)
  expect_equal(oaq_segments(out, "p1")$adj,
               pmin(12, c(1.96, 0.98, 0.98, 1.47, 1.47, 1.47, 1.4602, 12, 12, 19.6, 1.96, 2.4402, 2.45, 0.98, 2.94)))
  # at the scale 98 the adjacency of segment 6 (1.47 copies) is within 0.5 of its depth as well: the segments 2,
  # 4, 6, 7 and 11, 30 + 10 + 25 + 10 + 10 bins of 290
  expect_equal(which(oaq_segments(out, "p1")$flag), c(2L, 4L, 6L, 7L, 11L))
  expect_equal(out$overlap_adjacency_share, c(85 / 290, 0, 0, 0.1, 0, 0, 0))
  expect_equal(out$qc_overlap_adjacency, c(TRUE, FALSE, FALSE, TRUE, FALSE, FALSE, FALSE))
  # a subset after the QC can be assessed again
  full <- overlap_adjacency_qc(std)
  again <- overlap_adjacency_qc(full[, keep], min_cells = 5)
  expect_identical(SummarizedExperiment::colData(again), SummarizedExperiment::colData(out))
  expect_identical(oaq_segments(again), oaq_segments(out))
  # a subset without any fitted cell: a warning, nothing assessed
  expect_warning(none <- overlap_adjacency_qc(std[, "n1"]), "0 reference cell")
  expect_true(is.na(none$qc_overlap_adjacency))
  expect_equal(nrow(oaq_segments(none)), 0L)
})

# ---- (ii) cells drawn from the block model, through cell_block_model ------------------------------------------

# 4 autosomes x 300 bins of 500 kb. Cell i has 2 copies, a gain to 3 (150 bins on chromosome 2, the start moves
# with i) and a loss to 1 (loss, default bins 901-1000); every fifth cell has 4 copies and 200 bins at 2.
# N ~ Poisson(60 k); E = (60 k)^2 / 100; foreign DNA f = (phi + P h / (1 - h)) q, with P the mean copy number of
# the cell and q the average depth profile of the cells; C ~ Poisson(g E [1 - (1 - A) k / (k + f)^2]).
# segmented = reads = 1.7 k with 1% jitter per depth segment: a segment ends where the copy number changes, at a
# chromosome end and every `breaks` bins (the noise segments of real cells; NULL = none).
# Adjacency: D_bg = 26 and D_sig = mu_adj N (N - 1) / L / k + 3 in every bin, so that the excess
# D_sig - 3/26 D_bg is mu_adj N (N - 1) / L / k: every segment reads its true copies at the scale mu_adj.
# bad: cells whose overlaps in the one-copy region are drawn at the rate of bad_rate copies, while their depth and
# their adjacency stay at one copy.
oaq_model_sce <- function(nc = 14, A = 0.04, phi = 0.1, h = 0.02, g = 0.97, mu_adj = 200, bad = integer(0), bad_rate = 5L,
                          seed = 1, adjacency = TRUE, breaks = 100L, loss = 901:1000) {
  chr <- rep(as.character(1:4), each = 300); L <- 500000
  prof <- lapply(seq_len(nc), function(i) {
    k <- rep(2L, 1200); a <- 301 + 10 * (i %% 7); k[a:(a + 149)] <- 3L; k[loss] <- 1L
    if (i %% 5 == 0) { k <- rep(4L, 1200); k[1:200] <- 2L }
    k
  })
  q <- rowMeans(vapply(prof, function(k) k / mean(k), numeric(1200))); q <- q / mean(q)
  piece <- if (is.null(breaks)) rep(1L, 1200) else (seq_len(1200) - 1L) %/% breaks
  one <- function(i) {
    k <- prof[[i]]
    N <- stats::rpois(1200, 60 * k); E <- (60 * k)^2 / 100; f <- (phi + mean(k) * h / (1 - h)) * q
    kc <- k; if (i %in% bad) kc[k == 1L] <- bad_rate
    C <- stats::rpois(1200, g * E * (1 - (1 - A) * kc / (kc + f)^2))
    run <- cumsum(c(TRUE, diff(k) != 0 | diff(piece) != 0 | chr[-1] != chr[-1200]))
    seg <- 1.7 * k * (1 + stats::rnorm(max(run), 0, 0.01))[run]
    list(N = N, C = C, E = E, seg = seg, k = k, Dsig = mu_adj * N * (N - 1) / L / k + 3)
  }
  cells <- withr::with_seed(seed, lapply(seq_len(nc), one))                # the caller's random numbers are not touched
  mk <- function(what) vapply(cells, function(x) as.numeric(x[[what]]), numeric(1200))
  M <- list(overlap_N = mk("N"), overlap_C = mk("C"), overlap_E_panel = mk("E"), segmented = mk("seg"), reads = mk("seg"))
  if (adjacency) M <- c(M, list(overlap_D_sig = mk("Dsig"), overlap_D_bg = matrix(26, 1200, nc)))
  sce <- SingleCellExperiment::SingleCellExperiment(assays = M)
  SummarizedExperiment::rowData(sce)$chr <- chr
  SummarizedExperiment::rowData(sce)$start <- rep(seq(1, by = L, length.out = 300), 4)
  SummarizedExperiment::rowData(sce)$end <- SummarizedExperiment::rowData(sce)$start + L - 1
  SummarizedExperiment::rowData(sce)$overlap_bin_set <- TRUE
  colnames(sce) <- paste0("cell", seq_len(nc))
  sce$contam_hop <- h
  S4Vectors::metadata(sce)$truth <- mk("k")
  sce
}
# the synthetic cells have 140,000 to 265,000 fragments: the limits of the package defaults are lowered. With
# deep_fragments = 10,000 every cell is a deep cell: its depth SD is depth_sd_deep (default 0.15), not depth_sd
oaq_fit <- function(sce, ...) {
  suppressMessages(cell_block_model(sce, g = 0.97, A = 0.04, min_fragments = 1e4, deep_fragments = 1e4, n_cpu = 1, ...))
}
# the object of the tests below, fitted once: 14 cells, cell 3 with inflated overlaps in its one-copy region; the
# ambient amount is fitted (pass 1 of cell_block_model), A is given
oaq_cache <- new.env()
oaq_e2e <- function() {
  if (is.null(oaq_cache$fit)) oaq_cache$fit <- oaq_fit(oaq_model_sce(bad = 3))
  oaq_cache$fit
}

test_that("a cell whose overlaps are inflated in a one-copy region is flagged, clean cells are not (1.18.0)", {
  fit <- oaq_e2e()
  truth <- S4Vectors::metadata(fit)$truth
  copy <- SummarizedExperiment::assay(fit, "copy_A")
  # the block model calls the clean cells right and the inflated region of cell 3 two copies above its depth (a
  # call can leave the rounding of the depth by at most 2)
  expect_true(all(copy[, -3] == truth[, -3]))
  expect_true(all(copy[-(901:1000), 3] == truth[-(901:1000), 3]))
  expect_true(all(copy[901:1000, 3] == 3))
  out <- overlap_adjacency_qc(fit, min_fragments = 1e4)
  expect_equal(out$qc_overlap_adjacency, seq_len(14) == 3)
  expect_equal(out$overlap_adjacency_share, ifelse(seq_len(14) == 3, 100 / 1200, 0))
  # the scale is the planted one, in every cell
  expect_equal(out$adjacency_scale, rep(200, 14))
  sc <- S4Vectors::metadata(out)$overlap_adjacency_qc$scale
  expect_equal(sc$cells, sum(fit$A_status == "ok"))
  expect_gte(sc$cells, 10)
  expect_lt(sc$robust_cv, 1e-8)
  # segments: the adjacency reads the true copies everywhere, also in the inflated region
  sg <- oaq_segments(out)
  expect_equal(sg$adj, round(sg$depth_cn))
  fl <- sg[sg$flag, ]
  expect_equal(nrow(fl), 1L)
  expect_equal(fl$cell, "cell3")
  expect_equal(c(fl$row_first, fl$row_last, fl$n), c(901, 1000, 100))
  # the three readings of that segment: depth 1 copy, adjacency 1 copy, overlaps more than 4 copies; called 3
  expect_equal(fl$k, 3)
  expect_lt(abs(fl$depth_cn - 1), 0.1)
  expect_equal(fl$adj, 1)
  expect_gt(fl$ovl, 4)
  expect_gte(fl$k - fl$depth_cn, 1.5)
  # no other segment comes near the rule: the calls of the clean segments are the rounding of their depth, and
  # their overlap copies read within half a copy of it
  expect_lt(max(abs(sg$k - sg$depth_cn)[!sg$flag]), 0.2)
  expect_lt(max(abs(sg$ovl - sg$depth_cn)[!sg$flag]), 0.5)
  # agreement: the adjacency agrees with every call but the one of the inflated region
  expect_equal(out$adjacency_agreement, ifelse(seq_len(14) == 3, 1100 / 1200, 1))
  expect_true(all(out$overlap_agreement[-3] > 0.95))
  expect_lte(out$overlap_agreement[3], 1100 / 1200 + 1e-12)
})

test_that("a cell whose call stays within a copy of its depth is not flagged, although its overlaps read 3 copies more (1.18.0)", {
  # the same cells with a depth SD of 0.02: the depth holds the call of the inflated region of cell 3 at 2 (one
  # copy above its depth), while its overlap copies read more than 4. The rule reads the call, not the overlap
  # copies: no flag at the default min_excess of 1.5. (A and the ambient amount are given: no pass 1. The cells
  # are deep cells, so the depth SD is given as depth_sd_deep; NULL = depth_sd for every cell.)
  fit <- oaq_fit(oaq_model_sce(bad = 3), phi_b = 0.1, depth_sd = 0.02, depth_sd_deep = NULL)
  expect_equal(S4Vectors::metadata(fit)$block_model$settings$depth_sd_deep, 0.02)
  out <- overlap_adjacency_qc(fit, min_fragments = 1e4)
  sg <- oaq_segments(out)
  r <- sg[sg$cell == "cell3" & sg$row_first == 901, ]
  expect_equal(nrow(r), 1L)
  expect_equal(r$k, 2)
  expect_lt(abs(r$depth_cn - 1), 0.1)
  expect_gt(r$ovl - r$depth_cn, 3)
  expect_equal(r$adj, 1)
  expect_false(r$flag)
  expect_false(any(sg$flag))
  expect_equal(out$overlap_adjacency_share, rep(0, 14))
  expect_false(any(out$qc_overlap_adjacency))
  # the overlap agreement of the cell still shows the segment
  expect_equal(out$overlap_agreement[3], 1100 / 1200)
  # with min_excess below the excess of that call (about 0.98 copies) the segment and the cell are flagged
  low <- overlap_adjacency_qc(fit, min_fragments = 1e4, min_excess = 0.9)
  expect_equal(low$qc_overlap_adjacency, seq_len(14) == 3)
  expect_equal(low$overlap_adjacency_share, ifelse(seq_len(14) == 3, 100 / 1200, 0))
  expect_equal(which(oaq_segments(low)$flag), which(sg$cell == "cell3" & sg$row_first == 901))
})

test_that("overlap_adjacency_qc changes no call (1.18.0)", {
  fit <- oaq_e2e()
  out <- overlap_adjacency_qc(fit, min_fragments = 1e4)
  expect_identical(SummarizedExperiment::assay(out, "copy_A"), SummarizedExperiment::assay(fit, "copy_A"))
  expect_identical(out$scale_ploidy, fit$scale_ploidy)
  expect_identical(out$scale_rpcn, fit$scale_rpcn)
  expect_identical(out$A_status, fit$A_status)
  expect_identical(SummarizedExperiment::assays(out), SummarizedExperiment::assays(fit))
  before <- as.data.frame(SummarizedExperiment::colData(fit))
  after <- as.data.frame(SummarizedExperiment::colData(out))
  expect_true(all(c("scale_ploidy", "scale_rpcn", "scale_k", "A_status", "qc_low_depth") %in% names(before)))
  expect_identical(after[, names(before)], before)
  expect_identical(setdiff(names(after), names(before)), OAQ_COLS)
  # metadata: only the segment table (two columns more) and the record of the QC
  mb <- S4Vectors::metadata(fit); ma <- S4Vectors::metadata(out)
  expect_identical(setdiff(names(ma), names(mb)), "overlap_adjacency_qc")
  expect_identical(ma$block_model[setdiff(names(ma$block_model), "segments")],
                   mb$block_model[setdiff(names(mb$block_model), "segments")])
  expect_identical(ma$block_model$segments[, names(mb$block_model$segments)], mb$block_model$segments)
  expect_identical(setdiff(names(ma$block_model$segments), names(mb$block_model$segments)), c("adj", "flag"))
})

test_that("with the default fragment limit the small synthetic cells are not assessed (1.18.0)", {
  fit <- oaq_e2e()
  expect_warning(out <- overlap_adjacency_qc(fit), "group all has 0 reference cell\\(s\\); no adjacency scale, cells not assessed")
  expect_true(all(is.na(out$adjacency_scale)))
  expect_true(all(is.na(out$overlap_adjacency_share)))
  expect_true(all(is.na(out$qc_overlap_adjacency)))
  expect_true(all(is.na(out$adjacency_agreement)))
  expect_true(all(is.finite(out$overlap_agreement)))
  expect_true(all(is.na(oaq_segments(out)$adj)))
  expect_true(all(is.na(oaq_segments(out)$flag)))
  # the flag stays a logical column, so that qc_overall reads it: every cell is marked, none is flagged
  expect_type(out$qc_overlap_adjacency, "logical")
  qo <- qc_overall(out)
  expect_true(all(grepl("overlap_adjacency_not_assessed$", qo$qc_overall_flags)))
  expect_false(any(grepl("(^|;)overlap_adjacency(;|$)", qo$qc_overall_flags)))
})

test_that("block_fragments of a fitted object is the count of the fit, and the recount gives the same cells (1.18.0)", {
  fit <- oaq_e2e()
  expect_true(all(fit$block_fragments > 1.4e5 & fit$block_fragments < 2.7e5))
  N <- SummarizedExperiment::assay(fit, "overlap_N")
  expect_equal(fit$block_fragments, unname(colSums(N)))
  # the limit is the median of the 14 counts: the seven cells at or above it are assessed, with the column and
  # without it (the recount)
  cd <- function(x) as.data.frame(SummarizedExperiment::colData(x))[, OAQ_COLS]
  lim <- stats::median(fit$block_fragments)
  a <- overlap_adjacency_qc(fit, min_fragments = lim, min_cells = 5)
  expect_equal(!is.na(a$qc_overlap_adjacency), fit$block_fragments >= lim)
  expect_equal(sum(!is.na(a$qc_overlap_adjacency)), 7L)
  expect_equal(S4Vectors::metadata(a)$overlap_adjacency_qc$scale$cells, 7L)
  bare <- fit; bare$block_fragments <- NULL
  expect_identical(cd(overlap_adjacency_qc(bare, min_fragments = lim, min_cells = 5)), cd(a))
})

test_that("a subset of a fitted object gives the values of the full object for its cells (1.18.0)", {
  fit <- oaq_e2e()
  full <- overlap_adjacency_qc(fit, min_fragments = 1e4)
  idx <- c(14:8, 3, 1)
  # nine cells: fewer than the default min_cells
  expect_warning(overlap_adjacency_qc(fit[, idx], min_fragments = 1e4), "reference cell")
  sub <- overlap_adjacency_qc(fit[, idx], min_fragments = 1e4, min_cells = 5)
  for (v in OAQ_COLS) expect_equal(sub[[v]], full[[v]][idx])
  expect_equal(which(sub$qc_overlap_adjacency), 8L)
  expect_setequal(unique(oaq_segments(sub)$cell), colnames(fit)[idx])
  # without the inflated cell no cell is flagged
  clean <- overlap_adjacency_qc(fit[, -3], min_fragments = 1e4)
  expect_false(any(clean$qc_overlap_adjacency))
  expect_false("cell3" %in% oaq_segments(clean)$cell)
})

test_that("S-phase cells of a fitted object are assessed and are not reference cells (1.18.0)", {
  fit <- oaq_e2e()
  n_ok <- sum(fit$A_status == "ok")
  fit$s_phase <- seq_len(14) %in% c(1, 2, 3)
  out <- overlap_adjacency_qc(fit, min_fragments = 1e4)
  expect_equal(S4Vectors::metadata(out)$overlap_adjacency_qc$scale$cells, n_ok - sum(fit$A_status[1:3] == "ok"))
  expect_equal(out$qc_overlap_adjacency, seq_len(14) == 3)
  expect_false(anyNA(out$overlap_adjacency_share))
})

test_that("rerunning cell_block_model removes the five QC columns and the record of the QC (1.18.0)", {
  out <- overlap_adjacency_qc(oaq_e2e(), min_fragments = 1e4)
  expect_true(all(OAQ_COLS %in% names(SummarizedExperiment::colData(out))))
  expect_identical(BLOCK_QC_COLUMNS, OAQ_COLS)
  # five cells, the ambient amount given as well (no pass 1)
  re <- oaq_fit(out[, 1:5], phi_b = 0.1)
  expect_false(any(OAQ_COLS %in% names(SummarizedExperiment::colData(re))))
  expect_null(S4Vectors::metadata(re)$overlap_adjacency_qc)
  expect_false(any(c("adj", "flag") %in% names(oaq_segments(re))))
  expect_setequal(unique(oaq_segments(re)$cell), paste0("cell", 1:5))
  # the QC runs again on the new fit
  again <- overlap_adjacency_qc(re, min_fragments = 1e4, min_cells = 3)
  expect_equal(again$qc_overlap_adjacency, seq_len(5) == 3)
})

test_that("after ploidy_correction the QC reads block_fragments, feeds qc_overall and is removed by method excess (1.18.0)", {
  pc <- suppressMessages(ploidy_correction(oaq_model_sce(bad = 3), g = 0.97, min_fragments = 1e4, n_cpu = 1,
                                           block_args = list(A = 0.04, phi_b = 0.1, deep_fragments = 1e4)))
  # two fragment counts: block_fragments of the fit and overlap_fragments of ploidy_correction (here the same)
  expect_true(all(pc$block_fragments > 1e5))
  expect_equal(pc$overlap_fragments, pc$block_fragments)
  out <- overlap_adjacency_qc(pc, min_fragments = 1e4)
  expect_equal(out$qc_overlap_adjacency, seq_len(14) == 3)
  expect_identical(out$corr.ploidy, pc$corr.ploidy)
  expect_identical(out$ploidy_source, pc$ploidy_source)
  # the fragments of the cells are those of block_fragments; overlap_fragments (which a later overlap_hmm run
  # overwrites) is not read
  few <- pc; few$block_fragments[3] <- 5e3
  expect_true(is.na(overlap_adjacency_qc(few, min_fragments = 1e4)$qc_overlap_adjacency[3]))
  other <- pc; other$overlap_fragments[3] <- 5e3
  expect_identical(overlap_adjacency_qc(other, min_fragments = 1e4)$qc_overlap_adjacency, out$qc_overlap_adjacency)
  # qc_overall: the flagged cell warns
  qo <- qc_overall(out)
  expect_equal(grepl("overlap_adjacency", qo$qc_overall_flags), seq_len(14) == 3)
  expect_equal(qo$qc_overall[3], "warn")
  expect_true(grepl("^overlap_adjacency;", qo$qc_overall_flags[3]))
  expect_true(all(qo$qc_overall[-3] == "pass"))
  # and the cell that was not assessed is marked, not flagged
  qf <- qc_overall(overlap_adjacency_qc(few, min_fragments = 1e4))
  expect_equal(grepl("overlap_adjacency_not_assessed$", qf$qc_overall_flags), seq_len(14) == 3)
  expect_false(any(grepl("(^|;)overlap_adjacency(;|$)", qf$qc_overall_flags)))
  expect_equal(qf$qc_overall[3], "pass")
  # the estimate of 1.17.0 on the same object: the columns and the segment table do not describe it, and are
  # removed with everything else that only the fit of the block model wrote
  block_cols <- c(OAQ_COLS, "block_fragments", "block_id", "block_A", "block_phi", "qc_low_depth")
  expect_true(all(block_cols %in% names(SummarizedExperiment::colData(out))))
  ex <- suppressMessages(ploidy_correction(out[, 1:5], method = "excess", g = 0.97, min_fragments = 1e4, n_cpu = 1))
  expect_false(any(block_cols %in% names(SummarizedExperiment::colData(ex))))
  expect_null(S4Vectors::metadata(ex)$overlap_adjacency_qc)
  expect_null(S4Vectors::metadata(ex)$block_model)
  expect_equal(S4Vectors::metadata(ex)$ploidy_model, "cell")
  expect_error(overlap_adjacency_qc(ex, min_fragments = 1e4), "needs the segment table of cell_block_model")
  # cell_excess_A itself removes them too
  ce <- suppressMessages(cell_excess_A(out[, 1:5], g = 0.97, min_fragments = 1e4, n_cpu = 1))
  expect_false(any(block_cols %in% names(SummarizedExperiment::colData(ce))))
  expect_false(any(c("block_model", "overlap_adjacency_qc", "ploidy_model") %in% names(S4Vectors::metadata(ce))))
  expect_error(overlap_adjacency_qc(ce, min_fragments = 1e4), "needs the segment table of cell_block_model")
})

test_that("an object that holds several fits of the block model (cbind) is refused until it is fitted again (1.18.0)", {
  fit <- oaq_e2e()
  # (base cbind finds the method only once the packages are attached)
  two <- SummarizedExperiment::cbind(fit[, 1:7], fit[, 8:14])
  expect_equal(sum(names(S4Vectors::metadata(two)) == "block_model"), 2L)
  expect_error(overlap_adjacency_qc(two, min_fragments = 1e4),
               "^overlap_adjacency_qc: the object holds 2 block-model fits \\(objects combined with cbind\\(\\)\\)")
  # the QC on each object before combining: the columns come along; the combined object is still refused
  q1 <- overlap_adjacency_qc(fit[, 1:7], min_fragments = 1e4, min_cells = 5)
  q2 <- overlap_adjacency_qc(fit[, 8:14], min_fragments = 1e4, min_cells = 5)
  both <- SummarizedExperiment::cbind(q1, q2)
  expect_equal(both$qc_overlap_adjacency, seq_len(14) == 3)
  expect_equal(both$adjacency_scale, rep(200, 14))
  expect_equal(sum(names(S4Vectors::metadata(both)) == "block_model"), 2L)
  expect_equal(sum(names(S4Vectors::metadata(both)) == "overlap_adjacency_qc"), 2L)
  expect_error(overlap_adjacency_qc(both, min_fragments = 1e4), "holds 2 block-model fits")
  # a new fit of the combined object replaces every earlier fit and every record of the QC, and removes the
  # columns of the QC
  re <- oaq_fit(both, phi_b = 0.1)
  expect_equal(sum(names(S4Vectors::metadata(re)) == "block_model"), 1L)
  expect_false("overlap_adjacency_qc" %in% names(S4Vectors::metadata(re)))
  expect_false(any(OAQ_COLS %in% names(SummarizedExperiment::colData(re))))
  expect_setequal(unique(oaq_segments(re)$cell), colnames(fit))
  out <- overlap_adjacency_qc(re, min_fragments = 1e4)
  expect_equal(out$qc_overlap_adjacency, seq_len(14) == 3)
  # the hand-made objects: two fits side by side
  a <- oaq_std(); b <- oaq_std(); colnames(b) <- paste0("x", colnames(b))
  expect_error(overlap_adjacency_qc(SummarizedExperiment::cbind(a, b)), "holds 2 block-model fits")
})

test_that("objects without a fit of the block model or without adjacency counts are errors (1.18.0)", {
  expect_error(overlap_adjacency_qc(oaq_model_sce(nc = 4)), "needs the segment table of cell_block_model")
  # fitted without the assays overlap_D_sig and overlap_D_bg
  fit <- oaq_fit(oaq_model_sce(nc = 4, adjacency = FALSE), phi_b = 0.1)
  expect_true(all(is.na(oaq_segments(fit)$adj_s2)))
  expect_error(overlap_adjacency_qc(fit, min_fragments = 1e4), "no adjacency counts")
})

test_that("an object without column names is assessed like one with names (1.18.0)", {
  u <- oaq_model_sce(bad = 3)
  colnames(u) <- NULL
  fit <- oaq_fit(u, phi_b = 0.1)
  # the segment table then holds the positions of the cells as their IDs
  expect_setequal(unique(oaq_segments(fit)$cell), as.character(1:14))
  out <- overlap_adjacency_qc(fit, min_fragments = 1e4)
  expect_equal(out$qc_overlap_adjacency, seq_len(14) == 3)
  expect_equal(out$overlap_adjacency_share, ifelse(seq_len(14) == 3, 100 / 1200, 0))
})

test_that("min_cells and the length of group are checked like the thresholds (1.18.0)", {
  std <- oaq_std()
  for (bad in list(NA, NA_real_, "a", c(1, 2), -1, Inf, NULL)) {
    expect_error(overlap_adjacency_qc(std, min_cells = bad), "^overlap_adjacency_qc: min_cells must be one number >= 0")
  }
  # 0 is allowed, as for the thresholds; so is a number that is not whole
  expect_no_error(overlap_adjacency_qc(std, min_cells = 0))
  expect_equal(S4Vectors::metadata(overlap_adjacency_qc(std, min_cells = 9.5))$overlap_adjacency_qc$scale$cells, 10L)
  expect_warning(overlap_adjacency_qc(std, min_cells = 10.5), "group all has 10 reference cell")
  # group: NULL or the name of one colData column
  for (bad in list(character(0), c("A_status", "s_phase"), NA_character_, 1, TRUE)) {
    expect_error(overlap_adjacency_qc(std, group = bad), "^overlap_adjacency_qc: group must be NULL or the name of one colData column")
  }
})

test_that("an error about the s_phase argument names overlap_adjacency_qc (1.18.0)", {
  std <- oaq_std()
  expect_error(overlap_adjacency_qc(std, s_phase = "nope"), "^overlap_adjacency_qc: s_phase \"nope\" is not a colData column")
  expect_error(overlap_adjacency_qc(std, s_phase = c(TRUE, FALSE)),
               "^overlap_adjacency_qc: s_phase must be a colData column name or one value per cell")
})

test_that("a subset of an object without column names is refused; the whole object is assessed (1.18.0)", {
  u <- oaq_model_sce(bad = 3)
  colnames(u) <- NULL
  fit <- oaq_fit(u, phi_b = 0.1)
  # without column names cell_block_model writes the positions of the cells as their IDs, and records how many
  # cells it saw. A subset changes the positions (cells 3 to 14: the inflated cell would be the first one), so
  # the segments cannot be matched to the cells: an error, not a flag on another cell
  expect_equal(S4Vectors::metadata(fit)$block_model$settings$n_cells, 14L)
  expect_error(overlap_adjacency_qc(fit[, 3:14], min_fragments = 1e4),
               "^overlap_adjacency_qc: the object has no column names and not the number of cells of the fit")
  expect_error(overlap_adjacency_qc(fit[, 3], min_fragments = 1e4), "give the object column names before cell_block_model")
  expect_error(overlap_adjacency_qc(fit[, c(1:14, 3)], min_fragments = 1e4), "no column names and not the number of cells")
  # the whole object is assessed, and the flag is on the inflated cell
  out <- overlap_adjacency_qc(fit, min_fragments = 1e4)
  expect_identical(which(out$qc_overlap_adjacency), 3L)
  expect_equal(oaq_segments(out)$cell[oaq_segments(out)$flag], "3")
  # with column names (given before the fit) the same subset is assessed, and the flag follows the cell
  named <- oaq_fit(oaq_model_sce(bad = 3), phi_b = 0.1)
  sub <- overlap_adjacency_qc(named[, 3:14], min_fragments = 1e4)
  expect_identical(which(sub$qc_overlap_adjacency), 1L)
})

test_that("documented limit: an object without column names is matched to the fit by position", {
  # ?overlap_adjacency_qc: without column names the segments of the fit are matched to the cells by position, so
  # the object must keep the cell order of the fit. Reordered, the flag stays at the position of the fit (3), not
  # with the inflated cell (now at position 12). Give the object column names before cell_block_model.
  u <- oaq_model_sce(bad = 3)
  colnames(u) <- NULL
  fit <- oaq_fit(u, phi_b = 0.1)
  res <- overlap_adjacency_qc(fit[, 14:1], min_fragments = 1e4)
  expect_identical(which(res$qc_overlap_adjacency %in% TRUE), 3L)
})

test_that("limit of the check: an inflated region that moves the scale of its cell is not flagged (1.18.0, TODO N9)", {
  # A documented limit, not a flag that is missing by mistake. With few depth segments (no noise segments: 7 per
  # cell) the depth holds the scale of a cell weakly, and a large inflated region can buy a scale that is 1.5
  # times too low: the clean segments keep their calls (2 and 3) at depth copies of about 3.2 and 4.7, and the
  # inflated segments are called 4 at depth copies of about 1.6. Their adjacency (1 copy) is then 0.6 from the
  # depth, outside max_adjacency_diff: no segment and no cell is flagged, and the status of the cell is "ok".
  moved <- function(out, inflated) {
    sg <- oaq_segments(out, "cell3")
    truth <- S4Vectors::metadata(out)$truth[sg$row_first, 3]
    r <- sg[sg$row_first %in% inflated, ]
    # the clean segments keep their calls, the inflated ones are called 4; every depth reads about 1.6 times its copies
    expect_equal(sg$k, ifelse(sg$row_first %in% inflated, 4, truth))
    expect_true(all(sg$depth_cn / truth > 1.45 & sg$depth_cn / truth < 1.7))
    # the inflated segments: the call is far above the depth (the first condition of the rule holds), the
    # adjacency reads the true copy and is more than max_adjacency_diff from the depth (the second does not)
    expect_equal(nrow(r), length(inflated))
    expect_true(all(r$k - r$depth_cn >= 1.5))
    expect_equal(r$adj, rep(1, nrow(r)))
    expect_true(all(abs(r$adj - r$depth_cn) > 0.5 & abs(r$adj - r$depth_cn) < 0.7))
    expect_false(any(sg$flag))
    expect_equal(out$overlap_adjacency_share, rep(0, 14))
    expect_false(any(out$qc_overlap_adjacency))
    expect_equal(out$A_status[3], "ok")
    # what shows the cell: the adjacency disagrees with the calls of the inflated bins
    expect_equal(out$adjacency_agreement, ifelse(seq_len(14) == 3, 1 - sum(r$n) / 1200, 1))
    invisible(sg)
  }
  # (a) the default depth SD of deep cells (0.15): 500 inflated bins of 1200 on two chromosomes, overlaps at the
  # rate of 6 copies. The wrong scale is confident (posterior near 1)
  big <- oaq_fit(oaq_model_sce(bad = 3, seed = 2, breaks = NULL, loss = 701:1200, bad_rate = 6L), phi_b = 0.1)
  out <- overlap_adjacency_qc(big, min_fragments = 1e4)
  moved(out, c(701, 901))
  expect_gt(out$scale_posterior[3], 0.99)
  # a wider adjacency window reaches the two segments: 500 of 1200 bins
  wide <- overlap_adjacency_qc(big, min_fragments = 1e4, max_adjacency_diff = 0.7)
  expect_equal(wide$qc_overlap_adjacency, seq_len(14) == 3)
  expect_equal(wide$overlap_adjacency_share, ifelse(seq_len(14) == 3, 500 / 1200, 0))

  # (b) 200 inflated bins at the rate of 5 copies move the scale only at a wider depth SD: 0.25, the value of the
  # cells below deep_fragments, given here for the deep cells
  sce <- oaq_model_sce(bad = 3, seed = 2, breaks = NULL, loss = 901:1100)
  moved(overlap_adjacency_qc(oaq_fit(sce, phi_b = 0.1, depth_sd_deep = 0.25), min_fragments = 1e4), 901)
  # with the default (0.15) the depth holds the scale of that cell: the region is called 3 at a depth of 1 copy,
  # and the cell is flagged
  held <- overlap_adjacency_qc(oaq_fit(sce, phi_b = 0.1), min_fragments = 1e4)
  r <- oaq_segments(held, "cell3"); r <- r[r$row_first == 901, ]
  expect_equal(r$k, 3)
  expect_lt(abs(r$depth_cn - 1), 0.1)
  expect_true(r$flag)
  expect_equal(held$qc_overlap_adjacency, seq_len(14) == 3)
  expect_equal(held$overlap_adjacency_share, ifelse(seq_len(14) == 3, 200 / 1200, 0))
})

test_that("the QC plots take the adjacency scale of overlap_adjacency_qc when the block model made the calls (1.18.0)", {
  s <- SingleCellExperiment::SingleCellExperiment(assays = list(x = matrix(0, 2, 3)))
  s$adj_mu <- c(700, 700, NA)
  expect_equal(plot_adjacency_mu(s), c(700, 700, NA))                 # no block model: the line of adjacency_qc
  s$adjacency_scale <- c(400, NA, 400)
  expect_equal(plot_adjacency_mu(s), c(700, 700, NA))                 # the column alone does not switch the scale
  S4Vectors::metadata(s)$ploidy_model <- "block"
  expect_equal(plot_adjacency_mu(s), c(400, 700, 400))                # block model: its scale; adj_mu where it is NA
  s$adj_mu <- NULL
  expect_equal(plot_adjacency_mu(s), c(400, NA, 400))
  expect_equal(plot_adjacency_mu(SingleCellExperiment::SingleCellExperiment(assays = list(x = matrix(0, 2, 3)))), rep(NA_real_, 3))
})
