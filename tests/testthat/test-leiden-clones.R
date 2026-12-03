# leiden_clones() (R/leidenClones.R) and the dispatch of identify_subclones() (R/clustering.R), 1.20.0, on ONE sample.
# Several samples: test-leiden-clones-samples.R. Synthetic objects of helper-clones.R (500-kb bins on chr1-6 of hg38).
# Synthetic data only.

lc_q <- function(x) suppressMessages(suppressWarnings(x))
lc_md <- function(o, col = "subclone") S4Vectors::metadata(o)$clones[[col]]
lc_cols <- function(col = "subclone") paste0(col, c("", "_local", "_core", "_nearest", "_mismatch", "_compression"))
lc_ex <- clone_example(n_g2 = 20, n_s = 20, n_garbled = 15)
lc_main <- lc_q(leiden_clones(lc_ex$sce))

# ---------- 1. the standard sample ----------
test_that("normal, tumour and subclone are three clones; G2 and S-phase tumour cells join the tumour clone", {
  o <- lc_main; tr <- o$truth
  good <- tr %in% c("normal", "tumour", "sub", "tumour_G2", "tumour_S")
  ref <- c(normal = "N", tumour = "T", tumour_G2 = "T", tumour_S = "T", sub = "S")[tr[good]]
  expect_equal(clone_ari(o$subclone[good], ref), 1)
  expect_false(any(o$subclone[good] == 0L))
  expect_identical(sort(unique(o$subclone[good])), 1:3)
  # numbered by size: the tumour clone (80 + 20 G2 + 20 S) is clone 1, the normal clone 2, the subclone 3
  expect_identical(unique(o$subclone[tr == "tumour"]), 1L)
  expect_identical(unique(o$subclone[tr == "normal"]), 2L)
  expect_identical(unique(o$subclone[tr == "sub"]), 3L)
  # one sample: the local numbers are the global numbers
  expect_identical(o$subclone_local, o$subclone)
})

test_that("the core is: called, not low depth, A status ok and s_phase FALSE", {
  o <- lc_main
  expect_identical(o$subclone_core, !o$qc_low_depth & o$A_status %in% "ok" & o$s_phase %in% FALSE)
  st <- lc_md(o)$samples$all
  expect_identical(st$called, ncol(o)); expect_identical(st$core, sum(o$subclone_core))
  expect_identical(st$s_phase_core$mode, "exclude"); expect_identical(st$s_phase_core$flagged, 20L); expect_identical(st$s_phase_core$rescued, 0L)
})

test_that("garbled low-depth cells mostly get clone 0; core cells never do", {
  o <- lc_main
  expect_gte(sum(o$subclone[o$truth == "garbled"] == 0L), 10)
  expect_false(any(o$subclone[o$subclone_core] == 0L))
  # clone 0: the median residual exceeds the lowest threshold fit_max = 0.5 copies
  expect_true(all(o$subclone_mismatch[o$subclone %in% 0L] > 0.5))
  expect_identical(lc_md(o)$samples$all$unassigned, sum(o$subclone == 0L))
})

# ---------- 2. companion columns ----------
test_that("nearest, mismatch and compression: core cells against their own clone, others against the nearest clone", {
  o <- lc_main
  expect_identical(o$subclone_nearest[o$subclone_core], o$subclone[o$subclone_core])
  asg <- o$subclone > 0L
  expect_identical(o$subclone_nearest[asg], o$subclone[asg])
  expect_true(all(o$subclone_nearest[o$subclone == 0L] %in% 1:3))      # clone-0 cells keep their nearest clone
  expect_true(all(is.finite(o$subclone_mismatch))); expect_true(all(o$subclone_mismatch >= 0))
  expect_true(all(o$subclone_compression >= 0.4 & o$subclone_compression <= 1.25))
  # the normal clone is flat: no compression is fitted to it
  expect_true(all(o$subclone_compression[o$subclone_nearest == 2L] == 1))
  # clean tumour cells fit their clone with a residual of a few hundredths of a copy
  expect_lt(stats::median(o$subclone_mismatch[o$truth == "tumour"]), 0.1)
  expect_type(o$subclone, "integer"); expect_type(o$subclone_local, "integer"); expect_type(o$subclone_nearest, "integer")
  expect_type(o$subclone_core, "logical"); expect_type(o$subclone_mismatch, "double"); expect_type(o$subclone_compression, "double")
})

# ---------- 3. the merge rule ----------
test_that("tumour cells flattened by ambient DNA join the tumour clone (compression) instead of making a clone", {
  b <- lc_ex$bins; p <- lc_ex$profiles
  # tumour profile plus 3 copies of flat DNA: the shape is compressed to about mean / (mean + 3) of the tumour's
  s <- clone_sce(b, list(clone_cells(b, p$normal, 60, "normal", 1), clone_cells(b, p$tumour, 80, "tumour", 2),
                         clone_cells(b, p$tumour + 3, 30, "ambient", 11)))
  o <- lc_q(leiden_clones(s))
  expect_identical(sort(unique(o$subclone)), 1:2)
  expect_identical(unique(o$subclone[o$truth == "ambient"]), unique(o$subclone[o$truth == "tumour"]))
  expect_true(all(o$subclone_core[o$truth == "ambient"]))          # core cells: shaped the clone, were merged into it
  m <- mean(p$tumour); cmp <- stats::median(o$subclone_compression[o$truth == "ambient"])
  expect_gt(cmp, 0.4); expect_lt(abs(cmp - m / (m + 3)), 0.05)
  # with the lower limit of the compression at 0.9 they are a clone of their own
  o9 <- lc_q(leiden_clones(s, compression = c(0.9, 1.25)))
  expect_length(unique(o9$subclone), 3L)
  expect_length(unique(o9$subclone[o9$truth == "ambient"]), 1L)
  expect_false(any(o9$subclone[o9$truth == "ambient"] %in% o9$subclone[o9$truth == "tumour"]))
})

test_that("a difference over 30 Mb inside an arm makes a clone; 10 Mb does not", {
  b <- lc_ex$bins; p <- lc_ex$profiles; arms <- c("1q" = 3, "2p" = 1, "3q" = 3, "5p" = 4)
  # a gain of one copy (2 -> 3) inside 3p, 10 or 40 Mb long, in 30 tumour cells
  mk <- function(end) clone_sce(b, list(clone_cells(b, p$normal, 60, "normal", 1), clone_cells(b, p$tumour, 80, "tumour", 2),
    clone_cells(b, clone_profile(b, arms = arms, regions = list(list(chr = "3", start = 20e6, end = end, copy = 3))), 30, "gain", 3)))
  o10 <- lc_q(leiden_clones(mk(30e6)))
  expect_identical(unique(o10$subclone[o10$truth == "gain"]), unique(o10$subclone[o10$truth == "tumour"]))
  s40 <- mk(60e6); o40 <- lc_q(leiden_clones(s40))
  expect_length(unique(o40$subclone), 3L)
  expect_length(unique(o40$subclone[o40$truth == "gain"]), 1L)
  expect_false(any(o40$subclone[o40$truth == "gain"] %in% o40$subclone[o40$truth == "tumour"]))
  # run_windows: with runs of 9 windows (45 Mb) needed, the 40-Mb gain is no longer a clone (it is not a whole arm)
  o9 <- lc_q(leiden_clones(s40, run_windows = 9))
  expect_identical(unique(o9$subclone[o9$truth == "gain"]), unique(o9$subclone[o9$truth == "tumour"]))
  # delta: a one-copy gain is not a clone at delta 1.5; the tumour (5p at 4 copies) still differs from the normal cells
  o15 <- lc_q(leiden_clones(s40, delta = 1.5))
  expect_length(unique(o15$subclone), 2L)
  expect_identical(unique(o15$subclone[o15$truth == "gain"]), unique(o15$subclone[o15$truth == "tumour"]))
})

test_that("the whole-arm rule alone separates a clone whose arm differs without a run of 6 windows", {
  b <- lc_ex$bins; p <- lc_ex$profiles; arms <- c("1q" = 3, "2p" = 1, "3q" = 3, "5p" = 4)
  # 5p at 6 copies instead of 4, except one 5-Mb window (25-30 Mb) at 4: runs of 5 and 4 windows, arm median +2 copies
  gap <- clone_profile(b, arms = arms, regions = list(list(chr = "5", start = 1, end = 48.5e6, copy = 6), list(chr = "5", start = 25e6 + 1, end = 30e6, copy = 4)))
  s <- clone_sce(b, list(clone_cells(b, p$normal, 60, "normal", 1), clone_cells(b, p$tumour, 80, "tumour", 2), clone_cells(b, gap, 30, "gap5p", 3)))
  o <- lc_q(leiden_clones(s))
  expect_length(unique(o$subclone), 3L)
  expect_false(any(o$subclone[o$truth == "gap5p"] %in% o$subclone[o$truth == "tumour"]))
  # the matching of a second sample with the tumour clone only: different by the arm rule, 5p alone
  m <- lc_md(lc_q(leiden_clones(clone_sce(b, list(clone_cells(b, p$tumour, 40, "tumour", 4), clone_cells(b, gap, 30, "gap5p", 3)), sample = c("A", "B")))))
  expect_identical(m$matching$arms_differing, "5p"); expect_false(m$matching$same)
})

test_that("the merge rule does not depend on the order of the two profiles; the less flat one is compressed (the flatter one stretched)", {
  b <- lc_ex$bins; p <- lc_ex$profiles
  P <- list(theta = 0.6, arm_min_win = 3L, run_min_win = 6L, s_lo = 0.4, s_hi = 1.25)
  rows <- Songbird:::cc_rows(lc_ex$sce, list(W = 10L)); warm <- rows$warm
  win <- function(prof) vapply(rows$wb, function(i) stats::median(prof[rows$idx[i]]), 0)
  tum <- win(p$tumour); lt <- mean(tum); ct <- tum / lt; flat <- rep(1, length(ct))
  for (cmp in c(0.45, 0.1)) {                    # the tumour shape compressed to 45% (within the limits) and to 10% (below 0.4)
    cc <- 1 + cmp * (ct - 1)
    a <- Songbird:::lc_compare(ct, cc, lt, lt, warm, P); z <- Songbird:::lc_compare(cc, ct, lt, lt, warm, P)
    expect_identical(a$hit, z$hit); expect_identical(sort(a$arms), sort(z$arms)); expect_equal(a$dist, z$dist); expect_equal(a$s, z$s)
    if (cmp == 0.45) { expect_false(a$hit); expect_equal(a$s, 0.45); expect_lt(a$dist, 1e-8) } else { expect_true(a$hit); expect_equal(a$s, 0.4) }
  }
  # a flat profile is the flatter one: its fit onto the tumour (0) is limited to 0.4, and dividing by s restores the full
  # difference: copies of the tumour minus its mean level (about 2.2), so all four tumour arms differ by >= 0.6
  f <- Songbird:::lc_compare(flat, ct, 2, lt, warm, P)
  expect_true(f$hit); expect_equal(f$s, 0.4); expect_setequal(f$arms, c("1q", "2p", "3q", "5p"))
  expect_equal(f$dist, mean(abs(ct - 1)) * lt)
})

test_that("the divisive check splits a group that holds several clones (lc_split), keeping parts below min_size", {
  # second review check C2: the step is not reached on clean synthetic samples (Leiden separates them first); test it directly
  o <- lc_main; P <- list(npc = 20L, k = 15L, res = 1, theta = 0.6, arm_min_win = 3L, run_min_win = 6L, min_size = 10L, s_lo = 0.4, s_hi = 1.25)
  D <- Songbird:::lc_prep(lc_ex$sce, list(W = 10L, s_phase_core = "exclude", rough_q = 0.9), Songbird:::cc_rows(lc_ex$sce, list(W = 10L)), seq_len(ncol(lc_ex$sce)))
  ic <- which(D$core); tr <- sub("_G2$", "", lc_ex$sce$truth[D$called[ic]])   # G2 tumour cells belong to the tumour clone
  sp <- Songbird:::lc_split(D$r[, ic], D$L[ic], rep(1L, length(ic)), D$warm, P, 1L)
  expect_equal(clone_ari(sp$lab, tr), 1)
  expect_identical(nrow(sp$log), 1L); expect_identical(sp$log$round, 1L); expect_identical(sp$log$core_cells, length(ic))
  expect_identical(sort(as.integer(strsplit(sp$log$parts, "+", fixed = TRUE)[[1]])), sort(as.vector(table(tr))))
  # with min_size 50 the parts of at least 50 cells get new labels; the subclone (30 cells) keeps the old label
  P50 <- P; P50$min_size <- 50L
  s50 <- Songbird:::lc_split(D$r[, ic], D$L[ic], rep(1L, length(ic)), D$warm, P50, 1L)
  expect_identical(length(unique(s50$lab)), 3L)
  expect_identical(unique(s50$lab[tr == "sub"]), 1L)
  expect_false(any(s50$lab[tr != "sub"] == 1L))
  expect_null(Songbird:::lc_split(D$r[, ic[1:15]], D$L[ic[1:15]], rep(1L, 15), D$warm, P, 1L)$log)
})

test_that("chaining (documented limit): a population between two others can join them into one clone", {
  b <- lc_ex$bins; p <- lc_ex$profiles
  gain <- function(end) clone_profile(b, regions = list(list(chr = "3", start = 1, end = end, copy = 3)))
  A <- clone_cells(b, p$normal, 60, "A", 1); C <- clone_cells(b, gain(45e6), 40, "C", 3)
  o0 <- lc_q(leiden_clones(clone_sce(b, list(A, C))))
  expect_false(any(o0$subclone[o0$truth == "C"] %in% o0$subclone[o0$truth == "A"]))     # without B: two clones
  o1 <- lc_q(leiden_clones(clone_sce(b, list(A, C, clone_cells(b, gain(25e6), 40, "B", 4)))))
  expect_length(unique(o1$subclone), 1L)                                                # with B (a 25-Mb gain): one clone
})

test_that("a group with fewer than min_size core cells is not a clone", {
  b <- lc_ex$bins; p <- lc_ex$profiles
  sm <- clone_profile(b, arms = c("1q" = 3, "2p" = 1, "3q" = 3, "5p" = 4, "6q" = 4))
  s <- clone_sce(b, list(clone_cells(b, p$normal, 60, "normal", 1), clone_cells(b, p$tumour, 80, "tumour", 2), clone_cells(b, sm, 6, "small", 3)))
  o <- lc_q(leiden_clones(s))
  expect_identical(sort(setdiff(unique(o$subclone), 0L)), 1:2)
  expect_false(any(o$subclone[o$truth == "small"] > 2L))
  # with min_size 5 the six cells are a clone of their own
  o5 <- lc_q(leiden_clones(s, min_size = 5))
  expect_length(unique(o5$subclone[o5$truth == "small"]), 1L)
  expect_false(any(o5$subclone[o5$truth == "small"] %in% o5$subclone[o5$truth != "small"]))
})

# ---------- 4. cells without a call, too few core cells ----------
test_that("cells without a call get NA in every column; too few core cells give clone 0 with a warning", {
  b <- lc_ex$bins; p <- lc_ex$profiles
  s <- clone_sce(b, list(clone_cells(b, p$normal, 60, "normal", 1), clone_cells(b, p$tumour, 5, "nocall", 2, called = FALSE)))
  o <- lc_q(leiden_clones(s)); nc <- o$truth == "nocall"
  for (v in lc_cols()) expect_true(all(is.na(SummarizedExperiment::colData(o)[[v]][nc])), info = v)
  expect_identical(unique(o$subclone[!nc]), 1L)
  few <- clone_sce(b, list(clone_cells(b, p$normal, 8, "normal", 1)))
  w <- testthat::capture_warnings(of <- suppressMessages(leiden_clones(few)))
  expect_match(w, "leiden_clones: no clone: fewer than 10 core cells \\(8 core cells of 8 called\\); every called cell gets clone 0")
  expect_identical(of$subclone, rep(0L, 8)); expect_identical(of$subclone_core, rep(FALSE, 8))
  expect_null(lc_md(of)$samples$all$clones)
  expect_identical(nrow(lc_md(of)$clones), 0L)
})

# ---------- 4b. review of 1.20.0: small graphs, S-phase NA, the noise-scaled clone-0 cut ----------
test_that("k must be at least 2; a sample of 2 core cells at min_size 2 runs (graph without edges)", {
  b <- lc_ex$bins; p <- lc_ex$profiles
  expect_error(leiden_clones(lc_ex$sce, k = 1), "leiden_clones: k must be one number >= 2, a whole number", fixed = TRUE)
  two <- clone_sce(b, list(clone_cells(b, p$tumour, 2, "tumour", 2)))
  w <- testthat::capture_warnings(o <- suppressMessages(leiden_clones(two, min_size = 2)))
  expect_identical(o$subclone, c(1L, 1L))
  expect_identical(lc_md(o)$samples$all$steps$leiden, 2L)                  # no edge: each cell its own group
  expect_false(any(grepl("core cells for k = ", w)))                       # not the "complete graph" warning (no graph)
  expect_true(any(grepl("with min_size = 2 and k = 15, the divisive check", w)))
  # two different cells: each its own group; both below min_size 2 after the merge rule keeps them apart -> clone 0
  dif <- clone_sce(b, list(clone_cells(b, p$tumour, 1, "tumour", 2), clone_cells(b, p$normal, 1, "normal", 1)))
  w2 <- testthat::capture_warnings(o2 <- suppressMessages(leiden_clones(dif, min_size = 2)))
  expect_identical(o2$subclone, c(0L, 0L)); expect_true(any(grepl("every cluster was dissolved", w2)))
})

test_that("a sample with at most k + 2 core cells and a divisive check that cannot split give warnings", {
  b <- lc_ex$bins; p <- lc_ex$profiles
  s <- clone_sce(b, list(clone_cells(b, p$normal, 12, "normal", 1), clone_cells(b, p$tumour, 12, "tumour", 2)))
  ok <- lc_q(leiden_clones(s))
  expect_equal(clone_ari(ok$subclone, ok$truth), 1)
  # k = 30 with 24 core cells: the graph is complete, Leiden finds one group (review F2; the documented limit)
  w <- testthat::capture_warnings(o30 <- suppressMessages(leiden_clones(s, k = 30)))
  expect_true(any(grepl("24 core cells for k = 30 neighbours: the neighbour graph is \\(nearly\\) complete and Leiden finds one group; use a smaller k", w)))
  expect_length(unique(o30$subclone), 1L)
  # above resolution 1 Leiden splits a complete graph into single cells and the merge rule decides: no warning, two clones
  w2 <- testthat::capture_warnings(o2 <- suppressMessages(leiden_clones(s, k = 30, resolution = 2)))
  expect_length(w2, 0); expect_equal(clone_ari(o2$subclone, o2$truth), 1)
  # min_size 5 with k 15: clones of 10 to 17 core cells cannot be split by the divisive check
  w5 <- testthat::capture_warnings(suppressMessages(leiden_clones(lc_ex$sce, min_size = 5)))
  expect_true(any(grepl("with min_size = 5 and k = 15, the divisive check cannot split clones of 10 to 17 core cells", w5)))
  expect_length(testthat::capture_warnings(suppressMessages(leiden_clones(lc_ex$sce))), 0)
})

test_that("cells with s_phase NA (not scored) are not core, form no clone, and are not counted as S-flagged", {
  b <- lc_ex$bins; p <- lc_ex$profiles
  own <- clone_profile(b, arms = c("1q" = 3, "2p" = 1, "3q" = 3, "5p" = 4, "4p" = 3, "6q" = 3))
  na <- clone_cells(b, own, 15, "na", 31); na$cd$s_phase <- NA
  s <- clone_sce(b, list(clone_cells(b, p$normal, 60, "normal", 1), clone_cells(b, p$tumour, 80, "tumour", 2),
                         clone_cells(b, p$tumour, 15, "flatS", 21, s_phase = TRUE), na))
  for (mode in c("exclude", "flat")) {
    o <- lc_q(leiden_clones(s, s_phase_core = mode)); sp <- lc_md(o)$samples$all$s_phase_core
    expect_false(any(o$subclone_core[o$truth == "na"]), info = mode)
    expect_true(all(o$subclone[o$truth == "na"] %in% c(0L, unique(o$subclone[o$truth %in% c("normal", "tumour")]))), info = mode)
    expect_length(setdiff(unique(o$subclone), 0L), 2L)
    expect_identical(sp$flagged, 15L, info = mode)
    expect_identical(sp$rescued, if (mode == "flat") 15L else 0L, info = mode)
  }
})

test_that("the clone-0 threshold grows with the cell's noise; a cell without a noise estimate gets fit_max", {
  b <- lc_ex$bins; p <- lc_ex$profiles
  noisy <- clone_cells(b, p$tumour, 20, "noisy", 41, sd = 2, low_depth = TRUE)
  s <- clone_sce(b, list(clone_cells(b, p$normal, 60, "normal", 1), clone_cells(b, p$tumour, 80, "tumour", 2), noisy))
  o <- lc_q(leiden_clones(s)); tc <- unique(o$subclone[o$truth == "tumour"])
  expect_true(all(o$subclone[o$truth == "noisy"] == tc))                     # noise_k 4: assigned to the tumour clone
  o0 <- lc_q(leiden_clones(s, noise_k = 0))                                  # threshold fit_max alone
  expect_gte(sum(o0$subclone[o0$truth == "noisy"] == 0L), 8)
  expect_identical(o0$subclone[o0$truth != "noisy"], o$subclone[o$truth != "noisy"])
  # the rule itself, cell by cell: a non-core cell is in clone 0 exactly when its median residual exceeds
  # max(fit_max, noise_k x 0.886 x roughness x the level of its nearest clone)
  rule <- function(o, noise_k) {
    D <- Songbird:::lc_prep(o, list(W = 10L, s_phase_core = "exclude", rough_q = 0.9), Songbird:::cc_rows(o, list(W = 10L)), seq_len(ncol(o)))
    lev <- lc_md(o)$samples$all$clones$level; nc <- which(!o$subclone_core)
    cut <- pmax(0.5, noise_k * 0.886 * D$rough[nc] * lev[o$subclone_nearest[nc]], na.rm = TRUE)
    list(zero = o$subclone[nc] == 0L, over = o$subclone_mismatch[nc] > cut, cut = cut)
  }
  for (x in list(list(o, 4), list(o0, 0), list(lc_main, 4))) { r <- rule(x[[1]], x[[2]]); expect_identical(r$zero, r$over) }
  expect_true(any(rule(o, 4)$cut > 0.5))                                     # the noise term decides for some cells here
  # noisier cells (bin noise SD 3): none in clone 0 at the default; residuals between fit_max and the noise threshold
  s3 <- clone_sce(b, list(clone_cells(b, p$normal, 60, "normal", 1), clone_cells(b, p$tumour, 80, "tumour", 2),
                          clone_cells(b, p$tumour, 20, "noisy3", 43, sd = 3, low_depth = TRUE)))
  o3 <- lc_q(leiden_clones(s3)); r3 <- rule(o3, 4)
  expect_false(any(o3$subclone[o3$truth == "noisy3"] == 0L))
  expect_identical(r3$zero, r3$over)
  m3 <- o3$subclone_mismatch[o3$truth == "noisy3"]
  expect_gt(sum(m3 > 0.5), 5)                                                 # fit_max alone would send these to clone 0
  # three low-depth tumour cells without data in every other window of their arms: no noise estimate (roughness NaN),
  # the threshold falls back to fit_max
  gap <- clone_cells(b, p$tumour, 3, "gaps", 42, low_depth = TRUE)
  sg <- clone_sce(b, list(clone_cells(b, p$normal, 60, "normal", 1), clone_cells(b, p$tumour, 80, "tumour", 2), gap))
  rows <- Songbird:::cc_rows(sg, list(W = 10L)); pos <- stats::ave(seq_along(rows$warm), rows$warm, FUN = seq_along)
  cp <- SummarizedExperiment::assay(sg, "copy"); cp[rows$idx[unlist(rows$wb[pos %% 2 == 1])], sg$truth == "gaps"] <- NA
  SummarizedExperiment::assay(sg, "copy") <- cp
  D <- Songbird:::lc_prep(sg, list(W = 10L, s_phase_core = "exclude", rough_q = 0.9), rows, seq_len(ncol(sg)))
  expect_true(all(is.nan(D$rough[sg$truth == "gaps"])))
  og <- lc_q(leiden_clones(sg))
  expect_false(anyNA(og$subclone[og$truth == "gaps"]))
  expect_true(all(is.finite(og$subclone_mismatch[og$truth == "gaps"])))
  rg <- rule(og, 4); expect_identical(rg$zero, rg$over)
})

test_that("lc_assign: the clone-0 threshold is max(fit_max, noise_k x sigma x the clone's level), in copies", {
  b <- c(rep(0.3, 50), rep(-0.3, 50)); cs <- list(ids = 1L, C = matrix(1 + b, ncol = 1), P = 5)
  r <- matrix(1 + b + 0.15, ncol = 1)                 # the clone's shape plus a flat offset of 0.15: residual 0.15 x level 5
  P <- list(s_lo = 0.4, s_hi = 1.25, fit_max = 0.5, noise_k = 4)
  a <- Songbird:::lc_assign(r, cs, sigma = 0.05, P)
  expect_equal(a$s[1, 1], 1); expect_equal(a$fit[1, 1], 0.75); expect_equal(a$cut, 1); expect_identical(a$clone, 1L)
  expect_equal(Songbird:::lc_assign(r, cs, sigma = 0.03, P)$cut, 0.6)
  expect_identical(Songbird:::lc_assign(r, cs, sigma = 0.03, P)$clone, 0L)
  expect_identical(Songbird:::lc_assign(r, cs, sigma = NaN, P)$clone, 0L)     # no noise estimate: fit_max 0.5 < 0.75
  expect_equal(Songbird:::lc_assign(r, cs, sigma = NaN, P)$cut, 0.5)
})

# ---------- 5. metadata ----------
test_that("the metadata hold the method, parameters, windows, clones and per-sample details", {
  m <- lc_md(lc_main)
  expect_identical(m$method, "leiden"); expect_identical(m$by, NA_character_)
  expect_identical(m$parameters, list(min_size = 10L, delta = 0.6, window = 10L, arm_windows = 3L, run_windows = 6L, n_pc = 20L, k = 15L,
                                      resolution = 1, compression = c(0.4, 1.25), fit_max = 0.5, noise_k = 4, s_phase_core = "exclude",
                                      rough_q = 0.9, seed = 1L))
  expect_true(all(c("chr", "start", "end", "arm", "length", "bins") %in% names(m$windows)))
  expect_true(all(m$windows$bins <= 15L)); expect_true(all(m$windows$bins >= 5L))      # windows of 10 bins; a remainder of >= 5 stays
  expect_identical(m$clones$clone, 1:3); expect_identical(m$clones$samples, rep(1L, 3))
  expect_identical(m$clones$cells, as.integer(table(lc_main$subclone[lc_main$subclone > 0])))
  expect_identical(m$clones$members, c("all:1", "all:2", "all:3"))
  st <- m$samples$all
  expect_identical(dim(st$consensus), c(nrow(m$windows), 3L))
  expect_identical(colnames(st$arm_consensus), c("1", "2", "3")); expect_true(all(c("1q", "2p", "6p") %in% rownames(st$arm_consensus)))
  # the consensus is in copies at the clone's level: the tumour clone (1) has 1q at about 3 / 2.3 x its level (about 2.3)
  expect_equal(unname(st$arm_consensus["1q", "1"]), 3, tolerance = 0.15)
  expect_equal(unname(st$arm_consensus["2p", "1"]), 1, tolerance = 0.15)
  expect_equal(unname(st$arm_consensus["1q", "2"]), 2, tolerance = 0.1)
  expect_identical(st$clones$clone, 1:3); expect_identical(st$clones$global, 1:3)
  expect_identical(st$clones$cells, m$clones$cells); expect_identical(sum(st$clones$core_cells), sum(lc_main$subclone_core))
  expect_true(all(c("core", "leiden", "first_merge", "after_divisive", "after_refinement", "moved_by_refinement", "final_merge",
                    "dissolved_clusters", "dissolved_cells") %in% names(st$steps)))
  expect_identical(st$steps$final_merge, 3L)
  expect_identical(nrow(m$matching), 0L)
})

# ---------- 6. seed and random state ----------
test_that("the result is reproducible and the random state of the session is restored", {
  set.seed(42); a <- stats::runif(1)
  set.seed(42); o <- lc_q(leiden_clones(lc_ex$sce)); b <- stats::runif(1)
  expect_identical(a, b)
  expect_identical(SummarizedExperiment::colData(o), SummarizedExperiment::colData(lc_main))
  # no random state before: none after
  if (exists(".Random.seed", envir = globalenv())) rm(".Random.seed", envir = globalenv())
  lc_q(leiden_clones(lc_ex$sce))
  expect_false(exists(".Random.seed", envir = globalenv()))
  # another seed gives the same clones on this clean sample
  o7 <- lc_q(leiden_clones(lc_ex$sce, seed = 7))
  expect_equal(clone_ari(o7$subclone, lc_main$subclone), 1)
  expect_identical(lc_md(o7)$parameters$seed, 7L)
})

# ---------- 7. S-phase cells and the flat option ----------
test_that("s_phase_core = 'flat' lets S-flagged cells without waves into the core, not those with waves", {
  b <- lc_ex$bins; p <- lc_ex$profiles
  s <- clone_sce(b, list(clone_cells(b, p$normal, 60, "normal", 1), clone_cells(b, p$tumour, 80, "tumour", 2),
                         clone_cells(b, p$tumour, 15, "flatS", 21, s_phase = TRUE),
                         clone_cells(b, p$tumour, 15, "waveS", 22, s_phase = TRUE, s_wave = 0.6, mult = 1.5)))
  ex <- lc_q(leiden_clones(s))
  expect_false(any(ex$subclone_core[s$s_phase]))
  fl <- lc_q(leiden_clones(s, s_phase_core = "flat"))
  expect_true(all(fl$subclone_core[fl$truth == "flatS"]))
  expect_false(any(fl$subclone_core[fl$truth == "waveS"]))
  sp <- lc_md(fl)$samples$all$s_phase_core
  expect_identical(sp$mode, "flat"); expect_identical(sp$flagged, 30L); expect_identical(sp$rescued, 15L); expect_true(is.finite(sp$roughness_cut))
  # the clones do not change: S cells of both kinds sit in the tumour clone
  expect_equal(clone_ari(fl$subclone, ex$subclone), 1)
  expect_identical(unique(fl$subclone[fl$truth %in% c("flatS", "waveS")]), unique(fl$subclone[fl$truth == "tumour"]))
})

test_that("cells whose A status is not ok are not core and are assigned; local numbers count all cells, not core cells", {
  b <- lc_ex$bins; p <- lc_ex$profiles
  # normal: 40 core cells; tumour: 30 core cells and 40 cells with A status "no_low_state" (70 in all)
  s <- clone_sce(b, list(clone_cells(b, p$normal, 40, "normal", 1), clone_cells(b, p$tumour, 30, "tumour", 2),
                         clone_cells(b, p$tumour, 40, "tumour_notok", 3, A_status = "no_low_state")))
  o <- lc_q(leiden_clones(s))
  expect_false(any(o$subclone_core[o$truth == "tumour_notok"]))
  expect_true(all(o$subclone_core[o$truth != "tumour_notok"]))
  # the tumour clone (70 cells, 30 core) is clone 1, the normal clone (40 cells, 40 core) clone 2
  expect_identical(unique(o$subclone[o$truth %in% c("tumour", "tumour_notok")]), 1L)
  expect_identical(unique(o$subclone[o$truth == "normal"]), 2L)
  cl <- lc_md(o)$samples$all$clones
  expect_identical(cl$cells, c(70L, 40L)); expect_identical(cl$core_cells, c(30L, 40L))
})

test_that("missing colData columns: no s_phase warns, no A_status counts as ok, no qc_low_depth as deep", {
  s <- lc_ex$sce; s$s_phase <- NULL
  expect_warning(o <- suppressMessages(leiden_clones(s)), "no colData s_phase")
  expect_true(all(o$subclone_core[o$truth == "tumour_S"]))
  s2 <- lc_ex$sce; s2$A_status <- NULL; s2$qc_low_depth <- NULL
  o2 <- lc_q(leiden_clones(s2))
  expect_identical(o2$subclone_core, s2$s_phase %in% FALSE)
})

# ---------- 8. argument checks and object checks ----------
test_that("arguments are checked", {
  s <- lc_ex$sce
  expect_error(leiden_clones(s, min_size = 1), "leiden_clones: min_size must be one number >= 2, a whole number", fixed = TRUE)
  expect_error(leiden_clones(s, delta = 0), "leiden_clones: delta must be one number > 0", fixed = TRUE)
  expect_error(leiden_clones(s, resolution = 0), "leiden_clones: resolution must be one number > 0", fixed = TRUE)
  for (nm in c("window", "arm_windows", "run_windows", "n_pc", "k")) {
    expect_error(do.call(leiden_clones, c(list(s), stats::setNames(list(2.5), nm))), paste0(nm, " must be one number >= ", if (nm == "k") 2 else 1, ", a whole number"), info = nm)
  }
  expect_error(leiden_clones(s, seed = 1.5), "seed must be one number .*a whole number")
  expect_error(leiden_clones(s, rough_q = 2), "rough_q must lie between 0 and 1")
  for (cp in list(c(1.1, 2), c(0, 1), c(0.5, 0.9), 0.5, c(0.4, NA))) {
    expect_error(leiden_clones(s, compression = cp), "compression must be two numbers, 0 < lower <= 1 <= upper", info = deparse(cp))
  }
  expect_error(leiden_clones(s, column_name = ""), "column_name must be one name")
  expect_error(leiden_clones(s, by = "nope"), "by must be the name of a colData column, NULL or FALSE")
  expect_error(leiden_clones(s, s_phase_core = "keep"), "should be one of")
  y <- s; SummarizedExperiment::rowData(y)$overlap_bin_set <- NULL
  expect_error(leiden_clones(y), "leiden_clones needs rowData overlap_bin_set")
  z <- SingleCellExperiment::SingleCellExperiment(assays = list(copy = SummarizedExperiment::assay(s, "copy")), colData = SummarizedExperiment::colData(s))
  SummarizedExperiment::rowData(z) <- SummarizedExperiment::rowData(s)
  expect_error(leiden_clones(z), "leiden_clones needs the assay segmented")
})

# ---------- 9. identify_subclones ----------
test_that("identify_subclones runs leiden_clones by default and passes min_size, seed, k, res and ... on", {
  d <- lc_q(identify_subclones(lc_ex$sce))
  expect_identical(SummarizedExperiment::colData(d), SummarizedExperiment::colData(lc_main))
  expect_identical(S4Vectors::metadata(d), S4Vectors::metadata(lc_main))
  e <- lc_q(identify_subclones(lc_ex$sce, method = "leiden"))
  expect_identical(SummarizedExperiment::colData(e), SummarizedExperiment::colData(lc_main))
  o <- lc_q(identify_subclones(lc_ex$sce, min_size = 40, seed = 3, k = 10, res = 0.5, column_name = "cl", delta = 0.8))
  ref <- lc_q(leiden_clones(lc_ex$sce, min_size = 40, seed = 3, k = 10, resolution = 0.5, column_name = "cl", delta = 0.8))
  expect_identical(SummarizedExperiment::colData(o), SummarizedExperiment::colData(ref))
  prm <- lc_md(o, "cl")$parameters
  expect_identical(prm$min_size, 40L); expect_identical(prm$seed, 3L); expect_identical(prm$k, 10L); expect_equal(prm$resolution, 0.5); expect_equal(prm$delta, 0.8)
  # min_size 40: the subclone of 30 cells is not a clone of its own
  expect_false(any(o$cl[o$truth == "sub"] == 3L))
  # the defaults of k and res for this method are 15 and 1 (not 30 and 'auto' of the changepoint method)
  expect_identical(lc_md(d)$parameters$k, 15L); expect_equal(lc_md(d)$parameters$resolution, 1)
})

test_that("identify_subclones warns about assay and min_readCount for the leiden method and needs a numeric res", {
  w <- testthat::capture_warnings(o <- suppressMessages(identify_subclones(lc_ex$sce, assay = "copy", min_readCount = 0)))
  expect_length(w, 1); expect_match(w, "assay, min_readCount not used by the leiden method")
  expect_identical(SummarizedExperiment::colData(o), SummarizedExperiment::colData(lc_main))
  expect_error(identify_subclones(lc_ex$sce, res = "auto"), "res must be a number for the leiden method")
  expect_error(identify_subclones(lc_ex$sce, res = c(1, 2)), "res must be a number for the leiden method")
  # review F3: the resolution may also be given under its leiden_clones name, but only once
  r5 <- lc_q(identify_subclones(lc_ex$sce, resolution = 0.5))
  expect_identical(SummarizedExperiment::colData(r5), SummarizedExperiment::colData(lc_q(leiden_clones(lc_ex$sce, resolution = 0.5))))
  expect_equal(lc_md(r5)$parameters$resolution, 0.5)
  expect_error(identify_subclones(lc_ex$sce, res = 0.5, resolution = 0.5), "give the resolution once, as res or as resolution")
})

test_that("runs of different methods under one column name do not leave stale companion columns", {
  s <- lc_ex$sce
  co <- lc_q(consensus_clones(s))
  msgs <- testthat::capture_messages(lc <- suppressWarnings(leiden_clones(co)))
  expect_true(any(grepl("colData column subclone exists and is overwritten", msgs)))
  expect_identical(lc_md(lc)$method, "leiden")
  # leiden then consensus: the _compression column of the leiden run is removed
  msgs2 <- testthat::capture_messages(cc <- suppressWarnings(consensus_clones(lc)))
  expect_true(any(grepl("subclone_compression of an earlier leiden_clones run is removed", msgs2)))
  expect_false("subclone_compression" %in% names(SummarizedExperiment::colData(cc)))
  expect_identical(lc_md(cc)$method, "consensus")
  # the changepoint method removes the columns (_compression too) and the metadata of a leiden run under the same name;
  # it needs an object of the overlap pipeline (assay counts, changepoints): the object of test-consensus-clones.R
  prof <- lapply(1:14, function(i) { p <- rep(2, 1200)
    if (i <= 7) { p[201] <- 3; p[202:499] <- 4; p[500] <- 3 } else { p[701] <- 3; p[702:899] <- 4; p[900] <- 3 }; p })
  x <- excess_sce(prof, A = 0.1, g = 0.97)
  N <- SummarizedExperiment::assay(x, "overlap_N"); N[, 14] <- round(N[, 14] * 0.05); SummarizedExperiment::assay(x, "overlap_N") <- N
  seg <- SummarizedExperiment::assay(x, "segmented")
  SummarizedExperiment::assay(x, "reads") <- seg * (1 + 0.03 * cos(seq_len(nrow(seg))))
  SummarizedExperiment::assay(x, "counts") <- SummarizedExperiment::assay(x, "overlap_C") + 100
  x$total_reads <- colSums(SummarizedExperiment::assay(x, "counts"))
  x <- suppressMessages(copyCall(ploidy_correction(x, method = "excess", g = 0.97, min_fragments = 1e4, n_cpu = 1), n_cpu = 1))
  for (nm in lc_cols()[-1]) SummarizedExperiment::colData(x)[[nm]] <- 1L
  S4Vectors::metadata(x)$clones <- list(subclone = list(method = "leiden"))
  msgs3 <- testthat::capture_messages(ch <- suppressWarnings(identify_subclones(x, method = "changepoint", k = 5)))
  expect_true(any(grepl("subclone_compression", msgs3)))
  expect_false(any(lc_cols()[-1] %in% names(SummarizedExperiment::colData(ch))))
  expect_null(lc_md(ch))
})

# ---------- 10. cell_cycle_label on leiden clones ----------
test_that("cell_cycle_label reads the leiden clones: G2 tumour cells are G2 of their clone, S from s_phase, clone 0 without a ratio", {
  o <- lc_q(cell_cycle_label(lc_main))
  expect_true(all(o$cycle_label[o$truth == "tumour"] == "G1"))
  expect_true(all(o$cycle_label[o$truth == "tumour_G2"] == "G2"))
  expect_true(all(o$cycle_label[o$truth == "tumour_S"] == "S"))
  expect_true(all(o$cycle_label[o$truth == "normal"] == "G1"))
  expect_true(all(is.na(o$cycle_ratio[o$subclone %in% 0L])))
  expect_identical(S4Vectors::metadata(o)$cycle_label$group, "subclone")
})
