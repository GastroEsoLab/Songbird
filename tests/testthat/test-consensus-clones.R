# consensus_clones() (R/clones.R) and the dispatch of identify_subclones() (R/clustering.R), 1.19.0, on ONE sample.
# Synthetic data only: clone_bins(), clone_profile(), clone_cells(), clone_sce(), clone_example() and clone_ari() are
# in helper-clones.R (500-kb bins on chromosomes 1-6 of hg38); excess_sce() is in helper-excess.R. Several samples
# (argument by, matching of clones) are tested elsewhere.

# ---------- local helpers ----------
cc_cols <- function(col = "subclone") paste0(col, c("", "_local", "_core", "_nearest", "_mismatch"))
cc_cd <- function(sce, col = "subclone") SummarizedExperiment::colData(sce)[, cc_cols(col)]
cc_md <- function(sce, col = "subclone") S4Vectors::metadata(sce)$clones[[col]]
cc_run <- function(sce, ...) suppressMessages(consensus_clones(sce, ...))
# one cell per value of u: copy u on arm 1q, 2 elsewhere (a continuum of cells across one arm)
cc_continuum <- function(bins, lo, hi, n = 100, seed = 1) {
  u <- withr::with_seed(seed, stats::runif(n, lo, hi))
  clone_sce(bins, lapply(seq_len(n), function(i) clone_cells(bins, clone_profile(bins, arms = c("1q" = u[i])), 1, "cont", seed = 100 + i)))
}
# the object of the default pipeline used by the changepoint tests of test-plot-cell-subclones.R: 14 cells on 4 x 300
# bins, cells 1-7 with a gain at bins 201-500, cells 8-14 with a gain at bins 701-900 (each change over two bins: the
# changepoint matrix needs changes in neighbouring bins); cell 14 is shallow ("too_shallow", no call)
cc_changepoint_sce <- function() {
  prof <- lapply(1:14, function(i) {
    p <- rep(2, 1200)
    if (i <= 7) { p[201] <- 3; p[202:499] <- 4; p[500] <- 3 } else { p[701] <- 3; p[702:899] <- 4; p[900] <- 3 }
    p
  })
  sce <- excess_sce(prof, A = 0.1, g = 0.97)
  N <- SummarizedExperiment::assay(sce, "overlap_N"); N[, 14] <- round(N[, 14] * 0.05)
  SummarizedExperiment::assay(sce, "overlap_N") <- N
  seg <- SummarizedExperiment::assay(sce, "segmented")
  SummarizedExperiment::assay(sce, "reads") <- seg * (1 + 0.03 * cos(seq_len(nrow(seg))))
  SummarizedExperiment::assay(sce, "counts") <- SummarizedExperiment::assay(sce, "overlap_C") + 100
  sce$total_reads <- colSums(SummarizedExperiment::assay(sce, "counts"))
  suppressMessages(copyCall(ploidy_correction(sce, method = "excess", g = 0.97, min_fragments = 1e4, n_cpu = 1), n_cpu = 1))
}

# the standard sample (60 normal, 80 tumour, 30 subclone cells) and its run with the defaults, shared by several tests
cc_ex <- clone_example()
cc_bins <- cc_ex$bins; cc_prof <- cc_ex$profiles
cc_main_msgs <- testthat::capture_messages(cc_main <- consensus_clones(cc_ex$sce))

# ---------- 1. the standard sample ----------
test_that("consensus_clones finds the normal cells, the tumour clone and its subclone, numbered by size", {
  truth <- cc_ex$sce$truth
  out <- cc_main
  expect_equal(clone_ari(truth, out$subclone), 1)
  # numbers by size: tumour (80 cells) = 1, normal (60) = 2, subclone (30) = 3; no cell in clone 0, no NA
  expect_true(all(out$subclone[truth == "tumour"] == 1L))
  expect_true(all(out$subclone[truth == "normal"] == 2L))
  expect_true(all(out$subclone[truth == "sub"] == 3L))
  # every cell is a core cell; with one sample the local number is the number; core cells are nearest to their own
  # clone and fit it on every arm
  expect_identical(out$subclone_core, rep(TRUE, 170))
  expect_identical(out$subclone_local, out$subclone)
  expect_identical(out$subclone_nearest, out$subclone)
  expect_identical(out$subclone_mismatch, rep(0, 170))
  # the summary message
  expect_true(any(grepl("consensus_clones: 170 called cells, 170 core; 3 clone(s) (80, 60, 30); 0 cell(s) in clone 0",
                        cc_main_msgs, fixed = TRUE)))
  # the clone table of the object
  md <- cc_md(out)
  expect_identical(md$clones$clone, 1:3)
  expect_identical(md$clones$cells, c(80L, 60L, 30L))
  expect_identical(md$clones$core_cells, c(80L, 60L, 30L))
  expect_identical(md$clones$samples, c(1L, 1L, 1L))
  expect_identical(md$clones$members, c("all:1", "all:2", "all:3"))
  # the consensus profiles are the true copy numbers (at the clone's median level), per arm and per window
  ac <- md$samples$all$arm_consensus
  expect_identical(rownames(ac), c("1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q", "5p", "5q", "6p", "6q"))
  expect_identical(colnames(ac), c("1", "2", "3"))
  true_arm <- function(p) tapply(p, factor(cc_bins$arm, levels = rownames(ac)), stats::median)
  expect_lt(max(abs(ac[, "1"] - true_arm(cc_prof$tumour))), 0.2)
  expect_lt(max(abs(ac[, "2"] - true_arm(cc_prof$normal))), 0.2)
  expect_lt(max(abs(ac[, "3"] - true_arm(cc_prof$sub))), 0.2)
  w <- md$windows; cons <- md$samples$all$consensus
  true_win <- function(p) vapply(seq_len(nrow(w)), function(i)
    stats::median(p[cc_bins$chr == w$chr[i] & cc_bins$start >= w$start[i] & cc_bins$end <= w$end[i]]), 0)
  expect_lt(max(abs(cons[, "1"] - true_win(cc_prof$tumour))), 0.3)
  expect_lt(max(abs(cons[, "3"] - true_win(cc_prof$sub))), 0.3)
  # the median levels: about 2 for the normal clone, mean copy of the profile for the others
  lv <- md$samples$all$clones$level
  expect_equal(lv, c(mean(cc_prof$tumour), mean(cc_prof$normal), mean(cc_prof$sub)), tolerance = 0.02)
})

# ---------- 2. G2, S phase, low depth, A status ----------
test_that("G2 cells join their clone as core cells; S-flagged, low-depth and A-status cells are assigned but not core", {
  b <- cc_bins; p <- cc_prof
  sce <- clone_sce(b, list(
    clone_cells(b, p$normal, 60, "normal", seed = 1), clone_cells(b, p$tumour, 80, "tumour", seed = 2),
    clone_cells(b, p$sub, 30, "sub", seed = 3),
    clone_cells(b, p$tumour, 20, "tumour_G2", seed = 4, mult = 2),                                     # doubled cells
    clone_cells(b, p$tumour, 15, "tumour_S", seed = 5, mult = 1.5, s_phase = TRUE, s_wave = 0.4),      # S-flagged
    clone_cells(b, p$tumour, 10, "tumour_low", seed = 11, low_depth = TRUE),                           # low depth
    clone_cells(b, p$normal, 10, "normal_A", seed = 12, A_status = "high")))                          # A not "ok"
  out <- cc_run(sce)
  base <- sub("_.*$", "", sce$truth)                         # tumour_G2 -> tumour, normal_A -> normal, ...
  expect_equal(clone_ari(base, out$subclone), 1)              # three clones, every cell with its clone
  expect_false(any(out$subclone == 0L))
  expect_true(all(out$subclone[base == "tumour"] == out$subclone[1 + 60]))
  # core: the G1 and the G2 cells; not the S-flagged, low-depth or A-status cells (FALSE, not NA)
  core_exp <- sce$truth %in% c("normal", "tumour", "sub", "tumour_G2")
  expect_identical(out$subclone_core, core_exp)
  # the G2 cells shaped the tumour clone: 100 core cells (80 G1 + 20 G2) of 125 cells; its level stays the G1 level
  cl <- cc_md(out)$clones
  k_t <- out$subclone[61]
  expect_identical(cl$cells[cl$clone == k_t], 125L)
  expect_identical(cl$core_cells[cl$clone == k_t], 100L)
  expect_equal(cc_md(out)$samples$all$clones$level[k_t], mean(p$tumour), tolerance = 0.02)
  # the normal clone has 70 cells, 60 of them core
  k_n <- out$subclone[1]
  expect_identical(cl$cells[cl$clone == k_n], 70L)
  expect_identical(cl$core_cells[cl$clone == k_n], 60L)
  # the core counts in the metadata of the sample
  expect_identical(cc_md(out)$samples$all$called, 225L)
  expect_identical(cc_md(out)$samples$all$core, 190L)
})

# ---------- 3. what must not split ----------
test_that("one normal population is one clone", {
  sce <- clone_sce(cc_bins, list(clone_cells(cc_bins, cc_prof$normal, 100, "normal", seed = 1)))
  out <- cc_run(sce)
  expect_identical(out$subclone, rep(1L, 100))
  sp <- cc_md(out)$samples$all$splits
  expect_equal(nrow(sp), 1L)                                   # one split tried, none accepted
  expect_false(sp$accepted)
  expect_identical(cc_md(out)$clones$cells, 100L)
})

test_that("a subclone of fewer than min_size core cells is not a clone; one of at least min_size is", {
  mk <- function(n_sub) clone_sce(cc_bins, list(clone_cells(cc_bins, cc_prof$normal, 60, "normal", seed = 1),
                                                clone_cells(cc_bins, cc_prof$tumour, 80, "tumour", seed = 2),
                                                clone_cells(cc_bins, cc_prof$sub, n_sub, "sub", seed = 3)))
  s8 <- mk(8); o8 <- cc_run(s8)
  expect_identical(sort(unique(o8$subclone)), 1:2)
  # the 8 subclone cells stay with the tumour cells (their nearest clone)
  expect_true(all(o8$subclone[s8$truth %in% c("tumour", "sub")] == 1L))
  expect_true(all(o8$subclone[s8$truth == "normal"] == 2L))
  # 12 cells (>= min_size = 10): three clones
  s12 <- mk(12); o12 <- cc_run(s12)
  expect_equal(clone_ari(s12$truth, o12$subclone), 1)
  expect_identical(sort(unique(o12$subclone)), 1:3)
  # and min_size = 13 removes it again
  o13 <- cc_run(s12, min_size = 13)
  expect_identical(sort(unique(o13$subclone)), 1:2)
  expect_identical(cc_md(o13)$parameters$min_size, 13L)
})

test_that("a focal event shorter than min_extent in half the cells does not split; a 20-Mb event does", {
  mk <- function(len) {
    pf <- clone_profile(cc_bins, regions = list(list(chr = "3", start = 100e6 + 1, end = 100e6 + len, copy = 4)))
    clone_sce(cc_bins, list(clone_cells(cc_bins, cc_prof$normal, 50, "normal", seed = 1),
                            clone_cells(cc_bins, pf, 50, "focal", seed = 2)))
  }
  s5 <- mk(5e6); o5 <- cc_run(s5)
  expect_identical(o5$subclone, rep(1L, 100))
  expect_true(all(o5$subclone_core))
  # the same event over 20 Mb is a clone
  s20 <- mk(20e6); o20 <- cc_run(s20)
  expect_equal(clone_ari(s20$truth, o20$subclone), 1)
  expect_identical(sort(unique(o20$subclone)), 1:2)
})

test_that("a continuum of copies across cells on one arm is not split (extent and valley rules)", {
  # copy of 1q uniform between 2 and 3: the halves of any cut differ by about 0.5 copies (< delta): one clone
  o23 <- cc_run(cc_continuum(cc_bins, 2, 3))
  expect_identical(o23$subclone, rep(1L, 100))
  # between 1.5 and 3.5: cuts pass the extent rule, but the cells fill the space between the two consensus profiles
  o15 <- cc_run(cc_continuum(cc_bins, 1.5, 3.5))
  expect_identical(o15$subclone, rep(1L, 100))
  sp <- cc_md(o15)$samples$all$splits
  expect_equal(nrow(sp), 1L)
  expect_false(sp$accepted)
  expect_gt(sp$n_ext_pass, 0)                                  # the extent rule alone would split ...
  expect_identical(sp$n_valley_fail, sp$n_ext_pass)            # ... the valley rule rejects every such cut
  expect_identical(sp$n_tight_fail, 0L)
  # without the valley rule the continuum is cut in two
  ov <- cc_run(cc_continuum(cc_bins, 1.5, 3.5), valley_max = 100)
  expect_identical(sort(unique(ov$subclone)), 1:2)
  expect_true(cc_md(ov)$samples$all$splits$accepted[1])
})

# ---------- 4. garbled and uncalled cells ----------
test_that("garbled cells that fit no clone get clone 0; cells without a call get NA in every column", {
  b <- cc_bins; p <- cc_prof
  sce <- clone_sce(b, list(
    clone_cells(b, p$normal, 60, "normal", seed = 1), clone_cells(b, p$tumour, 80, "tumour", seed = 2),
    clone_cells(b, p$sub, 30, "sub", seed = 3),
    clone_cells(b, p$normal, 10, "garbled", seed = 6, garble = 1, low_depth = TRUE),
    clone_cells(b, p$tumour, 5, "uncalled", seed = 7, called = FALSE)))
  out <- cc_run(sce)
  cd <- cc_cd(out)
  unc <- sce$truth == "uncalled"; gar <- sce$truth == "garbled"; g1 <- sce$truth %in% c("normal", "tumour", "sub")
  # no call: NA in all five columns
  for (nm in cc_cols()) expect_true(all(is.na(cd[[nm]][unc])), info = nm)
  # the other cells: no NA
  for (nm in cc_cols()) expect_false(anyNA(cd[[nm]][!unc]), info = nm)
  # the G1 cells form the three clones; none is in clone 0
  expect_equal(clone_ari(sce$truth[g1], out$subclone[g1]), 1)
  expect_false(any(out$subclone[g1] == 0L))
  # garbled cells are not core (low depth) and are measured against their nearest clone: clone 0 exactly when the arm
  # mismatch exceeds that clone's tau_k, else the nearest clone
  expect_identical(out$subclone_core[gar], rep(FALSE, 10))
  cl <- cc_md(out)$samples$all$clones
  tk <- cl$tau_k[match(out$subclone_nearest[gar], cl$global)]
  expect_true(all(out$subclone_nearest[gar] %in% 1:3))
  expect_identical(out$subclone[gar], ifelse(out$subclone_mismatch[gar] > tk, 0L, out$subclone_nearest[gar]))
  expect_identical(out$subclone_local[gar], out$subclone[gar])  # 0 is 0 locally too, not NA
  # most garbled cells fit no clone (in this draw two of the ten happen to fit one: arm offsets of SD 1 on 12 arms)
  expect_gte(sum(out$subclone[gar] == 0L), 8)
  expect_true(all(out$subclone_mismatch[gar][out$subclone[gar] == 0L] > 0.2))
  # the counts of the sample
  s <- cc_md(out)$samples$all
  expect_identical(s$called, 180L)
  expect_identical(s$core, 170L)
  expect_identical(s$unassigned, sum(out$subclone == 0L, na.rm = TRUE))
  expect_identical(sum(cc_md(out)$clones$cells) + s$unassigned, 180L)
})

# ---------- 5. the output contract ----------
test_that("consensus_clones writes the five columns with their types and the documented metadata", {
  cd <- SummarizedExperiment::colData(cc_main)
  expect_true(all(cc_cols() %in% names(cd)))
  expect_type(cd$subclone, "integer")
  expect_type(cd$subclone_local, "integer")
  expect_type(cd$subclone_core, "logical")
  expect_type(cd$subclone_nearest, "integer")
  expect_type(cd$subclone_mismatch, "double")
  # the input columns are not touched
  expect_identical(cd[, names(SummarizedExperiment::colData(cc_ex$sce))], SummarizedExperiment::colData(cc_ex$sce))
  expect_identical(SummarizedExperiment::assay(cc_main, "copy"), SummarizedExperiment::assay(cc_ex$sce, "copy"))
  md <- cc_md(cc_main)
  expect_identical(names(S4Vectors::metadata(cc_main)$clones), "subclone")
  expect_identical(md$method, "consensus")
  expect_identical(md$by, NA_character_)                       # one sample
  expect_identical(md$parameters$min_size, 10L)
  expect_identical(md$parameters$seed, 1L)
  expect_identical(md$parameters$s_phase_core, "exclude")
  expect_equal(md$parameters$E, 15e6)
  expect_equal(md$parameters$delta, 0.6)
  # windows: inside one arm each; 6 bins, a remainder of fewer than 3 bins joins the arm's previous window
  w <- md$windows
  expect_s3_class(w, "data.frame")
  expect_identical(names(w), c("chr", "start", "end", "arm", "length", "bins"))
  expect_identical(w$chr, sub("[pq]$", "", w$arm))
  nb <- table(factor(cc_bins$arm, levels = unique(cc_bins$arm)))
  expect_equal(as.integer(table(factor(w$arm, levels = names(nb)))), as.integer(floor(nb / 6) + (nb %% 6 >= 3)))
  expect_identical(sum(w$bins), nrow(cc_bins))
  expect_true(all(w$bins >= 3 & w$bins <= 8))
  in_w <- function(i) cc_bins$chr == w$chr[i] & cc_bins$start >= w$start[i] & cc_bins$end <= w$end[i]
  expect_identical(vapply(seq_len(nrow(w)), function(i) sum(in_w(i)), 0L), w$bins)
  expect_equal(w$length, vapply(seq_len(nrow(w)), function(i) sum(cc_bins$end[in_w(i)] - cc_bins$start[in_w(i)] + 1), 0))
  # the clone table, the matching (empty for one sample) and the sample entry "all"
  expect_identical(names(md$clones), c("clone", "cells", "core_cells", "samples", "members"))
  expect_s3_class(md$matching, "data.frame")
  expect_equal(nrow(md$matching), 0L)
  expect_identical(names(md$matching), c("sample_a", "clone_a", "sample_b", "clone_b", "extent_Mb", "mean_abs_diff", "same", "matched"))
  expect_identical(names(md$samples), "all")
  s <- md$samples$all
  expect_identical(s$called, 170L); expect_identical(s$core, 170L); expect_identical(s$unassigned, 0L)
  expect_identical(names(s$clones), c("clone", "global", "cells", "core_cells", "level", "tightness", "tau_k"))
  expect_identical(s$clones$global, s$clones$clone)
  expect_true(all(s$clones$tau_k >= 0.2))                      # tau_k = max(tau, ...)
  expect_true(all(s$clones$tightness <= 0.1))
  expect_true(is.matrix(s$consensus))
  expect_identical(dim(s$consensus), c(nrow(w), 3L))
  expect_identical(colnames(s$consensus), c("1", "2", "3"))
  expect_identical(dim(s$arm_consensus), c(12L, 3L))
  expect_s3_class(s$splits, "data.frame")
  expect_true(all(c("n", "accepted", "cand", "n1", "n2", "ext_Mb", "valley", "tight", "arms") %in% names(s$splits)))
  expect_identical(sum(s$splits$accepted), 2L)                 # three clones = two accepted splits
  expect_identical(s$splits$n[1], 170L)
  expect_identical(unname(s$dissolved), c(0L, 0L))
  expect_identical(s$s_phase_core$mode, "exclude")
  # one sample: no "called separately" message, no overwrite message
  expect_false(any(grepl("called separately", cc_main_msgs)))
  expect_false(any(grepl("overwritten", cc_main_msgs)))
})

test_that("column_name sets the names of the five columns and of the metadata entry", {
  out <- cc_run(cc_ex$sce, column_name = "x")
  cd <- SummarizedExperiment::colData(out)
  expect_true(all(cc_cols("x") %in% names(cd)))
  expect_false(any(grepl("^subclone", names(cd))))
  expect_identical(names(S4Vectors::metadata(out)$clones), "x")
  expect_identical(unname(as.list(cc_cd(out, "x"))), unname(as.list(cc_cd(cc_main))))
  # a second column name adds to the metadata, the first entry stays
  both <- cc_run(out, column_name = "y")
  expect_identical(names(S4Vectors::metadata(both)$clones), c("x", "y"))
  expect_identical(both$x, out$x)
})

test_that("existing columns are overwritten with a message", {
  msgs <- testthat::capture_messages(again <- consensus_clones(cc_main))
  for (nm in cc_cols()) {
    expect_true(any(grepl(paste0("colData column ", nm, " exists and is overwritten"), msgs, fixed = TRUE)), info = nm)
  }
  expect_equal(sum(grepl("exists and is overwritten", msgs)), 5L)
  expect_identical(cc_cd(again), cc_cd(cc_main))
  # only the clone column exists (e.g. from the changepoint method): one message, the column gets the new clones
  s <- cc_ex$sce; s$subclone <- rep(0L, ncol(s))
  msgs1 <- testthat::capture_messages(o1 <- consensus_clones(s))
  expect_equal(sum(grepl("exists and is overwritten", msgs1)), 1L)
  expect_true(any(grepl("colData column subclone exists and is overwritten", msgs1, fixed = TRUE)))
  expect_identical(o1$subclone, cc_main$subclone)
})

test_that("one sample: by = FALSE and a sample column with one value give the same result as no sample column", {
  of <- cc_run(cc_ex$sce, by = FALSE)
  expect_identical(cc_cd(of), cc_cd(cc_main))
  expect_identical(cc_md(of), cc_md(cc_main))
  s <- cc_ex$sce; s$sample <- "S1"
  msgs <- testthat::capture_messages(o1 <- consensus_clones(s))
  expect_false(any(grepl("called separately", msgs)))
  expect_identical(cc_cd(o1), cc_cd(cc_main))
  expect_identical(cc_md(o1)$by, NA_character_)
  expect_identical(names(cc_md(o1)$samples), "all")
})

# ---------- 6. determinism and the random state ----------
test_that("consensus_clones is deterministic and leaves the random state of the session alone", {
  withr::local_preserve_seed()
  # two runs give the same object
  again <- cc_run(cc_ex$sce)
  expect_identical(cc_cd(again), cc_cd(cc_main))
  expect_identical(S4Vectors::metadata(again), S4Vectors::metadata(cc_main))
  # the random state is unchanged by the call ...
  set.seed(42); s0 <- get(".Random.seed", envir = globalenv())
  invisible(cc_run(cc_ex$sce))
  expect_identical(get(".Random.seed", envir = globalenv()), s0)
  # ... also with another seed, and the next random number is the one the session expected
  invisible(cc_run(cc_ex$sce, seed = 7))
  expect_identical(get(".Random.seed", envir = globalenv()), s0)
  set.seed(42); r_exp <- stats::runif(1); set.seed(42)
  invisible(cc_run(cc_ex$sce)); expect_identical(stats::runif(1), r_exp)
  # ... and stays absent when the session had none
  rm(".Random.seed", envir = globalenv())
  invisible(cc_run(cc_ex$sce))
  expect_false(exists(".Random.seed", envir = globalenv(), inherits = FALSE))
})

test_that("another seed may be given; it is recorded and the clear clones stay the same", {
  o7 <- cc_run(cc_ex$sce, seed = 7)
  expect_identical(cc_md(o7)$parameters$seed, 7L)
  expect_identical(o7$subclone, cc_main$subclone)
})

# ---------- 7. arms from the genome table ----------
test_that("rowData arm_unit with whole chromosomes does not change the result; a genome without a table uses chromosomes", {
  s <- cc_ex$sce
  SummarizedExperiment::rowData(s)$arm_unit <- SummarizedExperiment::rowData(s)$chr     # annotate_arms(by_arm = FALSE)
  o <- cc_run(s)
  expect_identical(cc_cd(o), cc_cd(cc_main))
  expect_identical(cc_md(o), cc_md(cc_main))
  expect_identical(unique(cc_md(o)$windows$arm), c("1p", "1q", "2p", "2q", "3p", "3q", "4p", "4q", "5p", "5q", "6p", "6q"))
  # no arm table: whole chromosomes are the units of the windows
  s3 <- cc_ex$sce; S4Vectors::metadata(s3)$songbird$genome <- "none"
  o3 <- cc_run(s3)
  expect_identical(unique(cc_md(o3)$windows$arm), as.character(1:6))
  expect_equal(clone_ari(cc_ex$sce$truth, o3$subclone), 1)
})

# ---------- 8. missing columns ----------
test_that("without s_phase every cell is eligible for the core, with a warning", {
  ex <- clone_example(n_s = 15)
  s <- ex$sce; s$s_phase <- NULL
  expect_warning(o <- suppressMessages(consensus_clones(s)), "no colData s_phase \\(sphase_score not run\\)")
  expect_identical(o$subclone_core, rep(TRUE, ncol(s)))         # the S cells are core now
  expect_true(all(o$subclone[ex$sce$truth == "tumour_S"] == o$subclone[ex$sce$truth == "tumour"][1]))
  expect_equal(clone_ari(sub("_S$", "", ex$sce$truth), o$subclone), 1)
  # with the column: the S-flagged cells are not core; s_phase NA counts as not FALSE (not scored: not core)
  s2 <- ex$sce; s2$s_phase[61:63] <- NA
  expect_no_warning(o2 <- cc_run(s2))
  expect_identical(o2$subclone_core, !(ex$sce$truth == "tumour_S" | seq_len(ncol(s2)) %in% 61:63))
  expect_true(all(o2$subclone[61:63] == o2$subclone[64]))       # still assigned to their clone
})

test_that("without A_status and qc_low_depth every called cell counts as ok and not low depth, without a warning", {
  b <- cc_bins; p <- cc_prof
  sce <- clone_sce(b, list(
    clone_cells(b, p$normal, 60, "normal", seed = 1), clone_cells(b, p$tumour, 80, "tumour", seed = 2),
    clone_cells(b, p$sub, 30, "sub", seed = 3),
    clone_cells(b, p$tumour, 10, "tumour_low", seed = 11, low_depth = TRUE),
    clone_cells(b, p$normal, 10, "normal_A", seed = 12, A_status = "high")))
  with_cols <- cc_run(sce)
  expect_identical(with_cols$subclone_core, sce$truth %in% c("normal", "tumour", "sub"))
  s <- sce; s$A_status <- NULL; s$qc_low_depth <- NULL
  expect_no_warning(o <- cc_run(s))
  expect_identical(o$subclone_core, rep(TRUE, ncol(s)))
  expect_equal(clone_ari(sub("_.*$", "", sce$truth), o$subclone), 1)
})

# ---------- 9. errors ----------
test_that("consensus_clones stops on a missing assay and on invalid arguments", {
  s <- cc_ex$sce
  noseg <- s; SummarizedExperiment::assays(noseg)[["segmented"]] <- NULL
  expect_identical(SummarizedExperiment::assayNames(noseg), "copy")
  expect_error(consensus_clones(noseg), "needs the assay segmented")
  nocopy <- s; SummarizedExperiment::assays(nocopy)[["copy"]] <- NULL
  expect_error(consensus_clones(nocopy), "needs the assay copy")
  for (v in list(1, 0, NA, c(10, 20), "10", Inf)) {
    expect_error(consensus_clones(s, min_size = v), "min_size must be one number >= 2", info = deparse(v))
  }
  expect_error(consensus_clones(s, delta = -1), "delta must be one number > 0")
  expect_error(consensus_clones(s, seed = NA), "seed must be one number")
  expect_error(consensus_clones(s, tau_q = 1.5), "tau_q and rough_q must lie between 0 and 1")
  expect_error(consensus_clones(s, rough_q = 2), "tau_q and rough_q must lie between 0 and 1")
  for (v in list("", c("a", "b"), 1, NULL)) {
    expect_error(consensus_clones(s, column_name = v), "column_name must be one name", info = deparse(v))
  }
  expect_error(consensus_clones(s, by = "no_such_column"), "by must be the name of a colData column")
  expect_error(consensus_clones(s, by = 3), "by must be the name of a colData column")
  expect_error(consensus_clones(s, by = c("truth", "copy_anchor")), "by must be the name of a colData column")
  expect_error(consensus_clones(s, s_phase_core = "maybe"), "should be one of")
  # too few autosomal fit bins
  few <- s; SummarizedExperiment::rowData(few)$overlap_bin_set <- seq_len(nrow(s)) <= 10
  expect_error(consensus_clones(few), "too few autosomal fit bins")
})

test_that("column_name NA is refused by the argument check, before any clustering", {
  # NA is not a name; the check of column_name should refuse it like "" (nzchar(NA) is TRUE)
  expect_error(suppressMessages(consensus_clones(cc_ex$sce, column_name = NA_character_)), "column_name must be one name")
  # logical NA too, and before any message of the clustering (the check comes first)
  msgs <- testthat::capture_messages(expect_error(consensus_clones(cc_ex$sce, column_name = NA), "column_name must be one name"))
  expect_length(msgs, 0)
})

test_that("invalid numeric arguments are refused with an error naming the argument", {
  bad <- list(min_extent = -1, run_min = 0, window = 0, valley_max = -1, tight_max = NA, tau = -0.1, max_clones = 0, n_pc = 0)
  lo <- c(min_extent = 0, run_min = 1, window = 1, valley_max = 0, tight_max = 0, tau = 0, max_clones = 1, n_pc = 1)
  strict <- c("min_extent")                       # must be > 0 (1.19.0 review); the others >= their lower bound
  for (nm in names(bad)) {
    expect_error(do.call(consensus_clones, c(list(cc_ex$sce), bad[nm])),
                 paste0("consensus_clones: ", nm, " must be one number ", if (nm %in% strict) "> " else ">= ", lo[[nm]]), fixed = TRUE, info = nm)
  }
})

# ---------- 10. S-flagged cells with a flat profile ----------
test_that("s_phase_core = 'flat' lets flat S-flagged cells into the core, not wavy ones; the default keeps all out", {
  b <- cc_bins; p <- cc_prof
  sce <- clone_sce(b, list(
    clone_cells(b, p$normal, 60, "normal", seed = 1), clone_cells(b, p$tumour, 80, "tumour", seed = 2),
    clone_cells(b, p$sub, 30, "sub", seed = 3),
    clone_cells(b, p$tumour, 12, "S_flat", seed = 8, mult = 1.5, s_phase = TRUE),                   # no waves
    clone_cells(b, p$tumour, 15, "S_wavy", seed = 5, mult = 1.5, s_phase = TRUE, s_wave = 0.4),
    clone_cells(b, p$tumour, 5, "S_flat_low", seed = 9, mult = 1.5, s_phase = TRUE, low_depth = TRUE)))
  tr <- sce$truth; base <- c(normal = "normal", tumour = "tumour", sub = "sub", S_flat = "tumour", S_wavy = "tumour",
                             S_flat_low = "tumour")[tr]
  g1 <- tr %in% c("normal", "tumour", "sub")
  # the default: no S-flagged cell in the core
  ex <- cc_run(sce)
  expect_identical(ex$subclone_core, g1)
  expect_equal(clone_ari(base, ex$subclone), 1)
  se <- cc_md(ex)$samples$all$s_phase_core
  expect_identical(se$mode, "exclude")
  expect_identical(se$flagged, 27L)                             # eligible S-flagged cells (not the low-depth ones)
  expect_identical(se$rescued, 0L)
  expect_true(is.na(se$roughness_cut))
  # "flat": the 12 flat cells join the core, the wavy and the low-depth ones do not
  msgs <- testthat::capture_messages(fl <- consensus_clones(sce, s_phase_core = "flat"))
  expect_identical(fl$subclone_core, g1 | tr == "S_flat")
  expect_equal(clone_ari(base, fl$subclone), 1)
  sf <- cc_md(fl)$samples$all$s_phase_core
  expect_identical(sf$mode, "flat")
  expect_identical(sf$flagged, 27L)
  expect_identical(sf$rescued, 12L)
  expect_true(is.finite(sf$roughness_cut) && sf$roughness_cut > 0)
  expect_identical(cc_md(fl)$parameters$s_phase_core, "flat")
  expect_true(any(grepl("(12 S-flagged cells with a flat profile in the core)", msgs, fixed = TRUE)))
  # the tumour clone has 12 more core cells
  k <- fl$subclone[61]
  expect_identical(cc_md(fl)$clones$core_cells[k], cc_md(ex)$clones$core_cells[k] + 12L)
})

# ---------- 11. no clone possible ----------
test_that("fewer than min_size core cells: a warning and clone 0 for every called cell", {
  b <- cc_bins; p <- cc_prof
  sce <- clone_sce(b, list(clone_cells(b, p$normal, 8, "normal", seed = 1),
                           clone_cells(b, p$tumour, 20, "tumour_low", seed = 2, low_depth = TRUE),
                           clone_cells(b, p$tumour, 3, "uncalled", seed = 7, called = FALSE)))
  expect_warning(o <- suppressMessages(consensus_clones(sce)),
                 "no clone: fewer than 10 core cells \\(8 core cells of 28 called\\); every called cell gets clone 0")
  called <- sce$truth != "uncalled"
  expect_identical(o$subclone, ifelse(called, 0L, NA_integer_))
  expect_identical(o$subclone_local, ifelse(called, 0L, NA_integer_))
  expect_identical(o$subclone_core, ifelse(called, FALSE, NA))
  expect_true(all(is.na(o$subclone_nearest)))
  expect_true(all(is.na(o$subclone_mismatch)))
  expect_type(o$subclone_nearest, "integer")
  md <- cc_md(o)
  expect_equal(nrow(md$clones), 0L)
  expect_identical(names(md$clones), c("clone", "cells", "core_cells", "samples", "members"))
  expect_identical(md$samples$all$called, 28L)
  expect_identical(md$samples$all$core, 8L)
  expect_identical(md$samples$all$unassigned, 28L)
  # with min_size = 5 the 8 normal cells are a clone; the low-depth tumour cells do not fit it (clone 0)
  o5 <- cc_run(sce, min_size = 5)
  expect_identical(o5$subclone, c(rep(1L, 8), rep(0L, 20), rep(NA_integer_, 3)))
  expect_identical(o5$subclone_nearest, c(rep(1L, 28), rep(NA_integer_, 3)))
})

# ---------- 12. identify_subclones ----------
test_that("identify_subclones(method = 'consensus') calls consensus_clones and passes its arguments on", {
  # 1.20.0: the default is the leiden method (test-leiden-clones.R); "consensus" runs the method of 1.19.0
  e <- suppressMessages(identify_subclones(cc_ex$sce, method = "consensus"))
  expect_identical(SummarizedExperiment::colData(e), SummarizedExperiment::colData(cc_main))
  expect_identical(S4Vectors::metadata(e), S4Vectors::metadata(cc_main))
  # min_size, seed, column_name and ... reach consensus_clones
  m40 <- suppressMessages(identify_subclones(cc_ex$sce, method = "consensus", min_size = 40, seed = 3, column_name = "cl", delta = 0.8))
  ref <- cc_run(cc_ex$sce, min_size = 40, seed = 3, column_name = "cl", delta = 0.8)
  expect_identical(SummarizedExperiment::colData(m40), SummarizedExperiment::colData(ref))
  prm <- cc_md(m40, "cl")$parameters
  expect_identical(prm$min_size, 40L); expect_identical(prm$seed, 3L); expect_equal(prm$delta, 0.8)
  # min_size 40: the subclone of 30 cells is not a clone of its own
  expect_identical(sort(unique(m40$cl)), 1:2)
  expect_true(all(m40$cl[cc_ex$sce$truth %in% c("tumour", "sub")] == 1L))
})

test_that("identify_subclones warns about the arguments of the changepoint method and stops on an unknown method", {
  expect_warning(o <- suppressMessages(identify_subclones(cc_ex$sce, method = "consensus", k = 30)),
                 "identify_subclones: k not used by the consensus method")
  expect_identical(SummarizedExperiment::colData(o), SummarizedExperiment::colData(cc_main))
  w <- testthat::capture_warnings(suppressMessages(identify_subclones(cc_ex$sce, method = "consensus", assay = "copy", res = 1, min_readCount = 0)))
  expect_length(w, 1)
  expect_match(w, "assay, res, min_readCount not used by the consensus method")
  for (m in list("Consensus", "Leiden", c("consensus", "changepoint"), 1)) {
    expect_error(identify_subclones(cc_ex$sce, method = m), "method must be \"leiden\" \\(default\\), \"consensus\" or \"changepoint\"",
                 info = deparse(m))
  }
})

test_that("method = 'inv_manhattan' (the old default of the unused argument) runs the changepoint method, with a warning", {
  sce <- cc_changepoint_sce()
  ref <- suppressMessages(identify_subclones(sce, method = "changepoint", k = 5))
  expect_warning(o <- suppressMessages(identify_subclones(sce, method = "inv_manhattan", k = 5)), "inv_manhattan.*changepoint")
  expect_identical(o$subclone, ref$subclone)
})

test_that("the changepoint method removes the columns and metadata of an earlier consensus run under the same name", {
  sce <- cc_changepoint_sce()
  r <- cc_main
  expect_true(all(cc_cols() %in% names(SummarizedExperiment::colData(r))))
  # the companion columns of a consensus run are removed when the changepoint method overwrites the clone column
  x <- sce; for (nm in cc_cols()[-1]) SummarizedExperiment::colData(x)[[nm]] <- 1L
  S4Vectors::metadata(x)$clones <- list(subclone = list(method = "consensus"), other = list(method = "consensus"))
  msgs <- testthat::capture_messages(o <- suppressWarnings(identify_subclones(x, method = "changepoint", k = 5)))
  expect_true(any(grepl("clone columns and metadata of an earlier leiden or consensus run in \"subclone\" are removed", msgs)))
  expect_false(any(cc_cols()[-1] %in% names(SummarizedExperiment::colData(o))))
  expect_null(S4Vectors::metadata(o)$clones$subclone)
  expect_identical(S4Vectors::metadata(o)$clones$other, list(method = "consensus"))   # other clone columns stay
  # without such columns no message about them
  msgs2 <- testthat::capture_messages(suppressWarnings(identify_subclones(sce, method = "changepoint", k = 5)))
  expect_false(any(grepl("are removed", msgs2)))
})

test_that("strict and whole-number argument checks (review of 1.19.0)", {
  s <- cc_ex$sce
  expect_error(consensus_clones(s, delta = 0), "consensus_clones: delta must be one number > 0", fixed = TRUE)
  expect_error(consensus_clones(s, min_extent = 0), "consensus_clones: min_extent must be one number > 0", fixed = TRUE)
  for (nm in c("min_size", "run_min", "window", "max_clones", "n_pc")) {
    expect_error(do.call(consensus_clones, c(list(s), stats::setNames(list(12.5), nm))), paste0(nm, " must be one number >= "), info = nm)
    expect_error(do.call(consensus_clones, c(list(s), stats::setNames(list(12.5), nm))), "a whole number", info = nm)
  }
  expect_error(consensus_clones(s, seed = 1.5), "seed must be one number .*a whole number")
  expect_error(consensus_clones(s, seed = 1e10), "seed must be one number .*a whole number")
})

test_that("a large seed does not overflow (seed x 1000 + split number is wrapped into the integer range)", {
  o <- cc_run(cc_ex$sce, seed = 20261202)
  expect_identical(o$subclone, cc_main$subclone)
  expect_identical(cc_md(o)$parameters$seed, 20261202L)
  expect_identical(Songbird:::cc_seed(1L, 0L), 1000L)                     # the prototype's seeds for seed = 1
  expect_identical(Songbird:::cc_seed(1L, 5L), 1005L)
  s <- Songbird:::cc_seed(20261202L, 3L)
  expect_true(is.integer(s) && !is.na(s))
  expect_identical(s, as.integer((20261202 * 1000 + 3) %% .Machine$integer.max))
})

test_that("an object without rowData arm_excluded runs (every bin of overlap_bin_set is used); without overlap_bin_set it stops clearly", {
  x <- cc_ex$sce; SummarizedExperiment::rowData(x)$arm_excluded <- NULL
  o <- cc_run(x)
  expect_identical(o$subclone, cc_main$subclone)
  expect_identical(cc_md(o)$windows, cc_md(cc_main)$windows)
  y <- cc_ex$sce; SummarizedExperiment::rowData(y)$overlap_bin_set <- NULL
  expect_error(consensus_clones(y), "needs rowData overlap_bin_set.*method = \"changepoint\"")
  expect_error(suppressMessages(identify_subclones(y)), "needs rowData overlap_bin_set")
})

test_that("arms without data neither agree nor differ: the arm mismatch is taken over the arms a cell has", {
  # unit: a weighted share over the finite rows, per column; columns without NA divide by the whole weight
  x <- cbind(c(1, 0, NA, 0), c(1, 0, 0, 0), c(NA, NA, NA, NA))
  expect_equal(Songbird:::cc_wmean(x, c(1, 1, 2, 1)), c(1 / 3, 1 / 5, NA))
  expect_equal(Songbird:::cc_wmean(x[, 2, drop = FALSE], c(1, 1, 2, 1)), 1 / 5)
  # a low-depth cell observed only on 1p, 4q and 6p, with 5 copies on 4q (no clone has them): 4q is about 40% of what the
  # cell shows, so it fits no clone; over the whole genome 4q would be about 12%, below the limit of the normal clone
  b <- cc_bins
  odd <- clone_cells(b, clone_profile(b, arms = c("4q" = 5)), 3, "odd", seed = 21, low_depth = TRUE)
  keep <- b$arm %in% c("1p", "4q", "6p")
  odd$copy[!keep, ] <- NA
  sce <- clone_sce(b, list(clone_cells(b, cc_prof$normal, 60, "normal", seed = 1), clone_cells(b, cc_prof$tumour, 80, "tumour", seed = 2), odd))
  o <- cc_run(sce)
  i <- o$truth == "odd"
  arms <- cc_md(o)$samples$all$arm_consensus
  alen <- tapply(b$end - b$start + 1, factor(b$arm, levels = rownames(arms)), sum)
  share <- alen[["4q"]] / sum(alen[c("1p", "4q", "6p")])
  expect_gt(share, 0.35)
  expect_equal(o$subclone_mismatch[i], rep(share, 3), tolerance = 0.02)
  expect_identical(o$subclone[i], rep(0L, 3))
  # the other cells are not touched by the NA of these cells
  expect_identical(o$subclone[!i], cc_run(sce[, !i])$subclone)
})

test_that("identify_subclones(method = 'changepoint') runs the method of 1.18.0", {
  withr::local_preserve_seed()
  sce <- cc_changepoint_sce()
  expect_identical(sce$ploidy_source[14], "too_shallow")
  expect_message(out <- identify_subclones(sce, method = "changepoint", k = 5), "1 of 14 cells have no value")
  # the two groups, NA for the cell without a call; min_size 5 (default) keeps the group of 6 cells
  expect_true(is.na(out$subclone[14]))
  expect_length(unique(out$subclone[1:7]), 1)
  expect_length(unique(out$subclone[8:13]), 1)
  expect_false(out$subclone[1] == out$subclone[8])
  expect_false(any(out$subclone[1:13] == 0))
  # the changepoint matrix is stored; none of the columns or metadata of the consensus method is written
  expect_true("copy_changepoint" %in% SingleCellExperiment::reducedDimNames(out))
  expect_false(any(cc_cols()[-1] %in% names(SummarizedExperiment::colData(out))))
  expect_null(S4Vectors::metadata(out)$clones)
  # min_size is passed on: 7 puts the group of 6 cells in cluster 0
  o7 <- suppressMessages(identify_subclones(sce, method = "changepoint", k = 5, min_size = 7))
  expect_true(all(o7$subclone[8:13] == 0))
  expect_identical(o7$subclone[1:7], out$subclone[1:7])
  # the default seed is 1234 (set.seed: the random state after the call is the one of seed = 1234, not of seed = 1)
  run_state <- function(...) { set.seed(99); invisible(suppressMessages(identify_subclones(sce, method = "changepoint", k = 5, ...)))
    get(".Random.seed", envir = globalenv()) }
  st_default <- run_state()
  expect_identical(st_default, run_state(seed = 1234))
  expect_false(identical(st_default, run_state(seed = 1)))
  # arguments of consensus_clones are an error with this method
  expect_error(identify_subclones(sce, method = "changepoint", k = 5, delta = 0.8), "arguments in ... are only used by the leiden and consensus methods")
  # an existing column: the warning of 1.18.0
  expect_warning(suppressMessages(identify_subclones(out, method = "changepoint", k = 5)), "Column subclone already exists")
})

# ---------- 13. boundaries of the rules, the clean-up and the remaining paths (added after the first test round) ----------
test_that("the extent rule is >= min_extent: a 14-Mb event that reaches 5 windows (15 Mb) splits at the default, not at 15 Mb + 1", {
  pf <- clone_profile(cc_bins, regions = list(list(chr = "3", start = 100e6 + 1, end = 114e6, copy = 4)))
  sce <- clone_sce(cc_bins, list(clone_cells(cc_bins, cc_prof$normal, 50, "normal", seed = 1),
                                 clone_cells(cc_bins, pf, 50, "focal", seed = 2)))
  o <- cc_run(sce)
  expect_identical(sort(unique(o$subclone)), 1:2)
  expect_equal(clone_ari(sce$truth, o$subclone), 1)
  sp <- cc_md(o)$samples$all$splits
  expect_true(sp$accepted[1])
  expect_equal(sp$ext_Mb[1], 15)                               # exactly min_extent: 5 windows of 3 Mb
  # one bp more: no candidate passes the extent rule, one clone
  o1 <- cc_run(sce, min_extent = 15e6 + 1)
  expect_identical(o1$subclone, rep(1L, 100))
  sp1 <- cc_md(o1)$samples$all$splits
  expect_equal(nrow(sp1), 1L)
  expect_false(sp1$accepted)
  expect_equal(sp1$ext_Mb, 15)                                 # the largest extent seen, just below the new limit
  expect_equal(sp1$n_ext_pass, 0)
})

test_that("clones whose consensus profiles do not differ over min_extent are merged after the divisive step", {
  # A normal (60 cells); B gain of 1q (30); C gain of 1q and 10 Mb of 3q at copy 4 (15). The divisive step splits C off
  # first (largest extent), then cuts A in two (ties of extent go to the more balanced split); merging rejoins the two
  # parts of A and puts C with B (3 windows = 9 Mb apart, < min_extent)
  pB <- clone_profile(cc_bins, arms = c("1q" = 3))
  pC <- clone_profile(cc_bins, arms = c("1q" = 3), regions = list(list(chr = "3", start = 100e6 + 1, end = 110e6, copy = 4)))
  sce <- clone_sce(cc_bins, list(clone_cells(cc_bins, cc_prof$normal, 60, "A", seed = 1), clone_cells(cc_bins, pB, 30, "B", seed = 2),
                                 clone_cells(cc_bins, pC, 15, "C", seed = 3)))
  o <- cc_run(sce)
  s <- cc_md(o)$samples$all
  expect_identical(sum(s$splits$accepted), 3L)                 # four groups after the divisive step ...
  expect_identical(sort(unique(o$subclone)), 1:2)              # ... two clones after merging
  expect_equal(clone_ari(c(A = "A", B = "BC", C = "BC")[sce$truth], o$subclone), 1)
  expect_identical(s$clones$core_cells, c(60L, 45L))
  mg <- s$merges
  expect_s3_class(mg, "data.frame")
  expect_identical(names(mg), c("merged", "sizes", "ext_Mb"))
  expect_equal(nrow(mg), 2L)
  expect_true(all(grepl("^[0-9]+\\+[0-9]+$", mg$merged)))
  expect_true(all(mg$ext_Mb < 15))
  sz <- lapply(strsplit(mg$sizes, "+", fixed = TRUE), function(v) sort(as.integer(v)))
  bc <- which(vapply(sz, identical, TRUE, c(15L, 30L)))
  expect_length(bc, 1)
  expect_equal(mg$ext_Mb[bc], 9)
  expect_identical(sum(unlist(sz[-bc])), 60L)                  # the other merge rejoins the 60 normal cells
})

test_that("cc_merge merges groups whose consensus profiles do not differ and leaves groups that differ", {
  P <- list(W = 6L, delta = 0.6, run_min = 3L, E = 15e6, s_phase_core = "exclude", rough_q = 0.9)
  prep <- function(sce) Songbird:::cc_prep(sce, P, Songbird:::cc_rows(sce, P), seq_len(ncol(sce)))
  # one population cut in two by hand: one merge, 0 Mb apart
  D <- prep(clone_sce(cc_bins, list(clone_cells(cc_bins, cc_prof$normal, 100, "normal", seed = 1))))
  mg <- Songbird:::cc_merge(rep(1:2, 50), 1:100, D, P)
  expect_identical(mg$lab, rep(1L, 100))
  expect_equal(mg$log, data.frame(merged = "1+2", sizes = "50+50", ext_Mb = 0))
  # three parts: two merges, the last one with the merged group
  mg3 <- Songbird:::cc_merge(rep(1:3, length.out = 100), 1:100, D, P)
  expect_identical(mg3$lab, rep(1L, 100))
  expect_equal(nrow(mg3$log), 2L)
  expect_identical(mg3$log$sizes[2], "67+33")
  # normal and tumour: nothing to merge, the labels stay
  D2 <- prep(clone_sce(cc_bins, list(clone_cells(cc_bins, cc_prof$normal, 40, "normal", seed = 1),
                                     clone_cells(cc_bins, cc_prof$tumour, 40, "tumour", seed = 2))))
  lab <- rep(1:2, each = 40)
  m2 <- Songbird:::cc_merge(lab, 1:80, D2, P)
  expect_identical(m2$lab, lab)
  expect_null(m2$log)
})

test_that("the sample entry keeps splits and merges also when they are NULL; dissolved has the elements small and loose", {
  s <- cc_md(cc_main)$samples$all
  expect_true(all(c("splits", "merges", "dissolved") %in% names(s)))
  expect_null(s$merges)                                        # nothing merged in the standard sample
  expect_identical(names(s$dissolved), c("small", "loose"))
  # 15 cells: clustered (>= min_size) but too few to split (< 2 x min_size): no split tried, nothing merged
  o <- cc_run(clone_sce(cc_bins, list(clone_cells(cc_bins, cc_prof$normal, 15, "normal", seed = 1))))
  s15 <- cc_md(o)$samples$all
  expect_true(all(c("splits", "merges") %in% names(s15)))
  expect_null(s15$splits)
  expect_null(s15$merges)
  expect_identical(s15$dissolved, c(small = 0L, loose = 0L))
  expect_identical(o$subclone, rep(1L, 15))
})

test_that("the tightness rule is decisive: garbled tumour cells (all core) are not split off at tight_max 0.1, they are at 100", {
  sce <- clone_sce(cc_bins, list(clone_cells(cc_bins, cc_prof$normal, 60, "normal", seed = 1),
                                 clone_cells(cc_bins, cc_prof$tumour, 30, "tumour", seed = 2, garble = 0.5)))
  o <- cc_run(sce)
  expect_identical(o$subclone, rep(1L, 90))
  expect_identical(o$subclone_core, rep(TRUE, 90))             # the whole group is one (tight) clone: nothing dissolved
  s <- cc_md(o)$samples$all
  expect_identical(s$dissolved, c(small = 0L, loose = 0L))
  sp <- s$splits
  expect_equal(nrow(sp), 1L)
  expect_false(sp$accepted)
  expect_gt(sp$n_tight_fail, 0)
  expect_lt(sp$n_valley_fail, sp$n_ext_pass)                   # some cuts pass extent and valley: only tightness rejects them
  # without the tightness rule the tumour cells are a clone
  o100 <- cc_run(sce, tight_max = 100)
  expect_identical(sort(unique(o100$subclone)), 1:2)
  expect_true(cc_md(o100)$samples$all$splits$accepted[1])
  expect_true(all(o100$subclone[sce$truth == "normal"] == 1L))
  expect_gte(sum(o100$subclone[sce$truth == "tumour"] == 2L), 29)
})

test_that("a loose clone (median arm mismatch above tight_max) is dissolved; its cells are assigned like non-core cells", {
  # the split checks the tightness of the smaller half only: the tight normal half (30) is split off, the larger garbled
  # tumour half (60) becomes a loose clone and is dissolved
  sce <- clone_sce(cc_bins, list(clone_cells(cc_bins, cc_prof$normal, 30, "normal", seed = 1),
                                 clone_cells(cc_bins, cc_prof$tumour, 60, "tumour", seed = 2, garble = 0.35)))
  o <- cc_run(sce)
  s <- cc_md(o)$samples$all
  expect_true(s$splits$accepted[1])
  expect_identical(s$dissolved, c(small = 0L, loose = 60L))
  expect_identical(o$subclone_core, sce$truth == "normal")
  expect_equal(nrow(s$clones), 1L)
  expect_true(all(s$clones$tightness <= 0.1))
  tum <- sce$truth == "tumour"
  expect_true(all(o$subclone[!tum] == 1L))
  expect_true(all(o$subclone[tum] %in% c(0L, 1L)))
  expect_gte(sum(o$subclone[tum] == 0L), 50)
  # the dissolved cells: clone 0 exactly when the mismatch to the remaining clone exceeds its tau_k
  expect_identical(o$subclone[tum], ifelse(o$subclone_mismatch[tum] > s$clones$tau_k, 0L, 1L))
  expect_identical(s$unassigned, sum(o$subclone == 0L))
})

test_that("a sample whose only clone is loose: every cell gets clone 0, and the sample entry keeps the splits and the dissolved counts", {
  # 30 normal + 60 garbled tumour cells (garble 0.5): no split passes the valley rule, the one group is loose (median
  # mismatch 0.13) and is dissolved; no clone is left
  sce <- clone_sce(cc_bins, list(clone_cells(cc_bins, cc_prof$normal, 30, "normal", seed = 1),
                                 clone_cells(cc_bins, cc_prof$tumour, 60, "tumour", seed = 2, garble = 0.5)))
  expect_warning(o <- suppressMessages(consensus_clones(sce)), "every called cell gets clone 0")
  expect_identical(o$subclone, rep(0L, 90))
  s <- cc_md(o)$samples$all
  # documented like any other run: the split tried (rejected) and the 90 cells of the dissolved loose clone
  expect_true(all(c("splits", "merges", "dissolved") %in% names(s)))
  expect_equal(nrow(s$splits), 1L)
  expect_false(isTRUE(s$splits$accepted[1]))
  expect_identical(s$dissolved, c(small = 0L, loose = 90L))
})

test_that("tau_k of each clone is max(tau, the tau_q quantile of the arm mismatch of its own core cells)", {
  b <- cc_bins; p <- cc_prof
  sce <- clone_sce(b, list(
    clone_cells(b, p$normal, 60, "normal", seed = 1), clone_cells(b, p$tumour, 80, "tumour", seed = 2),
    clone_cells(b, p$sub, 30, "sub", seed = 3),
    clone_cells(b, p$normal, 10, "garbled_core", seed = 6, garble = 1),                  # core cells with a high mismatch
    clone_cells(b, p$normal, 10, "garbled_low", seed = 16, garble = 1, low_depth = TRUE)))  # non-core, high mismatch
  tk_exp <- function(o, tau, tau_q) {
    cd <- SummarizedExperiment::colData(o); cl <- cc_md(o)$samples$all$clones
    vapply(cl$clone, function(k) max(tau, stats::quantile(cd$subclone_mismatch[cd$subclone_local %in% k & cd$subclone_core %in% TRUE],
                                                          tau_q, names = FALSE)), 0)
  }
  o <- cc_run(sce)
  cl <- cc_md(o)$samples$all$clones
  expect_equal(cl$tau_k, tk_exp(o, 0.2, 0.95))
  expect_true(any(cl$tau_k > 0.2))                              # the quantile, not tau, sets at least one threshold
  # the non-core cells do not enter: with them every threshold would be higher
  cd <- SummarizedExperiment::colData(o)
  tk_all <- vapply(cl$clone, function(k) max(0.2, stats::quantile(cd$subclone_mismatch[cd$subclone_nearest %in% k], 0.95, names = FALSE)), 0)
  expect_true(all(tk_all > cl$tau_k))
  # tau and tau_q reach the thresholds
  o2 <- cc_run(sce, tau = 0, tau_q = 1)
  cl2 <- cc_md(o2)$samples$all$clones
  expect_equal(cl2$tau_k, tk_exp(o2, 0, 1))
  expect_true(all(cl2$tau_k > 0.2))                             # every clone has a garbled core cell
  o3 <- cc_run(sce, tau = 0.9)
  expect_equal(cc_md(o3)$samples$all$clones$tau_k, rep(0.9, 3))
})

test_that("the seed reaches the 2-means splits: seeds 1 and 7 give different split logs and the same clones", {
  sp1 <- cc_md(cc_main)$samples$all$splits
  o7 <- cc_run(cc_ex$sce, seed = 7)
  sp7 <- cc_md(o7)$samples$all$splits
  expect_false(identical(sp1, sp7))
  # the difference is which half of a 2-means split is half 1 (and the order of the later steps), not the halves
  a1 <- sp1[sp1$accepted, ]; a7 <- sp7[sp7$accepted, ]
  expect_identical(pmin(a1$n1, a1$n2), pmin(a7$n1, a7$n2))
  expect_identical(a1$ext_Mb, a7$ext_Mb)
  expect_identical(o7$subclone, cc_main$subclone)
})

test_that("known limit: garbled CORE cells keep a clone; they are not sent to clone 0 (?consensus_clones, Limits)", {
  # Limits: "Core cells keep their clone: a garbled core cell (arms that fit no clone) is not sent to clone 0."
  # This documents the current behaviour; it is not a statement that it is right.
  b <- cc_bins; p <- cc_prof
  sce <- clone_sce(b, list(
    clone_cells(b, p$normal, 60, "normal", seed = 1), clone_cells(b, p$tumour, 80, "tumour", seed = 2),
    clone_cells(b, p$sub, 30, "sub", seed = 3),
    clone_cells(b, p$normal, 10, "garbled", seed = 6, garble = 1)))   # low_depth FALSE, A ok, not S: core
  o <- cc_run(sce)
  gar <- sce$truth == "garbled"
  expect_equal(clone_ari(sce$truth[!gar], o$subclone[!gar]), 1)
  expect_identical(o$subclone_core, rep(TRUE, 180))
  expect_true(all(o$subclone[gar] %in% 1:3))                    # no garbled core cell in clone 0
  expect_identical(o$subclone[gar], o$subclone_nearest[gar])
  expect_identical(cc_md(o)$samples$all$unassigned, 0L)
  # as non-core cells most of them would fit no clone: their mismatch exceeds the tau_k of their clone
  cl <- cc_md(o)$samples$all$clones
  tk <- cl$tau_k[match(o$subclone[gar], cl$global)]
  expect_gte(sum(o$subclone_mismatch[gar] > tk), 8)
})

test_that("one sample: the tumour clones do not depend on the number of normal cells (60 or 300)", {
  e300 <- clone_example(n_normal = 300)
  o300 <- cc_run(e300$sce)
  t60 <- cc_ex$sce$truth != "normal"; t300 <- e300$sce$truth != "normal"
  # the same tumour and subclone cells in both objects
  expect_identical(unname(SummarizedExperiment::assay(e300$sce, "segmented")[, t300, drop = FALSE]),
                   unname(SummarizedExperiment::assay(cc_ex$sce, "segmented")[, t60, drop = FALSE]))
  expect_equal(clone_ari(cc_main$subclone[t60], o300$subclone[t300]), 1)
  expect_identical(length(unique(o300$subclone)), length(unique(cc_main$subclone)))
  expect_equal(clone_ari(e300$sce$truth, o300$subclone), 1)
  expect_false(any(o300$subclone == 0L))
})

test_that("reads per copy: other anchors use median(segmented / copy); a called cell without a usable level is left out", {
  # the tumour cells: copy_anchor "peak", no scale_rpcn, 100 reads per copy (the others 50)
  s <- cc_ex$sce; tum <- which(s$truth == "tumour")
  SG <- SummarizedExperiment::assay(s, "segmented"); SG[, tum] <- SG[, tum] * 2
  SummarizedExperiment::assay(s, "segmented") <- SG
  s$copy_anchor[tum] <- "peak"; s$scale_rpcn[tum] <- NA
  o <- cc_run(s)
  expect_identical(o$subclone, cc_main$subclone)
  expect_identical(o$subclone_core, rep(TRUE, 170))
  # the level of the tumour clone = median over its cells of mean(segmented / median(segmented / copy, bins with copy >= 1))
  CP <- SummarizedExperiment::assay(s, "copy")
  lev <- vapply(tum, function(j) { ok <- CP[, j] >= 1 & SG[, j] > 1e-3; mean(SG[, j] / stats::median(SG[ok, j] / CP[ok, j])) }, 0)
  cl <- cc_md(o)$samples$all$clones
  expect_equal(cl$level[cl$clone == o$subclone[tum[1]]], stats::median(lev))
  expect_equal(stats::median(lev), mean(cc_prof$tumour), tolerance = 0.01)
  # scale_rpcn counts only for copy_anchor "excess": a stale value of a "peak" cell is ignored
  s2 <- s; s2$scale_rpcn[tum] <- 50
  o2 <- cc_run(s2)
  expect_identical(cc_cd(o2), cc_cd(o))
  expect_identical(cc_md(o2), cc_md(o))
  # without the column scale_rpcn every cell uses the fallback: the same clones
  s3 <- cc_ex$sce; s3$scale_rpcn <- NULL
  expect_identical(cc_run(s3)$subclone, cc_main$subclone)
  # a called cell (copy_anchor "excess", copy calls) whose segmented values are all 0: level 0, left out with a message
  s4 <- clone_sce(cc_bins, list(clone_cells(cc_bins, cc_prof$normal, 60, "normal", seed = 1),
                                clone_cells(cc_bins, cc_prof$tumour, 80, "tumour", seed = 2),
                                clone_cells(cc_bins, cc_prof$sub, 30, "sub", seed = 3),
                                clone_cells(cc_bins, cc_prof$tumour, 1, "level0", seed = 9)))
  SG4 <- SummarizedExperiment::assay(s4, "segmented"); SG4[, 171] <- 0; SummarizedExperiment::assay(s4, "segmented") <- SG4
  msgs <- testthat::capture_messages(o4 <- consensus_clones(s4))
  expect_true(any(grepl("consensus_clones: 1 called cell(s) without a usable level are left out (NA)", msgs, fixed = TRUE)))
  for (nm in cc_cols()) expect_true(is.na(cc_cd(o4)[[nm]][171]), info = nm)
  expect_identical(o4$subclone[1:170], cc_main$subclone)
  expect_identical(cc_md(o4)$samples$all$called, 170L)
})

test_that("bins with arm_excluded TRUE or overlap_bin_set FALSE are not in the windows and do not shape the clones", {
  s <- cc_ex$sce; rd <- SummarizedExperiment::rowData(s)
  ex6p <- cc_bins$arm == "6p"                                         # an excluded arm
  ex2q <- seq_len(nrow(cc_bins)) %in% which(cc_bins$arm == "2q")[1:20] # 20 bins outside the fit set
  rd$arm_excluded[ex6p] <- TRUE; rd$overlap_bin_set[ex2q] <- FALSE
  SummarizedExperiment::rowData(s) <- rd
  # copy 5 in the left-out bins of 30 of the 60 normal cells: it would split the normal cells if it were used
  out <- ex6p | ex2q; gar <- which(s$truth == "normal")[1:30]
  CP <- SummarizedExperiment::assay(s, "copy"); SG <- SummarizedExperiment::assay(s, "segmented")
  CP[out, gar] <- 5; SG[out, gar] <- 250
  SummarizedExperiment::assay(s, "copy") <- CP; SummarizedExperiment::assay(s, "segmented") <- SG
  o <- cc_run(s)
  md <- cc_md(o)
  w <- md$windows
  expect_identical(sum(w$bins), sum(!out))                       # the windows hold exactly the kept bins
  expect_false("6p" %in% w$arm)
  expect_false("6p" %in% rownames(md$samples$all$arm_consensus))
  expect_gt(min(w$start[w$arm == "2q"]), max(cc_bins$end[ex2q]))  # 2q starts after the left-out bins
  expect_identical(sort(unique(o$subclone)), 1:3)
  expect_equal(clone_ari(s$truth, o$subclone), 1)
  # the same object with every bin kept: the normal cells split
  s2 <- s; rd2 <- rd; rd2$arm_excluded <- FALSE; rd2$overlap_bin_set <- TRUE
  SummarizedExperiment::rowData(s2) <- rd2
  expect_identical(length(unique(cc_run(s2)$subclone)), 4L)
})
