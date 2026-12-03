# consensus_clones() with several samples in one object (1.19.0): the argument by, the calling of each sample from its
# own cells, and the matching of the clones of different samples (complete linkage, at most one clone per sample,
# closest pairs first). Synthetic objects of helper-clones.R only (500-kb bins on chromosomes 1-6 of hg38).

cs_bins <- clone_bins()
cs_prof <- list(normal = clone_profile(cs_bins),
                tumour = clone_profile(cs_bins, arms = c("1q" = 3, "2p" = 1, "3q" = 3, "5p" = 4)),
                sub = clone_profile(cs_bins, arms = c("1q" = 3, "2p" = 1, "3q" = 3, "5p" = 4, "4q" = 3, "6p" = 1)))
cs_cols <- c("subclone", "subclone_local", "subclone_core", "subclone_nearest", "subclone_mismatch")

# S1 = n1 normal cells (+ s1_garbled normal cells with garbled arms that pass QC, as in a real normal sample);
# S2 = n2_normal normal, 80 tumour and 30 subclone cells, then the groups of s2_extra. The seeds of S2 are fixed, so the
# cells of S2 are the same whatever S1 holds.
cs_two <- function(n1 = 60, s1_garbled = 0, n2_normal = 40, s2_extra = list()) {
  s1 <- list(clone_cells(cs_bins, cs_prof$normal, n1, "normal", seed = 11))
  if (s1_garbled > 0) s1 <- c(s1, list(clone_cells(cs_bins, cs_prof$normal, s1_garbled, "garbled", seed = 12, garble = 1)))
  s2 <- c(list(clone_cells(cs_bins, cs_prof$normal, n2_normal, "normal", seed = 21),
               clone_cells(cs_bins, cs_prof$tumour, 80, "tumour", seed = 22),
               clone_cells(cs_bins, cs_prof$sub, 30, "sub", seed = 23)), s2_extra)
  clone_sce(cs_bins, c(s1, s2), sample = c(rep("S1", length(s1)), rep("S2", length(s2))))
}

# runs expr and keeps its messages and warnings (without the final newline of a message)
cs_run <- function(expr) {
  msgs <- character(0); warns <- character(0)
  value <- withCallingHandlers(expr,
    message = function(m) { msgs <<- c(msgs, sub("\n$", "", conditionMessage(m))); invokeRestart("muffleMessage") },
    warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") })
  list(value = value, messages = msgs, warnings = warns)
}
cs_cd <- function(x, cells = TRUE) as.data.frame(SummarizedExperiment::colData(x))[cells, cs_cols]
cs_md <- function(x) S4Vectors::metadata(x)$clones$subclone
# the columns of a sample's clone table that do not depend on the other samples (all but the global number)
cs_local_clones <- function(tab) tab[, setdiff(names(tab), "global")]

# the standard pair: S1 = 60 normal cells; S2 = 40 normal, 80 tumour, 30 subclone cells
cs_base <- cs_two(60)
cs_base_res <- cs_run(consensus_clones(cs_base, by = "sample"))
cs_base_r <- cs_base_res$value

test_that("by = 'sample': the clones of each sample equal a run of that sample alone", {
  r <- cs_base_r
  expect_length(cs_base_res$warnings, 0)
  for (s in c("S1", "S2")) {
    i <- r$sample == s
    alone <- suppressMessages(consensus_clones(cs_base[, i]))
    # in a run of one sample the numbers of the object are the local numbers
    expect_identical(alone$subclone, alone$subclone_local)
    expect_identical(r$subclone_local[i], alone$subclone_local)
    expect_identical(r$subclone_core[i], alone$subclone_core)
    expect_equal(r$subclone_mismatch[i], alone$subclone_mismatch)
    ms <- cs_md(r)$samples[[s]]; ma <- cs_md(alone)$samples$all
    expect_equal(ms$consensus, ma$consensus)
    expect_equal(ms$arm_consensus, ma$arm_consensus)
    expect_equal(cs_local_clones(ms$clones), cs_local_clones(ma$clones))
    expect_equal(ms$splits, ma$splits)
  }
  # S2: local numbers by size within the sample (tumour 80, normal 40, subclone 30); S1: one clone
  i2 <- r$sample == "S2"
  expect_identical(r$subclone_local[i2], unname(c(tumour = 1L, normal = 2L, sub = 3L)[r$truth[i2]]))
  expect_identical(r$subclone_local[!i2], rep(1L, sum(!i2)))
  # numbers of the object by total size: the matched normal clone (60 + 40 cells) is 1, the tumour 2, the subclone 3
  expect_identical(r$subclone, unname(c(normal = 1L, tumour = 2L, sub = 3L)[r$truth]))
  expect_true(all(r$subclone_core))
})

test_that("by = 'sample': columns, metadata, clone table and matching table", {
  r <- cs_base_r; md <- cs_md(r)
  expect_type(r$subclone, "integer"); expect_type(r$subclone_local, "integer"); expect_type(r$subclone_core, "logical")
  expect_type(r$subclone_nearest, "integer"); expect_type(r$subclone_mismatch, "double")
  expect_identical(md$method, "consensus")
  expect_identical(md$by, "sample")
  expect_named(md$samples, c("S1", "S2"))
  # clones of the object: numbered by cells over all samples; members "sample:local clone"
  expect_named(md$clones, c("clone", "cells", "core_cells", "samples", "members"))
  expect_equal(md$clones$clone, 1:3)
  expect_equal(md$clones$cells, c(100, 80, 30))
  expect_equal(md$clones$core_cells, c(100, 80, 30))
  expect_equal(md$clones$samples, c(2, 1, 1))
  expect_identical(md$clones$members, c("S1:1 + S2:2", "S2:1", "S2:3"))
  # the global number of each local clone
  expect_equal(md$samples$S1$clones$global, 1)
  expect_equal(md$samples$S2$clones$global, c(2, 1, 3))
  # matching: one row per pair of clones of different samples (S1:1 against each of the three clones of S2)
  mt <- md$matching
  expect_named(mt, c("sample_a", "clone_a", "sample_b", "clone_b", "extent_Mb", "mean_abs_diff", "same", "matched"))
  expect_equal(nrow(mt), 3)
  key <- paste(pmin(paste(mt$sample_a, mt$clone_a), paste(mt$sample_b, mt$clone_b)),
               pmax(paste(mt$sample_a, mt$clone_a), paste(mt$sample_b, mt$clone_b)))
  expect_setequal(key, c("S1 1 S2 1", "S1 1 S2 2", "S1 1 S2 3"))
  expect_type(mt$extent_Mb, "double"); expect_type(mt$mean_abs_diff, "double")
  expect_type(mt$same, "logical"); expect_type(mt$matched, "logical")
  nn <- key == "S1 1 S2 2"                               # the two normal clones
  expect_identical(mt$same, nn)
  expect_identical(mt$matched, nn)
  expect_equal(mt$extent_Mb[nn], 0)
  expect_true(all(mt$extent_Mb[!nn] >= 15))              # tumour and subclone differ from normal by whole arms
  expect_true(all(mt$mean_abs_diff[nn] < mt$mean_abs_diff[!nn]))
  expect_true(any(grepl("clones found in more than one sample: 1 = S1:1 \\+ S2:2$", cs_base_res$messages)))
})

test_that("by = NULL uses colData sample when it has two or more values; one value or by = FALSE gives one sample", {
  # two values: the same result as by = "sample", with a message
  res <- cs_run(consensus_clones(cs_base))
  expect_true(any(grepl('the clones of each sample \\(colData "sample"\\) are called separately, then matched',
                        res$messages)))
  expect_identical(cs_cd(res$value), cs_cd(cs_base_r))
  expect_identical(cs_md(res$value), cs_md(cs_base_r))
  # any colData column can name the samples
  b <- cs_base; b$batch <- b$sample; b$sample <- NULL
  rb <- suppressMessages(consensus_clones(b, by = "batch"))
  expect_identical(cs_cd(rb), cs_cd(cs_base_r))
  expect_identical(cs_md(rb)$by, "batch")
  # one value: one sample, no message about samples
  one <- cs_base[, cs_base$sample == "S2"]
  res1 <- cs_run(consensus_clones(one))
  expect_false(any(grepl("called separately", res1$messages)))
  expect_identical(cs_md(res1$value)$by, NA_character_)
  expect_named(cs_md(res1$value)$samples, "all")
  expect_identical(cs_cd(res1$value), cs_cd(suppressMessages(consensus_clones(one, by = FALSE))))
  # by = FALSE over S1 + S2: one clustering of all cells
  a <- suppressMessages(consensus_clones(cs_base, by = FALSE))
  expect_identical(cs_md(a)$by, NA_character_)
  expect_named(cs_md(a)$samples, "all")
  expect_equal(nrow(cs_md(a)$matching), 0)
  expect_identical(a$subclone, a$subclone_local)
  # the same as a run on the object without the column sample
  nos <- cs_base; nos$sample <- NULL
  expect_identical(cs_cd(a), cs_cd(suppressMessages(consensus_clones(nos))))
  # with these clean clones one clustering over all cells finds the same clones as the matched per-sample run
  expect_equal(clone_ari(a$subclone, a$truth), 1)
  expect_identical(a$subclone, cs_base_r$subclone)
  # by must name a colData column
  expect_error(consensus_clones(cs_base, by = "plate"), "by must be the name of a colData column, NULL or FALSE")
  expect_error(consensus_clones(cs_base, by = TRUE), "by must be the name of a colData column, NULL or FALSE")
})

test_that("the clones of S2 do not change with the number of normal cells in S1", {
  # S2 holds a small normal clone (15 cells) as in a tumour sample with stroma; S1 has 20, 60 or 200 normal cells, 5% of
  # them with garbled arms (core cells: they pass QC)
  n1 <- c(20, 60, 200)
  runs <- lapply(n1, function(n) suppressMessages(consensus_clones(cs_two(n, s1_garbled = round(0.05 * n), n2_normal = 15),
                                                                   by = "sample")))
  s2 <- lapply(runs, function(r) r$sample == "S2")
  ref <- runs[[1]]
  for (k in seq_along(runs)) {
    r <- runs[[k]]
    # the S2 clones are the truth: tumour 1 (80), subclone 2 (30), normal 3 (15)
    expect_identical(r$subclone_local[s2[[k]]], unname(c(tumour = 1L, sub = 2L, normal = 3L)[r$truth[s2[[k]]]]))
    expect_identical(r$subclone_core[s2[[k]]], ref$subclone_core[s2[[1]]])
    expect_equal(r$subclone_mismatch[s2[[k]]], ref$subclone_mismatch[s2[[1]]])
    expect_equal(cs_local_clones(cs_md(r)$samples$S2$clones), cs_local_clones(cs_md(ref)$samples$S2$clones))
    expect_equal(cs_md(r)$samples$S2$consensus, cs_md(ref)$samples$S2$consensus)
    # S1 is one clone, matched with the normal clone of S2
    expect_length(unique(r$subclone[r$sample == "S1"]), 1)
    expect_identical(unique(r$subclone[s2[[k]] & r$truth == "normal"]), unique(r$subclone[r$sample == "S1"]))
    # the numbers of the object follow the total sizes
    expect_true(!is.unsorted(rev(cs_md(r)$clones$cells)))
  }
  # normal 20 + 1 + 15 and 60 + 3 + 15 cells are fewer than the 80 tumour cells, 200 + 10 + 15 are more
  expect_identical(cs_md(runs[[1]])$clones$members, c("S2:1", "S1:1 + S2:3", "S2:2"))
  expect_identical(cs_md(runs[[2]])$clones$members, c("S2:1", "S1:1 + S2:3", "S2:2"))
  expect_identical(cs_md(runs[[3]])$clones$members, c("S1:1 + S2:3", "S2:1", "S2:2"))
})

test_that("three samples: the tumour clones of S2 and S3 are matched", {
  s3 <- clone_cells(cs_bins, cs_prof$tumour, 50, "tumour", seed = 61)
  sce <- clone_sce(cs_bins, list(clone_cells(cs_bins, cs_prof$normal, 60, "normal", seed = 11),
                                 clone_cells(cs_bins, cs_prof$normal, 40, "normal", seed = 21),
                                 clone_cells(cs_bins, cs_prof$tumour, 80, "tumour", seed = 22),
                                 clone_cells(cs_bins, cs_prof$sub, 30, "sub", seed = 23), s3),
                   sample = c("S1", "S2", "S2", "S2", "S3"))
  r <- suppressMessages(consensus_clones(sce, by = "sample")); md <- cs_md(r)
  expect_named(md$samples, c("S1", "S2", "S3"))
  # tumour 80 + 50 = 130 cells, normal 60 + 40 = 100, subclone 30
  expect_identical(r$subclone, unname(c(tumour = 1L, normal = 2L, sub = 3L)[r$truth]))
  expect_identical(md$clones$members, c("S2:1 + S3:1", "S1:1 + S2:2", "S2:3"))
  expect_equal(md$clones$samples, c(2, 2, 1))
  expect_equal(md$clones$cells, c(130, 100, 30))
  # 1 x 3 + 1 x 1 + 3 x 1 pairs of clones of different samples; 2 of them matched
  expect_equal(nrow(md$matching), 7)
  expect_equal(sum(md$matching$matched), 2)
  expect_false(any(md$matching$sample_a == md$matching$sample_b))
  # S3 is called as if alone, and S1 and S2 as without S3
  alone <- suppressMessages(consensus_clones(sce[, sce$sample == "S3"]))
  expect_identical(r$subclone_local[r$sample == "S3"], alone$subclone_local)
  loc <- c("subclone_local", "subclone_core", "subclone_mismatch")
  expect_identical(cs_cd(r, r$sample != "S3")[, loc], cs_cd(cs_base_r)[, loc])
})

test_that("a clone of one sample that is the same as two clones of another sample is matched with one of them", {
  # Within a sample, two clones always differ by the rule (pairs that do not are merged), so the case needs a clone of
  # another sample that lies between them. P: B1 with 3p 0-24 Mb at 3 copies and B2 without it (2 copies): they differ
  # by 1 copy over 24 Mb, two clones. Q: X with that region at 2.45 copies, 0.55 copies from B1 and 0.45 from B2, both
  # below delta = 0.6: X is the same as B1 and as B2. X is matched with the closer B2 only.
  reg <- function(cp) list(list(chr = "3", start = 1, end = 24e6, copy = cp))
  sce <- clone_sce(cs_bins, list(clone_cells(cs_bins, clone_profile(cs_bins, regions = reg(3)), 30, "B1", seed = 31),
                                 clone_cells(cs_bins, cs_prof$normal, 40, "B2", seed = 32),
                                 clone_cells(cs_bins, clone_profile(cs_bins, regions = reg(2.45)), 30, "X", seed = 33)),
                   sample = c("P", "P", "Q"))
  r <- suppressMessages(consensus_clones(sce, by = "sample")); md <- cs_md(r)
  # P has two clones (B2 40 cells = local 1, B1 30 = local 2), Q one
  expect_identical(r$subclone_local, unname(c(B2 = 1L, B1 = 2L, X = 1L)[r$truth]))
  mt <- md$matching
  expect_equal(nrow(mt), 2)
  expect_true(all(mt$same))
  expect_equal(mt$extent_Mb, c(0, 0))
  expect_equal(sum(mt$matched), 1)
  # the closest pair is matched: X with B2 (P:1)
  pb <- ifelse(mt$sample_a == "P", mt$clone_a, mt$clone_b)
  expect_equal(pb[mt$matched], 1)
  expect_lt(mt$mean_abs_diff[pb == 1], mt$mean_abs_diff[pb == 2])
  # X and B2 (70 cells) are clone 1, B1 clone 2; no clone of the object holds two clones of one sample
  expect_identical(r$subclone, unname(c(B2 = 1L, X = 1L, B1 = 2L)[r$truth]))
  expect_identical(md$clones$members, c("P:1 + Q:1", "P:2"))
  smp_of_members <- lapply(strsplit(md$clones$members, " + ", fixed = TRUE), function(m) sub(":.*", "", m))
  expect_false(any(vapply(smp_of_members, anyDuplicated, 0L) > 0))
})

test_that("matching is by complete linkage: a chain A ~ B ~ C with A !~ C does not join all three", {
  # SA: normal. SB: a gain (3 copies) of 3p from 0 to len1 Mb. SC: that gain and a gain of 4p from 0 to len2 Mb. The
  # regions are whole windows of 3 Mb, so SA-SB differ over len1 Mb, SB-SC over len2 Mb (both < 15 Mb: the same) and
  # SA-SC over len1 + len2 = 21 Mb (different). The pair with the smaller extent is matched first; the third sample
  # cannot join it because SA and SC differ. Single linkage would join all three.
  chain <- function(len1, len2) {
    r1 <- list(chr = "3", start = 1, end = len1 * 1e6, copy = 3); r2 <- list(chr = "4", start = 1, end = len2 * 1e6, copy = 3)
    sce <- clone_sce(cs_bins, list(clone_cells(cs_bins, cs_prof$normal, 30, "A", seed = 41),
                                   clone_cells(cs_bins, clone_profile(cs_bins, regions = list(r1)), 25, "B", seed = 42),
                                   clone_cells(cs_bins, clone_profile(cs_bins, regions = list(r1, r2)), 20, "C", seed = 43)),
                     sample = c("SA", "SB", "SC"))
    suppressMessages(consensus_clones(sce, by = "sample"))
  }
  pairs <- c("SA SB", "SB SC", "SA SC")
  # SB-SC closer (9 Mb against 12 Mb): SB + SC (45 cells) = clone 1, SA (30) = clone 2
  r <- chain(12, 9); md <- cs_md(r); mt <- md$matching
  key <- paste(mt$sample_a, mt$sample_b)
  expect_setequal(key, pairs)
  expect_equal(mt$extent_Mb[match(pairs, key)], c(12, 9, 21))
  expect_identical(mt$same[match(pairs, key)], c(TRUE, TRUE, FALSE))
  expect_identical(mt$matched[match(pairs, key)], c(FALSE, TRUE, FALSE))
  expect_identical(r$subclone, unname(c(B = 1L, C = 1L, A = 2L)[r$truth]))
  expect_identical(md$clones$members, c("SB:1 + SC:1", "SA:1"))
  # SA-SB closer (9 Mb against 12 Mb): SA + SB (55 cells) = clone 1, SC (20) = clone 2
  r <- chain(9, 12); md <- cs_md(r); mt <- md$matching
  key <- paste(mt$sample_a, mt$sample_b)
  expect_equal(mt$extent_Mb[match(pairs, key)], c(9, 12, 21))
  expect_identical(mt$same[match(pairs, key)], c(TRUE, TRUE, FALSE))
  expect_identical(mt$matched[match(pairs, key)], c(TRUE, FALSE, FALSE))
  expect_identical(r$subclone, unname(c(A = 1L, B = 1L, C = 2L)[r$truth]))
  expect_identical(md$clones$members, c("SA:1 + SB:1", "SC:1"))
  expect_true(all(md$clones$samples <= 2))
})

test_that("cells without a sample, a sample without calls and a sample with too few core cells", {
  # S1: 30 normal + 35 tumour cells; 5 cells with sample NA; S3: 12 cells without a call; S4: 8 cells + 12 S-phase cells
  # (called, not core): 8 core cells < min_size 10
  g <- list(clone_cells(cs_bins, cs_prof$normal, 30, "normal", seed = 51),
            clone_cells(cs_bins, cs_prof$tumour, 35, "tumour", seed = 52),
            clone_cells(cs_bins, cs_prof$normal, 5, "no_sample", seed = 53),
            clone_cells(cs_bins, cs_prof$normal, 12, "no_call", seed = 54, called = FALSE),
            clone_cells(cs_bins, cs_prof$normal, 8, "few", seed = 55),
            clone_cells(cs_bins, cs_prof$normal, 12, "few_S", seed = 56, s_phase = TRUE))
  sce <- clone_sce(cs_bins, g, sample = c("S1", "S1", NA, "S3", "S4", "S4"))
  res <- cs_run(consensus_clones(sce, by = "sample")); r <- res$value; md <- cs_md(r)
  expect_true(any(grepl("^consensus_clones: 5 cell\\(s\\) without a value in sample are not clustered \\(NA\\)$", res$messages)))
  # one warning, naming the sample with too few core cells
  expect_length(res$warnings, 1)
  expect_match(res$warnings, "^consensus_clones: sample S4: no clone: fewer than 10 core cells \\(8 core cells of 20 called\\); every called cell gets clone 0$")
  expect_named(md$samples, c("S1", "S3", "S4"))
  cd <- cs_cd(r)
  # no sample and no call: NA in every column
  na_cells <- r$truth %in% c("no_sample", "no_call")
  for (cl in cs_cols) expect_true(all(is.na(cd[[cl]][na_cells])), info = cl)
  expect_equal(md$samples$S3$called, 0)
  expect_equal(md$samples$S3$core, 0)
  # too few core cells: every called cell of S4 is clone 0, not core, without a nearest clone
  s4 <- r$sample %in% "S4"
  expect_identical(cd$subclone[s4], rep(0L, 20))
  expect_identical(cd$subclone_local[s4], rep(0L, 20))
  expect_identical(cd$subclone_core[s4], rep(FALSE, 20))
  expect_true(all(is.na(cd$subclone_nearest[s4])))
  expect_true(all(is.na(cd$subclone_mismatch[s4])))
  expect_equal(md$samples$S4$called, 20)
  expect_equal(md$samples$S4$core, 8)
  expect_equal(md$samples$S4$unassigned, 20)
  expect_equal(md$samples$S4$s_phase_core$flagged, 12)
  # S1 is not affected: the same as alone, and the only clones of the object
  s1 <- r$sample %in% "S1"
  alone <- suppressMessages(consensus_clones(sce[, s1]))
  expect_identical(cs_cd(r, s1), cs_cd(alone))
  expect_identical(r$subclone[s1], unname(c(tumour = 1L, normal = 2L)[r$truth[s1]]))
  expect_identical(md$clones$members, c("S1:1", "S1:2"))
  expect_equal(nrow(md$matching), 0)
  # the summary lines: a sample without calls and a sample without a clone have empty clone lists
  expect_identical(res$messages, c(
    "consensus_clones: 5 cell(s) without a value in sample are not clustered (NA)",
    "consensus_clones: S1: 65 called cells, 65 core; 2 clone(s) (35, 30); 0 cell(s) in clone 0",
    "consensus_clones: S3: 0 called cells, 0 core; 0 clone(s) (); 0 cell(s) in clone 0",
    "consensus_clones: S4: 20 called cells, 8 core; 0 clone(s) (); 20 cell(s) in clone 0",
    "consensus_clones: clones found in more than one sample: none"))
})

# S2 with 10 garbled low-depth cells (not core; they fit no clone) and 12 S-phase tumour cells (not core, assigned)
cs_rich <- cs_two(60, s2_extra = list(clone_cells(cs_bins, cs_prof$normal, 10, "garbled", seed = 24, garble = 1, low_depth = TRUE),
                                      clone_cells(cs_bins, cs_prof$tumour, 12, "tumour_S", seed = 25, mult = 1.5, s_phase = TRUE,
                                                  s_wave = 0.4)))
cs_rich_res <- cs_run(consensus_clones(cs_rich, by = "sample"))
cs_rich_r <- cs_rich_res$value

test_that("subclone_nearest holds the numbers of the object, not the local numbers", {
  r <- cs_rich_r; md <- cs_md(r)
  s2 <- r$sample == "S2"
  tum <- s2 & r$truth == "tumour"
  # the tumour clone is local clone 1 of S2 but clone 2 of the object (the matched normal clone is larger)
  expect_true(all(r$subclone_local[tum] == 1L))
  expect_true(all(r$subclone[tum] == 2L))
  expect_true(all(r$subclone_nearest[tum] == 2L))
  # assigned cells: nearest = their clone
  asg <- !is.na(r$subclone) & r$subclone > 0
  expect_identical(r$subclone_nearest[asg], r$subclone[asg])
  # garbled cells fit no clone; their nearest clone is that of a run of S2 alone, in the numbers of the object
  gb <- r$truth == "garbled"
  expect_true(all(r$subclone[gb] == 0L))
  alone <- suppressMessages(consensus_clones(cs_rich[, s2]))
  tab <- md$samples$S2$clones
  expect_identical(r$subclone_nearest[s2], tab$global[match(alone$subclone_nearest, tab$clone)])
  expect_equal(r$subclone_mismatch[s2], alone$subclone_mismatch)
  # clone 0 because the arm mismatch to the nearest clone is above that clone's tau_k; S-phase cells within it
  tau <- tab$tau_k[match(r$subclone_nearest, tab$global)]
  expect_true(all(r$subclone_mismatch[gb] > tau[gb]))
  ts <- r$truth == "tumour_S"
  expect_true(all(r$subclone[ts] == 2L))
  expect_false(any(r$subclone_core[ts]))
  expect_true(all(r$subclone_mismatch[ts] <= tau[ts]))
})

test_that("cell_cycle_label after a multi-sample run takes the G1 ploidy per sample and clone (review of 1.19.0)", {
  r <- cs_rich_r
  cc <- cell_cycle_label(r)
  expect_identical(S4Vectors::metadata(cc)$cycle_label$group, "subclone")
  expect_identical(S4Vectors::metadata(cc)$cycle_label$by, "sample")
  s1n <- cc$sample == "S1"; s2n <- cc$sample == "S2" & cc$truth == "normal"; s2t <- cc$sample == "S2" & cc$truth == "tumour"
  # the normal clones of S1 and S2 are one clone of the object, but each sample has its own G1 ploidy
  expect_identical(unique(cc$subclone[s1n | s2n]), 1L)
  expect_equal(unique(cc$cycle_base[s1n]), lowest_peak(cc$corr.ploidy[s1n & !cc$s_phase]))
  expect_equal(unique(cc$cycle_base[s2n]), lowest_peak(cc$corr.ploidy[s2n & !cc$s_phase]))
  # the labels of S1 are those of S1 alone
  a1 <- cell_cycle_label(suppressMessages(consensus_clones(r[, r$sample == "S1"], by = FALSE)))
  expect_identical(cc$cycle_label[cc$sample == "S1"], a1$cycle_label)
  expect_equal(cc$cycle_base[cc$sample == "S1"], a1$cycle_base)
  # the G1 ploidy of each sample and clone: lowest peak of the ploidies of its cells outside S phase
  base <- rep(NA_real_, ncol(cc))
  for (s in unique(cc$sample)) for (k in setdiff(unique(cc$subclone[cc$sample == s]), 0L)) {
    i <- cc$sample == s & cc$subclone %in% k
    base[i] <- lowest_peak(cc$corr.ploidy[i & !cc$s_phase])
  }
  expect_equal(cc$cycle_base, base)
  # clone 0 has no G1 ploidy; S-phase cells are "S"; the other cells of the clones are G1 here
  gb <- cc$truth == "garbled"
  expect_true(all(is.na(cc$cycle_base[gb])))
  expect_true(all(is.na(cc$cycle_label[gb])))
  expect_true(all(cc$cycle_label[cc$truth == "tumour_S"] == "S"))
  expect_true(all(cc$cycle_label[cc$truth %in% c("normal", "tumour", "sub")] == "G1"))
  # the local numbers give the same groups (per sample), and clone 0 of the local column has no base either
  cl <- cell_cycle_label(r, group = "subclone_local")
  expect_equal(cl$cycle_base, cc$cycle_base)
  expect_identical(cl$cycle_label, cc$cycle_label)
  expect_identical(S4Vectors::metadata(cl)$cycle_label$by, "sample")
  # all cells together on request: one G1 ploidy over both samples
  ca <- cell_cycle_label(r, group = FALSE)
  expect_length(unique(stats::na.omit(ca$cycle_base)), 1)
  expect_true(is.na(S4Vectors::metadata(ca)$cycle_label$by))
})

test_that("cell_cycle_label after a multi-sample run takes the G1 ploidy of a clone from its cells outside S phase", {
  # the first 12 of the 30 subclone cells of S2 are flagged S phase, with 0.7 times their ploidy (about 1.58): with them,
  # the lowest peak of the clone's ploidies would be theirs
  b <- cs_base; s_i <- which(b$truth == "sub")[1:12]
  b$s_phase[s_i] <- TRUE; b$corr.ploidy[s_i] <- 0.7 * b$corr.ploidy[s_i]
  r <- suppressMessages(consensus_clones(b, by = "sample"))
  sub <- r$truth == "sub"
  # the S-flagged cells are not core but are assigned to the subclone (clone 3 of the object)
  expect_identical(r$subclone[sub], rep(3L, 30))
  expect_identical(r$subclone_core[sub], seq_len(30) > 12)
  cc <- cell_cycle_label(r)
  # G1 ploidy of the subclone = median ploidy of its 18 cells outside S phase (5565.5 / 2467 bins)
  expect_equal(unique(cc$cycle_base[sub]), 2.25597892176733)
  expect_equal(unique(cc$cycle_base[sub]), stats::median(cc$corr.ploidy[sub & !cc$s_phase]))
  expect_identical(cc$cycle_label[sub], rep(c("S", "G1"), c(12, 18)))
  expect_equal(cc$cycle_ratio[sub], cc$corr.ploidy[sub] / 2.25597892176733)
  # the other clones are not affected
  expect_identical(cc$cycle_label[!sub], rep("G1", sum(!sub)))
})

test_that("matching: equal extents are ordered by the mean difference, also when the closer clone is the smaller one", {
  # As in the test above with the sizes swapped: B1 (3p 0-24 Mb at 3 copies) 40 cells = P:1, B2 (2 copies) 30 cells =
  # P:2. X (2.45 copies) is the same as both, with extent 0 to both; the tie is broken by the mean absolute difference:
  # X is matched with B2, the smaller clone of P and the later pair of the matching table.
  reg <- function(cp) list(list(chr = "3", start = 1, end = 24e6, copy = cp))
  sce <- clone_sce(cs_bins, list(clone_cells(cs_bins, clone_profile(cs_bins, regions = reg(3)), 40, "B1", seed = 31),
                                 clone_cells(cs_bins, cs_prof$normal, 30, "B2", seed = 32),
                                 clone_cells(cs_bins, clone_profile(cs_bins, regions = reg(2.45)), 30, "X", seed = 33)),
                   sample = c("P", "P", "Q"))
  r <- suppressMessages(consensus_clones(sce, by = "sample")); md <- cs_md(r); mt <- md$matching
  expect_identical(r$subclone_local, unname(c(B1 = 1L, B2 = 2L, X = 1L)[r$truth]))
  pb <- ifelse(mt$sample_a == "P", mt$clone_a, mt$clone_b)
  expect_setequal(pb, c(1, 2))
  expect_identical(mt$same, c(TRUE, TRUE))
  expect_equal(mt$extent_Mb, c(0, 0))
  expect_identical(mt$matched[order(pb)], c(FALSE, TRUE))
  expect_lt(mt$mean_abs_diff[pb == 2], mt$mean_abs_diff[pb == 1])
  # X + B2 (60 cells) = clone 1, B1 (40) = clone 2
  expect_identical(r$subclone, unname(c(B2 = 1L, X = 1L, B1 = 2L)[r$truth]))
  expect_identical(md$clones$members, c("P:2 + Q:1", "P:1"))
})

test_that("matching: two clones that differ over exactly min_extent are different clones", {
  # SB: 3 copies over chr3 1-15 Mb, 5 whole windows of 3 Mb: the consensus of SB differs from that of SA (normal) over
  # exactly 15 Mb = min_extent. The same clone needs an extent below min_extent.
  sce <- clone_sce(cs_bins, list(clone_cells(cs_bins, cs_prof$normal, 30, "A", seed = 41),
                                 clone_cells(cs_bins, clone_profile(cs_bins, regions = list(list(chr = "3", start = 1, end = 15e6, copy = 3))),
                                             25, "B", seed = 42)),
                   sample = c("SA", "SB"))
  res <- cs_run(consensus_clones(sce, by = "sample")); r <- res$value; md <- cs_md(r); mt <- md$matching
  expect_length(res$warnings, 0)
  expect_equal(nrow(mt), 1)
  expect_equal(mt$extent_Mb, 15)
  expect_false(mt$same)
  expect_false(mt$matched)
  expect_identical(r$subclone, unname(c(A = 1L, B = 2L)[r$truth]))
  expect_identical(md$clones$members, c("SA:1", "SB:1"))
  expect_equal(md$clones$samples, c(1, 1))
  expect_identical(res$messages, c(
    "consensus_clones: SA: 30 called cells, 30 core; 1 clone(s) (30); 0 cell(s) in clone 0",
    "consensus_clones: SB: 25 called cells, 25 core; 1 clone(s) (25); 0 cell(s) in clone 0",
    "consensus_clones: clones found in more than one sample: none"))
  # with min_extent just above 15 Mb they are the same clone
  r2 <- suppressMessages(consensus_clones(sce, by = "sample", min_extent = 15.5e6)); mt2 <- cs_md(r2)$matching
  expect_true(mt2$same)
  expect_true(mt2$matched)
  expect_identical(r2$subclone, rep(1L, ncol(r2)))
  expect_identical(cs_md(r2)$clones$members, "SA:1 + SB:1")
})

test_that("metadata clones: core_cells counts the core cells only, per object and per sample", {
  # cs_rich: S2 holds 12 S-phase tumour cells (not core, assigned to the tumour clone) and 10 garbled low-depth cells
  # (not core, clone 0: in no clone)
  r <- cs_rich_r; md <- cs_md(r)
  expect_length(cs_rich_res$warnings, 0)
  # object: normal 60 + 40 cells, all core; tumour 80 core + 12 S-phase cells; subclone 30
  expect_equal(md$clones$clone, 1:3)
  expect_equal(md$clones$cells, c(100, 92, 30))
  expect_equal(md$clones$core_cells, c(100, 80, 30))
  expect_identical(md$clones$members, c("S1:1 + S2:2", "S2:1", "S2:3"))
  # per sample (local clones): S2 tumour 92 cells, 80 core; normal 40 / 40; subclone 30 / 30
  s1 <- md$samples$S1$clones; s2 <- md$samples$S2$clones
  expect_equal(s1$clone, 1); expect_equal(s1$cells, 60); expect_equal(s1$core_cells, 60)
  expect_equal(s2$clone, 1:3); expect_equal(s2$global, c(2, 1, 3))
  expect_equal(s2$cells, c(92, 40, 30))
  expect_equal(s2$core_cells, c(80, 40, 30))
  expect_equal(md$samples$S2$called, 172)
  expect_equal(md$samples$S2$core, 150)
  expect_equal(md$samples$S2$unassigned, 10)
  # the tables agree with the columns
  expect_equal(md$clones$cells, vapply(1:3, function(k) sum(r$subclone %in% k), 0L))
  expect_equal(md$clones$core_cells, vapply(1:3, function(k) sum(r$subclone %in% k & r$subclone_core %in% TRUE), 0L))
  for (s in c("S1", "S2")) {
    i <- r$sample == s; tab <- md$samples[[s]]$clones
    expect_equal(tab$cells, vapply(tab$clone, function(k) sum(r$subclone_local[i] %in% k), 0L), info = s)
    expect_equal(tab$core_cells, vapply(tab$clone, function(k) sum(r$subclone_local[i] %in% k & r$subclone_core[i] %in% TRUE), 0L),
                 info = s)
  }
})

test_that("messages: one summary line per sample, then the clones found in more than one sample", {
  expect_identical(cs_base_res$messages, c(
    "consensus_clones: S1: 60 called cells, 60 core; 1 clone(s) (60); 0 cell(s) in clone 0",
    "consensus_clones: S2: 150 called cells, 150 core; 3 clone(s) (80, 40, 30); 0 cell(s) in clone 0",
    "consensus_clones: clones found in more than one sample: 1 = S1:1 + S2:2"))
  # called cells include the cells that are not core; cells of clone 0 are counted
  expect_identical(cs_rich_res$messages, c(
    "consensus_clones: S1: 60 called cells, 60 core; 1 clone(s) (60); 0 cell(s) in clone 0",
    "consensus_clones: S2: 172 called cells, 150 core; 3 clone(s) (92, 40, 30); 10 cell(s) in clone 0",
    "consensus_clones: clones found in more than one sample: 1 = S1:1 + S2:2"))
  # one sample: no sample name in the line and no line about matching
  res <- cs_run(consensus_clones(cs_base[, cs_base$sample == "S2"]))
  expect_identical(res$messages, "consensus_clones: 150 called cells, 150 core; 3 clone(s) (80, 40, 30); 0 cell(s) in clone 0")
  # s_phase_core = "flat" adds the number of S-flagged cells let into the core
  res <- cs_run(consensus_clones(cs_rich[, cs_rich$sample == "S2"], s_phase_core = "flat"))
  expect_identical(res$messages, paste("consensus_clones: 172 called cells, 150 core (0 S-flagged cells with a flat profile in the",
                                       "core); 3 clone(s) (92, 40, 30); 10 cell(s) in clone 0"))
})

test_that("by = NULL with one value of sample and NA: all cells form one sample and the NA cells are clustered", {
  one <- cs_base[, cs_base$sample == "S2"]
  na_i <- c(1:5, 41:45, 121:125)                            # 5 normal, 5 tumour, 5 subclone cells
  expect_identical(one$truth[na_i], rep(c("normal", "tumour", "sub"), each = 5))
  one$sample[na_i] <- NA
  res <- cs_run(consensus_clones(one)); r <- res$value
  expect_length(res$warnings, 0)
  # no message about samples or about cells without a sample
  expect_identical(res$messages, "consensus_clones: 150 called cells, 150 core; 3 clone(s) (80, 40, 30); 0 cell(s) in clone 0")
  expect_identical(cs_md(r)$by, NA_character_)
  expect_named(cs_md(r)$samples, "all")
  expect_false(anyNA(r$subclone))
  expect_identical(r$subclone, unname(c(tumour = 1L, normal = 2L, sub = 3L)[r$truth]))
  # the same as a run without NA in sample and as by = FALSE
  expect_identical(cs_cd(r), cs_cd(suppressMessages(consensus_clones(cs_base[, cs_base$sample == "S2"]))))
  expect_identical(cs_cd(r), cs_cd(suppressMessages(consensus_clones(one, by = FALSE))))
  # by = "sample" leaves them out
  rs <- suppressMessages(consensus_clones(one, by = "sample"))
  expect_true(all(is.na(rs$subclone[na_i])))
  expect_false(anyNA(rs$subclone[-na_i]))
  expect_named(cs_md(rs)$samples, "S2")
})

test_that("identify_subclones passes by to consensus_clones through ...", {
  # 1.20.0: the default is the leiden method; the consensus method is named
  res <- cs_run(identify_subclones(cs_base, method = "consensus", by = "sample"))
  expect_length(res$warnings, 0)
  # by was given: no message that colData sample was chosen
  expect_identical(res$messages, cs_base_res$messages)
  expect_identical(cs_cd(res$value), cs_cd(cs_base_r))
  expect_identical(cs_md(res$value), cs_md(cs_base_r))
  # another column, and FALSE
  b <- cs_base; b$batch <- b$sample; b$sample <- NULL
  rb <- suppressMessages(identify_subclones(b, method = "consensus", by = "batch"))
  expect_identical(cs_cd(rb), cs_cd(cs_base_r))
  expect_identical(cs_md(rb)$by, "batch")
  rf <- suppressMessages(identify_subclones(cs_base, method = "consensus", by = FALSE))
  expect_identical(cs_cd(rf), cs_cd(suppressMessages(consensus_clones(cs_base, by = FALSE))))
  expect_named(cs_md(rf)$samples, "all")
})

test_that("by can name a factor or a numeric column", {
  b <- cs_base
  # factor with its levels in another order than the cells: the samples come in the order of the cells
  b$grp <- factor(b$sample, levels = c("S2", "S1"))
  rf <- suppressMessages(consensus_clones(b, by = "grp")); mf <- cs_md(rf)
  expect_identical(cs_cd(rf), cs_cd(cs_base_r))
  expect_identical(mf$by, "grp")
  expect_named(mf$samples, c("S1", "S2"))
  expect_identical(mf$clones, cs_md(cs_base_r)$clones)
  expect_identical(mf$matching, cs_md(cs_base_r)$matching)
  # numeric: the sample names are the numbers as text
  b$num <- ifelse(b$sample == "S1", 7, 12)
  rn <- suppressMessages(consensus_clones(b, by = "num")); mn <- cs_md(rn)
  expect_identical(cs_cd(rn), cs_cd(cs_base_r))
  expect_identical(mn$by, "num")
  expect_named(mn$samples, c("7", "12"))
  expect_identical(mn$clones$members, c("7:1 + 12:2", "12:1", "12:3"))
  expect_identical(unique(mn$matching$sample_a), "7")
  expect_identical(mn$matching$matched, cs_md(cs_base_r)$matching$matched)
})

test_that("documented limit: a normal group below min_size in a tumour sample is not a clone there, next to a normal sample", {
  # The case of a normal and a tumour sample on one chip, synthetic: T1 holds 8 normal cells (core) and 10 normal S-phase cells (not
  # core) next to 80 tumour and 30 subclone cells; N1 holds 60 normal cells. 8 core cells < min_size = 10: the normal cells
  # of T1 form no clone of T1 (each sample is called from its own cells), so they are not matched with the clone of N1;
  # they go to clone 0 or to the nearest tumour clone.
  g <- list(clone_cells(cs_bins, cs_prof$normal, 60, "normal_N1", seed = 71),
            clone_cells(cs_bins, cs_prof$normal, 8, "normal", seed = 72),
            clone_cells(cs_bins, cs_prof$normal, 10, "normal_S", seed = 73, mult = 1.5, s_phase = TRUE, s_wave = 0.4),
            clone_cells(cs_bins, cs_prof$tumour, 80, "tumour", seed = 74),
            clone_cells(cs_bins, cs_prof$sub, 30, "sub", seed = 75))
  sce <- clone_sce(cs_bins, g, sample = c("N1", "T1", "T1", "T1", "T1"))
  res <- cs_run(consensus_clones(sce, by = "sample")); r <- res$value; md <- cs_md(r)
  expect_length(res$warnings, 0)
  n1 <- r$sample == "N1"; tn <- r$truth %in% c("normal", "normal_S"); tt <- r$truth %in% c("tumour", "sub")
  # the documented outcome: T1 has two clones, tumour and subclone; the normal cells of T1 are in clone 0 or in one of them,
  # never in the clone of N1
  expect_equal(nrow(md$samples$T1$clones), 2)
  expect_true(all(r$subclone_local[tn] %in% c(0L, unique(r$subclone_local[tt]))))
  expect_false(any(r$subclone[tn] %in% r$subclone[n1]))
  # here all 18 are in clone 0: their arm mismatch to the nearest tumour clone (1q, 2p, 3q, 5p) is above its tau_k
  expect_identical(r$subclone[tn], rep(0L, 18))
  expect_false(any(r$subclone_core[tn]))
  tab <- md$samples$T1$clones
  expect_true(all(r$subclone_mismatch[tn] > tab$tau_k[match(r$subclone_nearest[tn], tab$global)]))
  expect_identical(res$messages, c(
    "consensus_clones: N1: 60 called cells, 60 core; 1 clone(s) (60); 0 cell(s) in clone 0",
    "consensus_clones: T1: 128 called cells, 118 core; 2 clone(s) (80, 30); 18 cell(s) in clone 0",
    "consensus_clones: clones found in more than one sample: none"))
  # N1's clone is not affected: the same as N1 alone, and it holds N1 cells only
  loc <- c("subclone_local", "subclone_core", "subclone_mismatch")
  alone <- suppressMessages(consensus_clones(sce[, n1]))
  expect_identical(cs_cd(r, n1)[, loc], cs_cd(alone)[, loc])
  expect_identical(md$clones$members, c("T1:1", "N1:1", "T1:2"))
  expect_identical(md$matching$same, c(FALSE, FALSE))
  expect_identical(r$subclone, unname(c(tumour = 1L, normal_N1 = 2L, sub = 3L, normal = 0L, normal_S = 0L)[r$truth]))
  # the tumour clones are not affected: the same as a run of the tumour and subclone cells of T1 alone
  t_only <- suppressMessages(consensus_clones(sce[, tt]))
  expect_identical(cs_cd(r, tt)[, loc], cs_cd(t_only)[, loc])
  expect_equal(cs_local_clones(md$samples$T1$clones), cs_local_clones(cs_md(t_only)$samples$all$clones))
  expect_equal(md$samples$T1$consensus, cs_md(t_only)$samples$all$consensus)
  expect_equal(md$samples$T1$arm_consensus, cs_md(t_only)$samples$all$arm_consensus)
})

test_that("an empty sample name is no sample: its cells get NA, like NA in the sample column (review of 1.19.0)", {
  # blank fields of a sample sheet read with read.csv are empty strings; before the fix the cells of sample "" were
  # clustered but got NA in subclone and subclone_nearest, because a list element named "" cannot be read back
  b <- cs_base; b$sample[b$sample == "S1"][1:5] <- ""; b$sample[b$sample == "S1"][6:8] <- "  "
  res <- cs_run(consensus_clones(b, by = "sample"))
  r <- res$value; md <- cs_md(r)
  blank <- !nzchar(trimws(b$sample))
  expect_equal(sum(blank), 8)
  expect_true(any(grepl("^consensus_clones: 8 cell\\(s\\) without a value in sample are not clustered \\(NA\\)$", res$messages)))
  for (cl in cs_cols) expect_true(all(is.na(SummarizedExperiment::colData(r)[[cl]][blank])), info = cl)
  expect_named(md$samples, c("S1", "S2"))
  # the other cells: every called cell has a number of the object, and the samples are matched as before
  ok <- !blank
  expect_false(anyNA(r$subclone[ok]))
  expect_identical(md$clones$members, cs_md(cs_base_res$value)$clones$members)
})
