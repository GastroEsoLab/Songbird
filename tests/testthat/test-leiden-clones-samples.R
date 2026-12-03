# leiden_clones() with several samples (1.20.0): clones per sample, then matched; by = FALSE (one clustering over all cells) and
# the property it was chosen for: the tumour clones do not depend on the number of normal cells clustered with them.
# Synthetic objects of helper-clones.R. Synthetic data only.

ls_q <- function(x) suppressMessages(suppressWarnings(x))
ls_md <- function(o, col = "subclone") S4Vectors::metadata(o)$clones[[col]]
ls_ex <- clone_example(); ls_b <- ls_ex$bins; ls_p <- ls_ex$profiles
# S1: 60 normal cells; S2: 50 normal cells, 80 tumour cells, 30 cells of the subclone
ls_groups <- list(clone_cells(ls_b, ls_p$normal, 60, "normal", 1), clone_cells(ls_b, ls_p$normal, 50, "normal", 4),
                  clone_cells(ls_b, ls_p$tumour, 80, "tumour", 2), clone_cells(ls_b, ls_p$sub, 30, "sub", 3))
ls_base <- clone_sce(ls_b, ls_groups, sample = c("S1", "S2", "S2", "S2"))
ls_res <- testthat::evaluate_promise(leiden_clones(ls_base))
ls_r <- ls_res$result

test_that("by = NULL takes colData sample; each sample's clones equal a run on that sample alone", {
  expect_true(any(grepl("the clones of each sample \\(colData \"sample\"\\) are called separately, then matched", ls_res$messages)))
  expect_length(ls_res$warnings, 0)
  expect_identical(ls_md(ls_r)$by, "sample")
  for (s in c("S1", "S2")) {
    i <- ls_base$sample == s; alone <- ls_q(leiden_clones(ls_base[, i], by = FALSE))
    expect_identical(ls_r$subclone_local[i], alone$subclone, info = s)
    expect_identical(ls_r$subclone_core[i], alone$subclone_core, info = s)
    expect_identical(ls_r$subclone_mismatch[i], alone$subclone_mismatch, info = s)
    expect_identical(ls_r$subclone_compression[i], alone$subclone_compression, info = s)
  }
})

test_that("the normal clones of the two samples are matched; global numbers by size over the object", {
  r <- ls_r; m <- ls_md(r)
  # normal: 60 + 50 = 110 cells -> global clone 1; tumour 80 -> 2; subclone 30 -> 3
  expect_identical(unique(r$subclone[r$truth == "normal"]), 1L)
  expect_identical(unique(r$subclone[r$truth == "tumour"]), 2L)
  expect_identical(unique(r$subclone[r$truth == "sub"]), 3L)
  expect_identical(m$clones$clone, 1:3); expect_identical(m$clones$cells, c(110L, 80L, 30L)); expect_identical(m$clones$samples, c(2L, 1L, 1L))
  expect_identical(m$clones$members[1], "S1:1 + S2:2")
  # every pair of clones of different samples is listed; only the two normal clones are the same
  mt <- m$matching
  expect_identical(nrow(mt), 3L)
  expect_identical(sum(mt$same), 1L); expect_identical(sum(mt$matched), 1L)
  expect_identical(mt$arms_differing[mt$same], "-")
  expect_true(all(grepl("5p", mt$arms_differing[!mt$same])))
  expect_true(all(mt$mean_abs_diff[!mt$same] > mt$mean_abs_diff[mt$same]))
  # per-sample entries carry their global numbers
  expect_identical(m$samples$S1$clones$global, 1L)
  expect_identical(m$samples$S2$clones$global[match(c(1L, 2L, 3L), m$samples$S2$clones$clone)], c(2L, 1L, 3L))
  expect_null(m$samples$S2$R); expect_null(m$samples$S2$P)
  # nearest clones are global numbers
  expect_identical(r$subclone_nearest[r$subclone_core], r$subclone[r$subclone_core])
})

test_that("by = FALSE clusters all cells together: one normal clone over both samples", {
  f <- ls_q(leiden_clones(ls_base, by = FALSE))
  expect_identical(ls_md(f)$by, NA_character_); expect_named(ls_md(f)$samples, "all")
  expect_identical(unique(f$subclone[f$truth == "normal"]), 1L)
  expect_equal(clone_ari(f$subclone, ls_r$subclone), 1)
})

test_that("the tumour clones do not depend on the number of normal cells clustered with them (by = FALSE)", {
  tum <- list(clone_cells(ls_b, ls_p$tumour, 80, "tumour", 2), clone_cells(ls_b, ls_p$sub, 30, "sub", 3))
  alone <- ls_q(leiden_clones(clone_sce(ls_b, tum), by = FALSE)); ref <- alone$subclone
  expect_equal(clone_ari(ref, alone$truth), 1)
  for (nn in c(10, 30, 120, 300)) {
    o <- ls_q(leiden_clones(clone_sce(ls_b, c(list(clone_cells(ls_b, ls_p$normal, nn, "normal", 5)), tum)), by = FALSE))
    t_cells <- o$truth != "normal"
    expect_equal(clone_ari(o$subclone[t_cells], ref), 1, info = nn)
    expect_false(any(o$subclone[t_cells] %in% o$subclone[!t_cells]), info = nn)
    expect_length(unique(o$subclone[!t_cells]), 1L)
  }
})

test_that("cells without a sample are not clustered; a sample with too few core cells gets clone 0 with a warning", {
  b <- ls_base; b$sample[c(1, 70)] <- c(NA, " ")
  expect_message(o <- suppressWarnings(leiden_clones(b, by = "sample")), "2 cell\\(s\\) without a value in sample are not clustered")
  for (v in c("subclone", "subclone_local", "subclone_core", "subclone_mismatch")) expect_true(all(is.na(SummarizedExperiment::colData(o)[[v]][c(1, 70)])), info = v)
  expect_false(anyNA(o$subclone[-c(1, 70)]))
  # a third sample of 6 cells
  s3 <- clone_sce(ls_b, c(ls_groups, list(clone_cells(ls_b, ls_p$tumour, 6, "few", 9))), sample = c("S1", "S2", "S2", "S2", "S3"))
  w <- testthat::capture_warnings(o3 <- suppressMessages(leiden_clones(s3)))
  expect_length(w, 1); expect_match(w, "leiden_clones: sample S3: no clone: fewer than 10 core cells \\(6 core cells of 6 called\\)")
  expect_identical(o3$subclone[o3$sample == "S3"], rep(0L, 6))
  expect_identical(o3$subclone[o3$sample != "S3"], ls_r$subclone)
  expect_identical(ls_md(o3)$samples$S3$unassigned, 6L)
})

test_that("matching is by complete linkage, closest pair first (A ~ B, B ~ C, A !~ C)", {
  # second review check C3: SA normal; SB with a 25-Mb gain on 3p (the same as SA by the rule); SC with a 45-Mb gain (the same
  # as SB, different from SA)
  gain <- function(end) clone_profile(ls_b, regions = list(list(chr = "3", start = 1, end = end, copy = 3)))
  s <- clone_sce(ls_b, list(clone_cells(ls_b, ls_p$normal, 30, "SA", 1), clone_cells(ls_b, gain(25e6), 25, "SB", 2), clone_cells(ls_b, gain(45e6), 20, "SC", 3)),
                 sample = c("SA", "SB", "SC"))
  m <- ls_md(ls_q(leiden_clones(s)))
  mt <- m$matching; key <- paste(mt$sample_a, mt$sample_b)
  expect_identical(mt$same[match(c("SA SB", "SB SC", "SA SC"), key)], c(TRUE, TRUE, FALSE))
  expect_lt(mt$mean_abs_diff[key == "SB SC"], mt$mean_abs_diff[key == "SA SB"])      # SB-SC is the closest pair
  expect_setequal(m$clones$members, c("SB:1 + SC:1", "SA:1"))                         # matched first; SA cannot join (SA !~ SC)
  expect_identical(nrow(m$clones), 2L)
})

test_that("a sample of 2 cells does not stop the clustering of the other samples (review F1)", {
  s <- clone_sce(ls_b, list(clone_cells(ls_b, ls_p$normal, 30, "normal", 1), clone_cells(ls_b, ls_p$tumour, 2, "tumour", 2)), sample = c("A", "B"))
  w <- testthat::capture_warnings(o <- suppressMessages(leiden_clones(s, min_size = 2)))
  expect_identical(o$subclone_local[o$sample == "A"], rep(1L, 30))
  expect_identical(o$subclone_local[o$sample == "B"], c(1L, 1L))
  expect_false(any(o$subclone[o$sample == "B"] %in% o$subclone[o$sample == "A"]))
})

test_that("cell_cycle_label takes the G1 ploidy per sample and clone for leiden clones of several samples", {
  o <- ls_q(cell_cycle_label(ls_r))
  expect_identical(S4Vectors::metadata(o)$cycle_label$by, "sample")
  expect_true(all(o$cycle_label[o$truth %in% c("normal", "tumour", "sub")] == "G1"))
})

test_that("identify_subclones passes by to leiden_clones", {
  o <- ls_q(identify_subclones(ls_base, by = "sample"))
  expect_identical(SummarizedExperiment::colData(o), SummarizedExperiment::colData(ls_r))
  f <- ls_q(identify_subclones(ls_base, by = FALSE))
  expect_identical(SummarizedExperiment::colData(f), SummarizedExperiment::colData(ls_q(leiden_clones(ls_base, by = FALSE))))
})
