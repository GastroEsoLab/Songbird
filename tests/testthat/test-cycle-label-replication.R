# cell_cycle_label(method = "replication") (the default from 1.19.0), method = "ploidy" (the label of 1.18.0), and the
# readers of the new label "between" (plot_cn_qc, the scatter pages, plot_cn_heatmaps, cycle_levels). Synthetic data only.

# A minimal object for the labels. cell_cycle_label reads colData only: corr.ploidy and ploidy_source (call_ploidy),
# s_phase (the S-phase scorer) and the group column (by default subclone). Extra colData columns are given by name in ...
lab_sce <- function(p, src = "excess", s_phase = NULL, subclone = NULL, ...) {
  n <- length(p)
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = matrix(0, 2, n)))
  colnames(sce) <- paste0("c", seq_len(n))
  sce$corr.ploidy <- p
  sce$ploidy_source <- rep_len(src, n)
  if (!is.null(s_phase)) sce$s_phase <- rep_len(s_phase, n)
  if (!is.null(subclone)) sce$subclone <- rep_len(subclone, n)
  extra <- list(...)
  for (nm in names(extra)) SummarizedExperiment::colData(sce)[[nm]] <- rep_len(extra[[nm]], n)
  sce
}

# The label of 1.18.0, written out from its code (R/overlapQC.R at v 1.18.0): ratio to the lowest clear peak of the
# called cells of each group (at least 3), cut right-open at the breaks into G1 / S / G2 / >G2; s_phase is not read.
# A cell with group NA gets no base (grp == NA selects no cell). bw and min_rel_height go to the peak finder as in 1.18.0.
label_1180 <- function(p, called, grp, breaks = c(1.2, 1.8, 2.3), bw = 0.05, min_rel_height = 0.25) {
  ok <- called & is.finite(p) & p > 0
  base <- rep(NA_real_, length(p))
  for (g in unique(grp)) {
    i <- which(grp == g & ok)
    if (length(i) >= 3) base[grp == g] <- lowest_peak(p[i], bw, min_rel_height)
  }
  ratio <- ifelse(ok, p / base, NA_real_)
  label <- as.character(cut(ratio, c(-Inf, breaks, Inf), labels = c("G1", "S", "G2", ">G2"), right = FALSE))
  label[!ok] <- NA_character_
  list(base = base, ratio = ratio, label = label)
}

# ---- method "replication" ----

test_that("S comes only from s_phase TRUE; a cell at 1.5 x G1 without the flag is 'between'; s_phase NA gets its ratio label", {
  p <- c(rep(2, 6), 3, 2, 3, 4, 2)
  s <- c(rep(FALSE, 6), FALSE, TRUE, NA, NA, NA)
  x <- lab_sce(p, s_phase = s, subclone = 1L)
  lab <- cell_cycle_label(x)
  expect_equal(lab$cycle_base, rep(2, 11))
  expect_equal(lab$cycle_ratio, p / 2)
  expect_identical(lab$cycle_label, c(rep("G1", 6), "between", "S", "between", "G2", "G1"))
  expect_type(lab$cycle_label, "character")
  expect_type(lab$cycle_ratio, "double")
  expect_type(lab$cycle_base, "double")
  # the label of 1.18.0 on the same cells: S from the ratio, the flagged cell at 1 x G1 is G1
  old <- cell_cycle_label(x, method = "ploidy")
  expect_identical(old$cycle_label, c(rep("G1", 6), "S", "G1", "S", "G2", "G1"))
  # the labels change no ploidy and no other column
  expect_identical(lab$corr.ploidy, x$corr.ploidy)
  expect_identical(lab$s_phase, x$s_phase)
  expect_identical(lab$subclone, x$subclone)
})

test_that("each clone has its own G1 ploidy: tumour G1 cells at 1.2 x the stroma are G1 (1.18.0: S)", {
  stroma_g1 <- c(1.98, 1.99, 2.0, 2.0, 2.01, 2.02); stroma_g2 <- c(4.0, 4.0)
  tumour_g1 <- 2.41 + 0.01 * 0:8; tumour_g2 <- c(4.9, 4.9); tumour_s <- 3.5
  wgd <- c(4.38, 4.39, 4.4, 4.41, 4.42)                      # a clone of doubled cells without G1 cells
  p <- c(stroma_g1, stroma_g2, tumour_g1, tumour_g2, tumour_s, wgd)
  clone <- c(rep(2L, 8), rep(1L, 12), rep(3L, 5))
  s <- c(rep(FALSE, 19), TRUE, rep(FALSE, 5))
  x <- lab_sce(p, s_phase = s, subclone = clone)
  lab <- cell_cycle_label(x)
  expect_equal(lab$cycle_base, c(rep(2, 8), rep(2.45, 12), rep(4.4, 5)))
  expect_identical(lab$cycle_label, c(rep("G1", 6), "G2", "G2", rep("G1", 9), "G2", "G2", "S", rep("G1", 5)))
  expect_equal(lab$cycle_ratio[9:17], tumour_g1 / 2.45)
  # 1.18.0, all cells together: the G1 ploidy is the stroma's, the tumour G1 cells are S and its G2 cells >G2
  old <- cell_cycle_label(x, method = "ploidy")
  expect_equal(old$cycle_base, rep(2, 25))
  expect_identical(old$cycle_label[9:17], rep("S", 9))
  expect_identical(old$cycle_label[18:19], c(">G2", ">G2"))
  expect_identical(old$cycle_label[1:8], c(rep("G1", 6), "G2", "G2"))
  expect_identical(old$cycle_label[20], "S")                 # 3.5 / 2 = 1.75, from the ratio; the flag is not read
  # 1.18.0 per clone (group given) also calls the tumour G1 cells G1
  expect_identical(cell_cycle_label(x, method = "ploidy", group = "subclone")$cycle_label[9:17], rep("G1", 9))
})

test_that("the G1 ploidy comes from cells outside S phase: many S cells below the G1 peak do not move it", {
  s_cells <- seq(1.50, 1.61, by = 0.01)                      # 12 S-phase cells below the 5 G1 cells
  p <- c(rep(2, 5), s_cells, 4)
  s <- c(rep(FALSE, 5), rep(TRUE, 12), FALSE)
  x <- lab_sce(p, s_phase = s, subclone = 1L)
  lab <- cell_cycle_label(x)
  expect_equal(unique(lab$cycle_base), 2)
  expect_identical(lab$cycle_label, c(rep("G1", 5), rep("S", 12), "G2"))
  expect_equal(lab$cycle_ratio[6:17], s_cells / 2)            # S cells keep their ratio
  # without the flags the same cells set the base, and the G1 cells move up to 'between'
  nf <- cell_cycle_label(lab_sce(p, s_phase = FALSE, subclone = 1L))
  expect_lt(unique(nf$cycle_base), 1.7)
  expect_identical(nf$cycle_label[1:5], rep("between", 5))
  # 1.18.0 does not read the flag: the S cells set its base too
  old <- cell_cycle_label(x, method = "ploidy")
  expect_equal(old$cycle_base, nf$cycle_base)
  expect_identical(old$cycle_label[1:5], rep("S", 5))
})

test_that("default breaks: < 1.25 G1, [1.25, 1.75) between, [1.75, 2.3) G2, >= 2.3 >G2 (right-open)", {
  r <- c(1.25 - 1e-9, 1.25, 1.75 - 1e-9, 1.75, 2.3 - 1e-9, 2.3, 3)
  x <- lab_sce(c(rep(2, 6), 2 * r), s_phase = FALSE, subclone = 1L)
  lab <- cell_cycle_label(x)
  expect_equal(lab$cycle_ratio[-(1:6)], r)
  expect_identical(lab$cycle_label[-(1:6)], c("G1", "between", "between", "G2", "G2", ">G2", ">G2"))
  # breaks given: the same intervals at other boundaries
  r2 <- c(1.1 - 1e-9, 1.1, 1.75, 2.3, 3 - 1e-9, 3)
  lab2 <- cell_cycle_label(lab_sce(c(rep(2, 6), 2 * r2), s_phase = FALSE, subclone = 1L), breaks = c(1.1, 1.5, 3))
  expect_identical(lab2$cycle_label[-(1:6)], c("G1", "between", "G2", "G2", "G2", ">G2"))
  expect_equal(S4Vectors::metadata(lab2)$cycle_label$breaks, c(1.1, 1.5, 3))
})

test_that("clone 0 and cells without a clone get no base, no ratio and no label but S; groups need 3 cells outside S", {
  p <- c(rep(2, 6), 4,               # clone 1
         2, 3, 4, 2,                 # clone 0 (fits no clone): enough cells for a base, but it gets none
         2, 2, 2,                    # no clone (NA)
         2.4, 2.4, 3, 3, 3,          # clone 2: 2 cells outside S, 3 S cells
         2.2, 2.2, 2.2)              # clone 3: exactly 3 cells
  clone <- c(rep(1L, 7), rep(0L, 4), rep(NA_integer_, 3), rep(2L, 5), rep(3L, 3))
  s <- c(rep(FALSE, 7), FALSE, FALSE, FALSE, TRUE, FALSE, FALSE, TRUE, FALSE, FALSE, TRUE, TRUE, TRUE, rep(FALSE, 3))
  lab <- cell_cycle_label(lab_sce(p, s_phase = s, subclone = clone))
  expect_equal(lab$cycle_base[1:7], rep(2, 7))
  expect_identical(lab$cycle_label[1:7], c(rep("G1", 6), "G2"))
  # clone 0 and NA
  expect_true(all(is.na(lab$cycle_base[8:14])))
  expect_true(all(is.na(lab$cycle_ratio[8:14])))
  expect_identical(lab$cycle_label[8:14], c(NA, NA, NA, "S", NA, NA, "S"))
  # clone 2: too few cells outside S phase, so no base; its S cells are still S
  expect_true(all(is.na(lab$cycle_base[15:19])))
  expect_true(all(is.na(lab$cycle_ratio[15:19])))
  expect_identical(lab$cycle_label[15:19], c(NA, NA, "S", "S", "S"))
  # clone 3: three cells are enough
  expect_equal(lab$cycle_base[20:22], rep(2.2, 3))
  expect_identical(lab$cycle_label[20:22], rep("G1", 3))
  # a clone column of characters: "0" is clone 0 as well
  lc <- cell_cycle_label(lab_sce(p, s_phase = s, subclone = as.character(clone)))
  expect_identical(lc$cycle_label, lab$cycle_label)
  expect_equal(lc$cycle_ratio, lab$cycle_ratio)
})

test_that("group: subclone by default, else all cells with a message; FALSE = all cells; a column; invalid values fail", {
  p <- c(rep(2, 5), rep(3, 5), 4.5, 6)
  clone <- c(rep(1L, 5), rep(2L, 5), 1L, 2L)
  x <- lab_sce(p, s_phase = FALSE, subclone = clone, sample = rep(c("A", "B"), c(5, 7)))
  # default: per clone, silently
  expect_silent(d <- cell_cycle_label(x))
  expect_equal(d$cycle_base, c(rep(2, 5), rep(3, 5), 2, 3))
  expect_identical(d$cycle_label, c(rep("G1", 10), "G2", "G2"))
  expect_identical(S4Vectors::metadata(d)$cycle_label$group, "subclone")
  expect_identical(cell_cycle_label(x, group = "subclone")$cycle_label, d$cycle_label)
  # no subclone column: all cells together, with a message
  ns <- x; ns$subclone <- NULL
  expect_message(a <- cell_cycle_label(ns), "no colData subclone")
  expect_equal(a$cycle_base, rep(2, 12))
  expect_identical(a$cycle_label, c(rep("G1", 5), rep("between", 5), "G2", ">G2"))
  expect_identical(S4Vectors::metadata(a)$cycle_label$group, NA_character_)
  # FALSE: all cells together, also when the column exists, without a message
  expect_silent(f <- cell_cycle_label(x, group = FALSE))
  expect_identical(f$cycle_label, a$cycle_label)
  expect_equal(f$cycle_base, a$cycle_base)
  expect_identical(S4Vectors::metadata(f)$cycle_label$group, NA_character_)
  # another column
  sm <- cell_cycle_label(x, group = "sample")
  expect_equal(sm$cycle_base, c(rep(2, 5), rep(3, 7)))
  expect_identical(sm$cycle_label, c(rep("G1", 5), rep("G1", 5), "between", "G2"))
  expect_identical(S4Vectors::metadata(sm)$cycle_label$group, "sample")
  # invalid group
  for (g in list("nope", c("subclone", "sample"), 1, TRUE, NA_character_)) {
    expect_error(cell_cycle_label(x, group = g), "group must be the name of a colData column")
  }
  expect_error(cell_cycle_label(ns, group = "subclone"), "group must be the name of a colData column")
  # invalid breaks
  for (b in list(c(1.25, 1.75), c(1.75, 1.25, 2.3), c(1.25, 1.25, 2.3), c(1.25, NA, 2.3), c(1.25, 1.75, Inf),
                 c("1.25", "1.75", "2.3"), c(1, 2, 3, 4))) {
    expect_error(cell_cycle_label(x, breaks = b), "breaks must be three increasing numbers")
  }
  expect_error(cell_cycle_label(x, breaks = c(1.2, 1.8)), "breaks must be three increasing numbers")
  expect_error(cell_cycle_label(x, method = "nope"), "should be one of")
})

test_that("without colData s_phase the default method warns and labels no cell S", {
  p <- c(rep(2, 6), 3, 4)
  x <- lab_sce(p, subclone = 1L)
  expect_warning(lab <- cell_cycle_label(x), "no colData s_phase")
  expect_identical(lab$cycle_label, c(rep("G1", 6), "between", "G2"))
  expect_false(any(lab$cycle_label %in% "S"))
  expect_equal(lab$cycle_base, rep(2, 8))
  # the label of 1.18.0 does not need the scorer
  expect_no_warning(old <- cell_cycle_label(x, method = "ploidy"))
  expect_identical(old$cycle_label, c(rep("G1", 6), "S", "G2"))
})

# ---- method "ploidy": the label of 1.18.0 ----

test_that("method 'ploidy' keeps the 1.18.0 label: breaks 1.2 / 1.8 / 2.3, G1/S/G2/>G2, all cells, clone 0 a normal group", {
  r <- c(1.2 - 1e-9, 1.2, 1.8 - 1e-9, 1.8, 2.3 - 1e-9, 2.3)
  p <- c(rep(2, 6), 2 * r)
  s <- c(TRUE, rep(FALSE, 11))                               # a flagged cell at 1 x G1 is G1 here
  x <- lab_sce(p, s_phase = s, subclone = c(rep(1L, 6), rep(2L, 6)))
  expect_silent(lab <- cell_cycle_label(x, method = "ploidy"))
  expect_equal(lab$cycle_base, rep(2, 12))                   # group NULL: all cells, although subclone exists
  expect_equal(lab$cycle_ratio[7:12], r)
  expect_identical(lab$cycle_label, c(rep("G1", 6), "G1", "S", "S", "G2", "G2", ">G2"))
  expect_false(any(lab$cycle_label %in% "between"))
  # clone 0 is a group like any other here
  z <- lab_sce(c(rep(2, 4), rep(3, 4)), subclone = rep(c(1L, 0L), each = 4))
  lz <- cell_cycle_label(z, method = "ploidy", group = "subclone")
  expect_equal(lz$cycle_base, rep(c(2, 3), each = 4))
  expect_identical(lz$cycle_label, rep("G1", 8))
  # the replication method gives clone 0 nothing (and warns: no s_phase)
  expect_warning(rz <- cell_cycle_label(z), "no colData s_phase")
  expect_identical(rz$cycle_label, c(rep("G1", 4), rep(NA, 4)))
})

test_that("method 'ploidy' equals the code of 1.18.0 on a random object, with and without groups", {
  withr::local_seed(20261202)
  pa <- c(2 * exp(stats::rnorm(20, 0, 0.02)), stats::runif(6, 2.4, 3.6), 4 * exp(stats::rnorm(5, 0, 0.02)))
  pb <- c(3.1 * exp(stats::rnorm(15, 0, 0.02)), stats::runif(4, 3.6, 5.6), 6.2 * exp(stats::rnorm(3, 0, 0.02)))
  p0 <- stats::runif(8, 1.5, 7)
  p <- c(pa, pb, p0)
  n <- length(p)
  grp <- c(rep("a", length(pa)), rep("b", length(pb)), rep("0", length(p0)))
  src <- sample(c("excess", "hmm", "window", "too_shallow", "no_estimate"), n, replace = TRUE,
                prob = c(0.7, 0.1, 0.1, 0.05, 0.05))
  s <- sample(c(TRUE, FALSE, NA), n, replace = TRUE, prob = c(0.2, 0.7, 0.1))
  x <- lab_sce(p, src = src, s_phase = s, subclone = grp)
  called <- src %in% c("excess", "hmm", "window")
  for (g in list(NULL, "subclone")) {
    lab <- cell_cycle_label(x, method = "ploidy", group = g)
    ref <- label_1180(p, called, if (is.null(g)) rep("all", n) else grp)
    expect_identical(lab$cycle_label, ref$label)
    expect_equal(lab$cycle_ratio, ref$ratio)
    expect_equal(lab$cycle_base, ref$base)
  }
  # breaks given to the old method
  lab <- cell_cycle_label(x, method = "ploidy", group = "subclone", breaks = c(1.3, 1.7, 2.5))
  expect_identical(lab$cycle_label, label_1180(p, called, grp, breaks = c(1.3, 1.7, 2.5))$label)
})

test_that("metadata()$cycle_label records method, group, by and breaks; other metadata stays", {
  x <- lab_sce(c(rep(2, 5), 3, 4), s_phase = FALSE, subclone = 1L, sample = "A")
  S4Vectors::metadata(x)$ploidy_method <- "excess"
  d <- cell_cycle_label(x)
  expect_identical(S4Vectors::metadata(d)$cycle_label,
                   list(method = "replication", group = "subclone", by = NA_character_, breaks = c(1.25, 1.75, 2.3)))
  expect_identical(S4Vectors::metadata(d)$ploidy_method, "excess")
  expect_identical(S4Vectors::metadata(cell_cycle_label(x, method = "ploidy"))$cycle_label,
                   list(method = "ploidy", group = NA_character_, by = NA_character_, breaks = c(1.2, 1.8, 2.3)))
  expect_identical(S4Vectors::metadata(cell_cycle_label(x, group = FALSE, breaks = c(1.1, 1.6, 2.2)))$cycle_label,
                   list(method = "replication", group = NA_character_, by = NA_character_, breaks = c(1.1, 1.6, 2.2)))
  expect_identical(S4Vectors::metadata(cell_cycle_label(x, method = "ploidy", group = "sample"))$cycle_label,
                   list(method = "ploidy", group = "sample", by = NA_character_, breaks = c(1.2, 1.8, 2.3)))
  # a second run replaces the record
  dd <- cell_cycle_label(d, method = "ploidy")
  expect_identical(S4Vectors::metadata(dd)$cycle_label$method, "ploidy")
})

test_that("cells without a call get NA label and ratio, also when flagged S, and do not set the base", {
  p <- c(rep(2, 6), 1, 1, 1, 1, NA, 0, 4, 3)
  src <- c(rep("excess", 6), "too_shallow", "no_estimate", "pooled_ratio", "above_range", "excess", "excess",
           "hmm", "window")
  s <- c(rep(FALSE, 6), TRUE, TRUE, FALSE, FALSE, TRUE, FALSE, FALSE, FALSE)
  lab <- cell_cycle_label(lab_sce(p, src = src, s_phase = s, subclone = 1L))
  expect_equal(unique(lab$cycle_base), 2)                    # the four uncalled cells at 1 copy do not count
  expect_identical(lab$cycle_label, c(rep("G1", 6), rep(NA, 6), "G2", "between"))
  expect_true(all(is.na(lab$cycle_ratio[7:12])))
  expect_equal(lab$cycle_ratio[13:14], c(2, 1.5))
  # the same under the old method
  old <- cell_cycle_label(lab_sce(p, src = src, s_phase = s, subclone = 1L), method = "ploidy")
  expect_identical(old$cycle_label, c(rep("G1", 6), rep(NA, 6), "G2", "S"))
})

# ---- arguments bw and min_rel_height ----

test_that("min_rel_height and bw reach the peak finder (method 'replication')", {
  # 3 cells at 2 and 6 at 3: the peak at 2 is half as high as the one at 3
  p <- c(rep(2, 3), rep(3, 6))
  x <- lab_sce(p, s_phase = FALSE, subclone = 1L)
  d <- cell_cycle_label(x)
  expect_equal(d$cycle_base, rep(2, 9))                      # default 0.25: the peak at 2 is clear
  expect_identical(d$cycle_label, c(rep("G1", 3), rep("between", 6)))
  h <- cell_cycle_label(x, min_rel_height = 0.6)
  expect_equal(h$cycle_base, rep(3, 9))                      # 0.5 < 0.6: only the peak at 3 counts
  expect_equal(h$cycle_ratio, p / 3)
  expect_identical(h$cycle_label, rep("G1", 9))              # 2 / 3 < 1.25
  expect_equal(cell_cycle_label(x, min_rel_height = 0.4)$cycle_base, rep(2, 9))
  # bw: 4 cells at 1.9 and 8 at 2.2 (0.21 apart on the log2 scale) are two peaks with bw 0.05, one with bw 0.2
  pb <- c(rep(1.9, 4), rep(2.2, 8))
  xb <- lab_sce(pb, s_phase = FALSE, subclone = 1L)
  expect_equal(cell_cycle_label(xb)$cycle_base, rep(1.9, 12))
  wide <- cell_cycle_label(xb, bw = 0.2)
  expect_equal(wide$cycle_base, rep(2.2, 12))                # median of the cells within 15% of the merged peak
  expect_identical(wide$cycle_label, rep("G1", 12))
})

test_that("method 'ploidy' passes bw and min_rel_height on like 1.18.0 (reference with the same values)", {
  p <- c(rep(1.9, 4), rep(2.2, 8), 2.9, 4.0, 4.4, rep(2, 3), rep(3, 6))
  grp <- c(rep("a", 15), rep("b", 9))
  called <- rep(TRUE, length(p))
  x <- lab_sce(p, s_phase = FALSE, subclone = 1L, sample = grp)
  # all cells together (group NULL) on the cells of a; per sample on all cells
  for (cs in list(list(j = 1:15, g = NULL), list(j = seq_along(p), g = "sample"))) {
    j <- cs$j; g <- cs$g
    gr <- if (is.null(g)) rep("all", length(j)) else grp[j]
    def <- label_1180(p[j], called[j], gr)
    for (a in list(list(bw = 0.2), list(min_rel_height = 0.6), list(bw = 0.2, min_rel_height = 0.6))) {
      ref <- do.call(label_1180, c(list(p[j], called[j], gr), a))
      info <- paste(if (is.null(g)) "all cells" else g, paste(names(a), unlist(a), collapse = ", "))
      expect_false(isTRUE(all.equal(ref$base, def$base)), info = info)   # the case tells the arguments apart
      lab <- do.call(cell_cycle_label, c(list(x[, j], method = "ploidy", group = g), a))
      expect_equal(lab$cycle_base, ref$base, info = info)
      expect_equal(lab$cycle_ratio, ref$ratio, info = info)
      expect_identical(lab$cycle_label, ref$label, info = info)
    }
  }
  # the two cases in numbers (per sample): bw 0.2 moves the base of a to 2.2, min_rel_height 0.6 that of b to 3
  expect_equal(unique(cell_cycle_label(x, method = "ploidy", group = "sample", bw = 0.2)$cycle_base[1:15]), 2.2)
  expect_equal(unique(cell_cycle_label(x, method = "ploidy", group = "sample", min_rel_height = 0.6)$cycle_base[16:24]), 3)
})

# ---- the value 0: clone 0 only in a clone column ----

test_that("value 0 in a group column that is not a clone column is a normal group; in subclone or a column of metadata()$clones it is clone 0", {
  p <- c(rep(2, 4), 3, rep(3, 4), 6)
  x <- lab_sce(p, s_phase = FALSE, subclone = 1L, sample = rep(c("A", "0"), each = 5), batch = rep(c(1L, 0L), each = 5))
  for (g in c("sample", "batch")) {
    lab <- cell_cycle_label(x, group = g)
    expect_equal(lab$cycle_base, rep(c(2, 3), each = 5), info = g)
    expect_equal(lab$cycle_ratio, p / rep(c(2, 3), each = 5), info = g)
    expect_identical(lab$cycle_label, c(rep("G1", 4), "between", rep("G1", 4), "G2"), info = g)
  }
  # the same values in subclone: clone 0 gets no base, no ratio, no label
  z <- lab_sce(p, s_phase = FALSE, subclone = rep(c(1L, 0L), each = 5))
  lz <- cell_cycle_label(z)
  expect_equal(lz$cycle_base, c(rep(2, 5), rep(NA_real_, 5)))
  expect_true(all(is.na(lz$cycle_ratio[6:10])))
  expect_identical(lz$cycle_label, c(rep("G1", 4), "between", rep(NA_character_, 5)))
  # a column named in metadata()$clones (as consensus_clones records it) is a clone column; sample stays a group
  S4Vectors::metadata(x)$clones <- list(batch = list(method = "consensus"))
  lb <- cell_cycle_label(x, group = "batch")
  expect_equal(lb$cycle_base, c(rep(2, 5), rep(NA_real_, 5)))
  expect_identical(lb$cycle_label, c(rep("G1", 4), "between", rep(NA_character_, 5)))
  expect_equal(cell_cycle_label(x, group = "sample")$cycle_base, rep(c(2, 3), each = 5))
  # method 'ploidy' reads no clone column: 0 is a group there too
  expect_equal(cell_cycle_label(x, method = "ploidy", group = "batch")$cycle_base, rep(c(2, 3), each = 5))
})

test_that("value 0 in a clone column written by consensus_clones(column_name = 'cl') gets no base; a plain column 'cl' would", {
  ex <- clone_example(n_garbled = 10)                        # 10 garbled low-depth cells: most fit no clone
  r <- suppressMessages(consensus_clones(ex$sce, column_name = "cl"))
  expect_false("subclone" %in% names(SummarizedExperiment::colData(r)))
  expect_true("cl" %in% names(S4Vectors::metadata(r)$clones))
  z <- r$cl %in% 0L
  expect_gte(sum(z), 3)                                      # enough cells for a base if 0 were a group
  lab <- cell_cycle_label(r, group = "cl")
  expect_true(all(is.na(lab$cycle_base[z])))
  expect_true(all(is.na(lab$cycle_ratio[z])))
  expect_true(all(is.na(lab$cycle_label[z])))
  expect_false(anyNA(lab$cycle_base[!z]))                    # every clone of the object has a G1 ploidy
  expect_true(all(lab$cycle_label[!z] == "G1"))
  # an S-flagged cell of clone 0 is S
  r3 <- r; r3$s_phase[which(z)[1]] <- TRUE
  expect_identical(cell_cycle_label(r3, group = "cl")$cycle_label[which(z)[1]], "S")
  # without the record in metadata()$clones the column is an ordinary group and 0 gets a base
  r2 <- r; S4Vectors::metadata(r2)$clones <- NULL
  l2 <- cell_cycle_label(r2, group = "cl")
  expect_false(anyNA(l2$cycle_base[z]))
  expect_equal(l2$cycle_base[!z], lab$cycle_base[!z])
})

# ---- the G1 ploidy outside S phase, as numbers ----

test_that("the G1 ploidy outside S phase is the median of the G1 cells (literal values); s_phase NA cells count", {
  g1 <- c(1.97, 1.99, 2.00, 2.01, 2.08)                      # median 2.00; the density peak is not exactly at 2.00
  s_cells <- seq(1.50, 1.61, by = 0.01)                      # 12 S cells below G1: the highest peak
  p <- c(g1, 2.9, 4.0, s_cells,                              # clone 1: G1, a 'between' cell, a G2 cell, S cells
         3, 3, 3, 3.1, 3.1)                                  # clone 2: three cells not scored (NA) and two FALSE
  clone <- c(rep(1L, 19), rep(2L, 5))
  s <- c(rep(FALSE, 7), rep(TRUE, 12), NA, NA, NA, FALSE, FALSE)
  lab <- cell_cycle_label(lab_sce(p, s_phase = s, subclone = clone))
  expect_equal(lab$cycle_base, c(rep(2, 19), rep(3, 5)))     # 2.9 (45% above) is outside the 15% window
  expect_identical(lab$cycle_label, c(rep("G1", 5), "between", "G2", rep("S", 12), rep("G1", 5)))
  expect_equal(lab$cycle_ratio[1:7], c(g1, 2.9, 4.0) / 2)
  # without the flags the 12 S cells set the base of clone 1: their median, 1.555
  nf <- cell_cycle_label(lab_sce(p, s_phase = FALSE, subclone = clone))
  expect_equal(nf$cycle_base, c(rep(1.555, 19), rep(3, 5)))
})

# ---- factor group columns ----

test_that("factor group columns: level '0' of a factor subclone is clone 0, whatever the order of the levels", {
  p <- c(rep(2, 4), 3, rep(3, 4), 6, rep(2.5, 3), 2, 2, 2)
  cl_int <- c(rep(1L, 5), rep(0L, 5), rep(2L, 3), rep(NA_integer_, 3))
  x <- lab_sce(p, s_phase = FALSE, subclone = cl_int)
  ref <- cell_cycle_label(x)
  expect_equal(ref$cycle_base, c(rep(2, 5), rep(NA_real_, 5), rep(2.5, 3), rep(NA_real_, 3)))
  expect_identical(ref$cycle_label, c(rep("G1", 4), "between", rep(NA_character_, 5), rep("G1", 3), rep(NA_character_, 3)))
  for (lv in list(c("0", "1", "2"), c("2", "1", "0"), c("1", "2", "0", "7"))) {
    xf <- x; xf$subclone <- factor(as.character(cl_int), levels = lv)
    lf <- cell_cycle_label(xf)
    info <- paste(lv, collapse = ",")
    expect_equal(lf$cycle_base, ref$cycle_base, info = info)
    expect_equal(lf$cycle_ratio, ref$cycle_ratio, info = info)
    expect_identical(lf$cycle_label, ref$cycle_label, info = info)
  }
  # a factor sample column with a level '0' is grouped by its values; '0' is a normal group
  x$sample <- factor(c(rep("A", 5), rep("0", 5), rep("B", 3), rep("A", 3)), levels = c("B", "0", "A"))
  expect_equal(cell_cycle_label(x, group = "sample")$cycle_base, c(rep(2, 5), rep(3, 5), rep(2.5, 3), rep(2, 3)))
  # method 'ploidy': level '0' of a factor subclone is a group like any other
  xf <- x; xf$subclone <- factor(as.character(cl_int), levels = c("2", "1", "0"))
  expect_equal(cell_cycle_label(xf, method = "ploidy", group = "subclone")$cycle_base,
               c(rep(2, 5), rep(3, 5), rep(2.5, 3), rep(NA_real_, 3)))
})

# ---- method "ploidy": NA groups, group FALSE, no subclone column ----

test_that("method 'ploidy': NA in the group column gets no base; group FALSE = all cells; no subclone column gives no message", {
  p <- c(rep(2, 5), 3.1, 4, rep(2.4, 4), 4.8, rep(2.2, 4))
  smp <- c(rep("A", 7), rep("B", 5), rep(NA, 4))
  called <- rep(TRUE, length(p))
  x <- lab_sce(p, s_phase = FALSE, sample = smp)               # no subclone column
  expect_silent(lab <- cell_cycle_label(x, method = "ploidy", group = "sample"))
  ref <- label_1180(p, called, smp)
  expect_equal(lab$cycle_base, ref$base)
  expect_equal(lab$cycle_ratio, ref$ratio)
  expect_identical(lab$cycle_label, ref$label)
  expect_equal(lab$cycle_base, c(rep(2, 7), rep(2.4, 5), rep(NA_real_, 4)))
  expect_identical(lab$cycle_label, c(rep("G1", 5), "S", "G2", rep("G1", 4), "G2", rep(NA_character_, 4)))
  # group FALSE and NULL: all cells together, silently, also without subclone and s_phase
  y <- x; y$s_phase <- NULL
  r_all <- label_1180(p, called, rep("all", length(p)))
  expect_silent(f <- cell_cycle_label(y, method = "ploidy", group = FALSE))
  expect_silent(n <- cell_cycle_label(y, method = "ploidy"))
  for (o in list(f, n)) {
    expect_equal(o$cycle_base, r_all$base)
    expect_identical(o$cycle_label, r_all$label)
    expect_identical(S4Vectors::metadata(o)$cycle_label$group, NA_character_)
  }
  expect_equal(unique(f$cycle_base), 2)
  # with a subclone column, group FALSE ignores it under 'ploidy' as well
  w <- lab_sce(p, s_phase = FALSE, subclone = rep(1:2, length.out = length(p)))
  expect_silent(fw <- cell_cycle_label(w, method = "ploidy", group = FALSE))
  expect_equal(fw$cycle_base, r_all$base)
  expect_identical(fw$cycle_label, r_all$label)
})

# ---- readers of the label: plot order and drawing with "between" ----

# profile_sce() (helper-synthetic.R) with bins of different depth, so that every fit of the scatter pages has a slope
# (as varied_sce() of test-plot-scatter.R)
varied_profiles <- function(cn_list, mu = 250, g = 0.98) {
  sce <- profile_sce(cn_list, mu = mu, g = g)
  f <- seq(0.5, 1.5, length.out = nrow(sce))
  for (a in c("overlap_E_panel", "overlap_C", "overlap_N")) {
    SummarizedExperiment::assay(sce, a) <- SummarizedExperiment::assay(sce, a) * f
  }
  N <- SummarizedExperiment::assay(sce, "overlap_N"); k <- SummarizedExperiment::assay(sce, "hmm_cn")
  SummarizedExperiment::assay(sce, "overlap_D_sig") <- mu * N * (N - 1) / 500000 / k + 3
  sce
}

# seven cells whose label order differs from their ploidy order: G2, between, G1, S, >G2, between, none
order_sce <- function() {
  sce <- varied_profiles(list(rep(4, 300), rep(3, 300), rep(2, 300), rep(3, 300), rep(6, 300), rep(3, 300), rep(1, 300)))
  sce$hmm_ploidy <- c(4.1, 3.2, 2.0, 2.6, 6.0, 3.0, 1.0)
  sce$cycle_label <- c("G2", "between", "G1", "S", ">G2", "between", NA)
  sce
}
expected_order <- c(3L, 4L, 6L, 2L, 1L, 5L, 7L)              # G1, S, between (by ploidy), G2, >G2, no label

test_that("cycle_levels put 'between' after S and before G2; scatter_order follows them", {
  expect_identical(cycle_levels, c("G1", "S", "between", "G2", ">G2"))
  sce <- order_sce()
  expect_identical(scatter_order(sce, NULL, TRUE), expected_order)
  expect_identical(scatter_order(sce, NULL, FALSE), 1:7)
  expect_identical(scatter_order(sce, c("cell1", "cell2", "cell4"), TRUE), c(4L, 2L, 1L))
})

test_that("plot_cn_qc puts the 'between' pages after S and before G2", {
  sce <- order_sce()
  pages <- character(0)
  local_mocked_bindings(plot_cn_profile = function(prof, title, subtitle = NULL) {
    pages <<- c(pages, title)
    ggplot2::ggplot()
  })
  f <- withr::local_tempfile(fileext = ".pdf")
  expect_equal(plot_cn_qc(sce, f), f)
  expect_identical(pages, colnames(sce)[expected_order])
})

test_that("plot_cn_heatmaps orders the rows with 'between' after S and gives it a colour", {
  sce <- order_sce()
  cyc <- NULL
  orig <- ComplexHeatmap::rowAnnotation
  local_mocked_bindings(rowAnnotation = function(...) {
    a <- list(...)
    cyc <<- a$cycle
    expect_true(all(stats::na.omit(a$cycle) %in% names(a$col$cycle)))
    orig(...)
  }, .package = "ComplexHeatmap")
  f <- withr::local_tempfile(fileext = ".pdf")
  expect_equal(plot_cn_heatmaps(sce, f), f)
  expect_identical(cyc, sce$cycle_label[expected_order])
})

test_that("labels made by cell_cycle_label with 'between' are drawn by every QC plot", {
  sce <- varied_profiles(list(rep(2, 300), rep(2, 300), rep(2, 300), rep(2, 300), c(rep(2, 150), rep(4, 150)),
                              rep(3, 300), rep(4, 300)))
  sce$s_phase <- c(rep(FALSE, 5), TRUE, FALSE)
  sce$subclone <- 1L
  sce <- cell_cycle_label(sce)
  expect_identical(sce$cycle_label, c(rep("G1", 4), "between", "S", "G2"))
  f <- withr::local_tempfile(fileext = ".pdf")
  expect_no_error(plot_cn_qc(sce, f))
  expect_gt(file.size(f), 10000)
  fh <- withr::local_tempfile(fileext = ".pdf")
  expect_no_error(plot_cn_heatmaps(sce, fh))
  expect_gt(file.size(fh), 10000)
  for (fun in list(plot_rate_scatter, plot_count_scatter, plot_overlap_scatter, plot_adjacency_scatter)) {
    fs <- withr::local_tempfile(fileext = ".pdf")
    expect_no_error(fun(sce, fs))
    expect_gt(file.size(fs), 5000)
  }
})

# number of pages of a PDF written by grDevices::pdf(), counted from its page objects (/Type /Page, not /Pages)
pdf_pages <- function(f) {
  r <- readBin(f, "raw", file.size(f))
  m <- gregexpr("/Type\\s*/Page[^s]", rawToChar(r[r != as.raw(0)]), useBytes = TRUE)[[1]]
  sum(m > 0)
}

test_that("the scatter pages draw the 'between' cell: one page per cell, the data of every cell read in label order", {
  sce <- varied_profiles(list(rep(2, 300), rep(2, 300), rep(2, 300), rep(2, 300), c(rep(2, 150), rep(4, 150)),
                              rep(3, 300), rep(4, 300)))
  sce$s_phase <- c(rep(FALSE, 5), TRUE, FALSE)
  sce$subclone <- 1L
  sce <- cell_cycle_label(sce)
  bt <- which(sce$cycle_label %in% "between")
  expect_identical(bt, 5L)
  ord <- scatter_order(sce, NULL, TRUE)
  expect_identical(ord, c(1:4, 6L, 5L, 7L))                  # G1 cells, S, between, G2
  # the per-cell drawing: pair_data (rate and count pages) and scatter_data (overlap and adjacency pages) once per page
  orig_pair <- pair_data
  orig_scatter <- scatter_data
  drawn <- integer(0)
  local_mocked_bindings(
    pair_data = function(sbird_sce, j, ...) { drawn <<- c(drawn, j); orig_pair(sbird_sce, j, ...) },
    scatter_data = function(sbird_sce, j, ...) { drawn <<- c(drawn, j); orig_scatter(sbird_sce, j, ...) }
  )
  funs <- list(rate = plot_rate_scatter, count = plot_count_scatter, overlap = plot_overlap_scatter,
               adjacency = plot_adjacency_scatter)
  for (nm in names(funs)) {
    drawn <- integer(0)
    fs <- withr::local_tempfile(fileext = ".pdf")
    expect_equal(funs[[nm]](sce, fs), fs, info = nm)
    expect_identical(drawn, ord, info = nm)
    expect_true(bt %in% drawn, info = nm)
    expect_equal(pdf_pages(fs), ncol(sce), info = nm)
  }
  # the 'between' cell alone: one page, drawn
  for (nm in c("rate", "overlap")) {
    drawn <- integer(0)
    fb <- withr::local_tempfile(fileext = ".pdf")
    funs[[nm]](sce, fb, cells = colnames(sce)[bt])
    expect_identical(drawn, bt, info = nm)
    expect_equal(pdf_pages(fb), 1, info = nm)
  }
})
