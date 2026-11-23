# sphase_score() and bin_rt_track() (1.8.0, module 2) on synthetic songbird-like objects. No real data.

# 4 autosomes x 500 bins of 500 kb with a known RT proxy (smooth waves plus chromosome offsets, SD 1), GC
# correlated with it (r about 0.45), mappability, and a shared per-bin capture weight with a GC bias.
sp_bins <- function(seed = 11) withr::with_seed(seed, {
  nb_chr <- 500; L <- 5e5
  ci <- rep(1:4, each = nb_chr)
  x <- rep(seq_len(nb_chr), 4)
  ph <- stats::runif(8, 0, 2 * pi)
  raw <- sin(2 * pi * x / 60 + ph[ci]) + 0.6 * sin(2 * pi * x / 17 + ph[4 + ci]) + c(1, 0, 0, -1)[ci]
  rt <- (raw - mean(raw)) / stats::sd(raw)
  gc <- 0.42 + 0.02 * (0.5 * rt + stats::rnorm(length(rt)))
  gcz <- (gc - mean(gc)) / stats::sd(gc)
  data.frame(chr = as.character(ci), start = (x - 1) * L + 1, end = x * L, gc = gc,
             mappability = stats::runif(length(rt), 0.8, 1), rt = rt, gcz = gcz,
             w = exp(0.2 * gcz + stats::rnorm(length(rt), sd = 0.1)), stringsAsFactors = FALSE)
})

# Cells of known type: G1 (2 copies), G2 and multi (4 copies, flat), S (copies 3 exp(b rt): depth and C/E rise
# with RT), gc (G1 with a depth tilt along GC only), aneu (G1 with chromosome 1 at 3 copies; chromosome 1 replicates
# early in this proxy), artefact (G1 with a depth tilt along RT but C/E falling). Depth is Poisson with 5%
# log-normal extra noise; E = lambda^2 / 400; C ~ Poisson((k - 1)/k E); segmented = 1.7 k.
sp_sce <- function(types, frags, b = rep(0.07, length(types)), wells = rep(1, length(types)), bins = sp_bins(),
                   seed = 100) {
  nb <- nrow(bins)
  cells <- lapply(seq_along(types), function(j) withr::with_seed(seed + j, {
    ty <- types[j]
    k <- switch(ty, S = 3 * exp(b[j] * bins$rt), aneu = ifelse(bins$chr == "1", 3, 2), G2 = , multi = rep(4, nb),
                rep(2, nb))
    extra <- switch(ty, gc = exp(0.3 * (if (j %% 2) 1 else -1) * bins$gcz), artefact = exp(b[j] * bins$rt), rep(1, nb))
    ce <- if (ty == "artefact") exp(-0.04 * bins$rt) else rep(1, nb)
    p <- bins$w * k * extra
    lam <- frags[j] * p / sum(p) * exp(stats::rnorm(nb, sd = 0.05))
    E <- lam^2 / 400
    list(N = stats::rpois(nb, lam), C = stats::rpois(nb, (k - 1) / k * E * ce), E = E, seg = 1.7 * k)
  }))
  mk <- function(a) do.call(cbind, lapply(cells, `[[`, a))
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(
    overlap_N = mk("N"), overlap_C = mk("C"), overlap_E_panel = mk("E"), segmented = mk("seg")))
  rd <- SummarizedExperiment::rowData(sce)
  for (nm in c("chr", "start", "end", "gc", "mappability")) rd[[nm]] <- bins[[nm]]
  rd$overlap_bin_set <- TRUE
  rd$rt_true <- bins$rt
  SummarizedExperiment::rowData(sce) <- rd
  colnames(sce) <- sprintf("cell%02d-R%02d-C%02d", seq_along(types), seq_along(types), 1L)
  sce$type <- types
  sce$wells <- wells
  sce$frags_planned <- frags
  sce
}

# the population: 73 scored cells (>= 2e5 fragments) and 3 shallow ones
sp_pop <- local({
  types <- c(rep("G1", 36), rep("G2", 10), rep("S", 12), "S", rep("gc", 5), "aneu", "artefact", rep("multi", 6),
             "G1", "G1", "G1", "G1")
  n <- length(types)
  frags <- withr::with_seed(3, stats::runif(n, 4.2e5, 8e5))
  frags[types == "S"][13] <- 2.4e5          # one shallow S cell: s_power "low"
  frags[(n - 3):n] <- c(3e5, 1.5e5, 1.5e5, 5e4)
  b <- withr::with_seed(4, ifelse(types == "S", stats::runif(n, 0.05, 0.1), 0.07))
  wells <- ifelse(types == "multi", 2, 1)
  list(sce = sp_sce(types, frags, b = b, wells = wells), b = b, types = types, frags = frags)
})
# sphase_score calls set.seed(); keep the global random state of the test session unchanged
sp_res <- withr::with_preserve_seed(sphase_score(sp_pop$sce, rt = "rt_true", cells_per_well = "wells"))
sp_cd <- SummarizedExperiment::colData(sp_res)
sp_n <- unname(colSums(SummarizedExperiment::assay(sp_pop$sce, "overlap_N")))

# a smaller population (25 deep cells) for the input checks and edge cases, run with few rotations
sp_small <- local({
  types <- c(rep("G1", 16), rep("G2", 4), rep("S", 4), "aneu")
  list(sce = sp_sce(types, withr::with_seed(13, stats::runif(length(types), 4.2e5, 8e5)), seed = 300), types = types)
})

test_that("sphase_score flags S cells and leaves G1, G2, GC-tilted and aneuploid cells alone", {
  ty <- sp_pop$types
  s <- ty == "S"
  expect_true(all(sp_cd$s_phase[s]))
  expect_true(all(sp_cd$s_phase_depth[s]))
  expect_true(all(abs(sp_cd$s_rt_slope[s] - sp_pop$b[s]) < 0.01))
  expect_true(all(sp_cd$s_ce_slope[s] > 0))
  ctl <- ty %in% c("G1", "G2", "gc", "aneu") & sp_n >= 2e5
  expect_true(sum(ctl) >= 50)
  expect_false(anyNA(sp_cd$s_phase[ctl]))
  expect_false(any(sp_cd$s_phase[ctl]))
  expect_false(any(sp_cd$s_phase_depth[ctl]))
  expect_true(all(abs(sp_cd$s_rt_slope[ctl]) < 0.01))
  # depth tilts along RT while C/E falls: depth-only flag, but not the full rule
  a <- ty == "artefact"
  expect_true(sp_cd$s_phase_depth[a])
  expect_false(sp_cd$s_phase[a])
  expect_lt(sp_cd$s_ce_slope[a], 0)
})

test_that("sphase_score: calls only for deep single-cell wells, power labels, threshold per cell", {
  ty <- sp_pop$types
  multi <- ty == "multi"
  expect_true(all(sp_cd$s_uncalibrated[multi]))
  expect_false(any(sp_cd$s_uncalibrated[!multi]))
  expect_true(all(is.na(sp_cd$s_phase[multi])) && all(is.na(sp_cd$s_phase_depth[multi])))
  expect_true(all(is.finite(sp_cd$s_rt_slope[multi])))
  shallow <- sp_n < 2e5
  expect_equal(sum(shallow), 3)
  expect_true(all(is.na(sp_cd$s_rt_slope[shallow])) && all(is.na(sp_cd$s_phase[shallow])))
  expect_equal(sp_cd$s_power, ifelse(sp_n < 1e5, NA_character_, ifelse(sp_n < 4e5, "low", "ok")))
  expect_true(all(c("ok", "low") %in% sp_cd$s_power) && anyNA(sp_cd$s_power))
  # the shallow S cell (2.4e5 fragments) is still found, with power "low"
  s_low <- ty == "S" & sp_n < 4e5
  expect_equal(sum(s_low), 1)
  expect_equal(sp_cd$s_power[s_low], "low")
  expect_true(sp_cd$s_phase[s_low])
  expect_true(all(is.finite(sp_cd$s_t99)) && length(unique(sp_cd$s_t99)) == 1)
})

test_that("sphase_score records the reference, null and false-positive rates per group", {
  md <- S4Vectors::metadata(sp_res)$sphase
  expect_s3_class(md, "data.frame")
  expect_true(all(c("group", "reference", "n_cells", "n_ref", "n_null_cells", "t99", "t99_lo", "t99_hi", "fp_full",
                    "fp_depth", "ref_tilt", "low_mode_tilt", "ce_base_rate", "n_bins") %in% names(md)))
  expect_equal(nrow(md), 1)
  expect_equal(md$reference, "two_pass")
  expect_equal(md$ref_k_source, "pooled_ratio")
  expect_lt(abs(md$low_mode_tilt), 0.005)
  expect_equal(attr(md, "params")$shift_bins, c(400L, 1600L))
  expect_equal(md$n_cells, length(sp_pop$types))
  expect_equal(md$n_scored, sum(sp_n >= 2e5))
  expect_equal(md$n_bins, 2000)
  expect_equal(md$n_ref, sum(sp_cd$s_ref))
  # pass-1 flags (S cells and the artefact) leave the reference and the null
  expect_false(any(sp_cd$s_ref[sp_pop$types %in% c("S", "artefact")]))
  expect_true(all(sp_cd$s_ref[sp_pop$types %in% c("G1", "G2") & sp_n >= 2e5]))
  expect_equal(md$n_null_cells, md$n_ref)
  expect_true(md$t99 > 1.5 && md$t99 < 4)
  expect_true(md$t99_lo <= md$t99 && md$t99 <= md$t99_hi)
  expect_lt(md$fp_full, 0.01)
  expect_lt(md$fp_depth, 0.05)
  expect_lt(abs(md$ref_tilt), 0.005)
  expect_true(md$ce_base_rate > 0 && md$ce_base_rate < 1)
  expect_equal(sp_cd$s_t99[1], md$t99)
})

test_that("sphase_score is reproducible with a seed and does not depend on n_cpu", {
  cols <- c("s_rt_slope", "s_rt_t", "s_ce_slope", "s_ce_t", "s_t99", "s_phase", "s_phase_depth", "s_power", "s_ref",
            "s_uncalibrated")
  run <- function(...) sphase_score(sp_pop$sce, rt = SummarizedExperiment::rowData(sp_pop$sce)$rt_true,
                                    cells_per_well = "wells", n_rot = 6L, n_boot = 50L, ...)
  r1 <- run(seed = 5L)
  r2 <- run(seed = 5L)
  r3 <- run(seed = 5L, n_cpu = 2L)
  r4 <- run(seed = 6L)
  cd <- function(r) as.data.frame(SummarizedExperiment::colData(r)[, cols])
  expect_identical(cd(r1), cd(r2))
  expect_identical(S4Vectors::metadata(r1)$sphase, S4Vectors::metadata(r2)$sphase)
  expect_identical(cd(r1), cd(r3))
  expect_identical(S4Vectors::metadata(r1)$sphase, S4Vectors::metadata(r3)$sphase)
  expect_false(identical(S4Vectors::metadata(r1)$sphase$t99, S4Vectors::metadata(r4)$sphase$t99))
  # pass-2 fits do not use the random numbers
  expect_identical(r1$s_rt_slope, r4$s_rt_slope)
})

test_that("sphase_score: ce_check = FALSE turns the depth-only artefact into a call", {
  r <- sphase_score(sp_pop$sce, rt = "rt_true", cells_per_well = "wells", ce_check = FALSE, n_rot = 4L, n_boot = 20L)
  a <- sp_pop$types == "artefact"
  expect_true(r$s_phase[a])
  expect_false(any(r$s_phase[sp_pop$types %in% c("G1", "G2", "gc", "aneu")], na.rm = TRUE))
})

test_that("sphase_score: the modal-level mask keeps a cell with an early-replicating gain unflagged", {
  a <- sp_pop$types == "aneu"
  expect_false(sp_cd$s_phase_depth[a])
  r <- sphase_score(sp_pop$sce, rt = "rt_true", cells_per_well = "wells", mask_dev = 10, n_rot = 4L, n_boot = 20L)
  expect_gt(r$s_rt_slope[a], 0.015)
  expect_gt(r$s_rt_slope[a], sp_cd$s_rt_slope[a] + 0.015)
})

test_that("sphase_score: lowest_mode reference from wc_K or the pooled ratio, with a fallback to two_pass", {
  ty <- sp_pop$types
  sce <- sp_pop$sce
  k <- withr::with_seed(9, ifelse(ty %in% c("G2", "multi"), 4, ifelse(ty == "S", 3, 2)) * exp(stats::rnorm(length(ty), sd = 0.02)))
  sce$wc_K <- k
  r <- sphase_score(sce, rt = "rt_true", cells_per_well = "wells", reference = "lowest_mode", n_rot = 4L, n_boot = 20L)
  md <- S4Vectors::metadata(r)$sphase
  expect_equal(md$reference, "lowest_mode")
  expect_equal(md$ref_k_source, "wc_K")
  deep <- sp_n >= 2e5
  expect_false(any(r$s_ref[ty %in% c("G2", "multi", "S")]))
  expect_true(all(r$s_ref[ty %in% c("G1", "gc", "aneu") & deep]))
  expect_equal(md$n_ref, sum(r$s_ref))
  expect_true(all(r$s_phase[ty == "S"]))
  expect_false(any(r$s_phase[ty %in% c("G1", "G2", "gc", "aneu")], na.rm = TRUE))

  # without wc_K or hmm_ploidy: the pooled ratio 1/(1 - sum C / sum E) puts G1 at 2 and G2 at 4
  r2 <- sphase_score(sp_pop$sce, rt = "rt_true", cells_per_well = "wells", reference = "lowest_mode", n_rot = 4L,
                     n_boot = 20L)
  md2 <- S4Vectors::metadata(r2)$sphase
  expect_equal(md2$ref_k_source, "pooled_ratio")
  expect_equal(md2$reference, "lowest_mode")
  expect_false(any(r2$s_ref[ty %in% c("G2", "multi", "S")]))
  expect_true(all(r2$s_ref[ty == "G1" & deep]))

  # fewer than 10 cells in the lowest mode: two_pass with a warning
  sce3 <- sp_pop$sce
  sce3$wc_K <- ifelse(seq_along(ty) %in% which(ty == "G1")[1:8], 2, NA_real_)
  expect_warning(r3 <- sphase_score(sce3, rt = "rt_true", cells_per_well = "wells", reference = "lowest_mode",
                                    n_rot = 4L, n_boot = 20L), "lowest mode")
  expect_equal(S4Vectors::metadata(r3)$sphase$reference, "two_pass_fallback")
  expect_identical(r3$s_ref, sp_cd$s_ref)
  expect_identical(r3$s_rt_slope, sp_cd$s_rt_slope)
})

test_that("sphase_score scores groups separately and leaves cells without a group unscored", {
  sce <- sp_pop$sce
  n <- ncol(sce)
  grp <- ifelse(seq_len(n) %% 2 == 0, "A", "B")
  grp[n - 4] <- NA                                     # the 3e5 G1 cell
  sce$exp <- grp
  r <- sphase_score(sce, rt = "rt_true", group = "exp", cells_per_well = "wells", n_rot = 4L, n_boot = 20L)
  md <- S4Vectors::metadata(r)$sphase
  expect_setequal(md$group, c("A", "B"))
  expect_equal(sum(md$n_cells), n - 1)
  for (g in c("A", "B")) expect_equal(unique(r$s_t99[grp %in% g]), md$t99[md$group == g])
  expect_true(is.na(r$s_phase[n - 4]) && is.na(r$s_rt_slope[n - 4]) && is.na(r$s_t99[n - 4]))
  expect_true(all(r$s_phase[sp_pop$types == "S"]))
})

# The prototype's logic (p13c_lib.R sphase_v3 with p13_lib.R rt_fit_cell / median_ref / rotate and p13b_lib.R
# nonmodal_keep / s_rule_v2), copied with its formula glm() fits and data.table-free bookkeeping. Its hard-coded
# thresholds (0.015, 3, 0.99, 0.2, 200) are arguments here, so that non-default values can be checked too; the
# rotation range stays 400:(nb - 400) (min_shift_bp = 2e8 at 500 kb bins).
sp_proto <- function(sce, n_rot, seed, slope_min = 0.015, t_floor = 3, t_quantile = 0.99, mask_dev = 0.2,
                     min_bins = 200) {
  A <- lapply(c(N = "overlap_N", C = "overlap_C", E = "overlap_E_panel", S = "segmented"),
              function(a) as.matrix(SummarizedExperiment::assay(sce, a)))
  rd <- SummarizedExperiment::rowData(sce)
  gc <- rd$gc; rt <- rd$rt_true
  frags <- colSums(A$N, na.rm = TRUE)
  P <- sweep(A$N, 2, pmax(frags, 1), "/")
  rotate <- function(v, k) { n <- length(v); v[((seq_len(n) - 1 + k) %% n) + 1] }
  median_ref <- function(P, ids) apply(P[, ids, drop = FALSE], 1, stats::median, na.rm = TRUE)
  nonmodal_keep <- function(sg, okn) { os <- okn & is.finite(sg) & sg > 0; if (sum(os) < 100) return(okn)
    lev <- stats::median(sg[os]); okn & is.finite(sg) & abs(sg / lev - 1) <= mask_dev }
  rt_fit_cell <- function(n, ref, tot, rt, gc, cc = NULL, ee = NULL, keep) {
    gcc <- (gc - mean(gc, na.rm = TRUE)) / stats::sd(gc, na.rm = TRUE)
    med <- stats::median(n[is.finite(n) & n > 0]); ok <- keep & is.finite(n) & n >= 0.1 * med & is.finite(ref) & ref > 0 & is.finite(rt) & is.finite(gcc)
    out <- c(b_dep = NA_real_, t_dep = NA_real_, b_ce = NA_real_, t_ce = NA_real_)
    if (sum(ok) < min_bins) return(out)
    fd <- tryCatch(stats::glm(n[ok] ~ rt[ok] + gcc[ok] + I(gcc[ok]^2), offset = log(ref[ok] * tot), family = stats::quasipoisson()), error = function(e) NULL)
    if (!is.null(fd)) { s <- summary(fd)$coefficients; out[c("b_dep", "t_dep")] <- s[2, c(1, 3)] }
    if (!is.null(cc)) { ok2 <- ok & is.finite(cc) & is.finite(ee) & ee > 0
      fc <- tryCatch(stats::glm(cc[ok2] ~ rt[ok2] + gcc[ok2] + I(gcc[ok2]^2), offset = log(ee[ok2]), family = stats::quasipoisson()), error = function(e) NULL)
      if (!is.null(fc)) { s <- summary(fc)$coefficients; out[c("b_ce", "t_ce")] <- s[2, c(1, 3)] } }
    out
  }
  s_rule_v2 <- function(b_dep, t_dep, b_ce, t99) is.finite(b_dep) & b_dep > slope_min & t_dep > pmax(t99, t_floor) & is.finite(b_ce) & b_ce > 0
  fit_one <- function(j, ref, rot = 0L) { n <- A$N[, j]
    med <- stats::median(n[is.finite(n) & n > 0]); okn <- is.finite(n) & n >= 0.1 * med
    keep <- nonmodal_keep(A$S[, j], okn)
    rt_fit_cell(n, ref, frags[j], if (rot) rotate(rt, rot) else rt, gc, A$C[, j], A$E[, j], keep) }
  ids <- seq_len(ncol(sce))
  f1 <- t(sapply(ids, fit_one, ref = median_ref(P, ids)))
  nonS <- ids[(!(f1[, "b_dep"] > slope_min & f1[, "t_dep"] > t_floor)) %in% TRUE]
  ref2 <- median_ref(P, nonS); f2 <- t(sapply(ids, fit_one, ref = ref2))
  withr::local_seed(seed); nb <- nrow(A$N)
  nul <- do.call(rbind, lapply(nonS, function(id) { ks <- sample(400:(nb - 400), n_rot)
    do.call(rbind, lapply(seq_along(ks), function(q) data.frame(t(fit_one(id, ref2, ks[q])), half = ifelse(q <= n_rot / 2, "A", "B")))) }))
  tA <- nul$t_dep[nul$half == "A"]; t99 <- stats::quantile(tA, t_quantile, na.rm = TRUE)
  t99ci <- stats::quantile(replicate(300, stats::quantile(sample(tA, replace = TRUE), t_quantile, na.rm = TRUE)), c(.025, .975), na.rm = TRUE)
  B <- nul[nul$half == "B", ]
  fp_full <- mean(s_rule_v2(B$b_dep, B$t_dep, B$b_ce, t99), na.rm = TRUE); fp_dep <- mean(B$b_dep > slope_min & B$t_dep > t99, na.rm = TRUE)
  list(f2 = f2, nonS = nonS, t99 = unname(t99), t99ci = unname(t99ci), fp = c(fp_full, fp_dep),
       s_full = s_rule_v2(f2[, "b_dep"], f2[, "t_dep"], f2[, "b_ce"], t99) %in% TRUE,
       s_depth = (is.finite(f2[, "b_dep"]) & f2[, "b_dep"] > slope_min & f2[, "t_dep"] > t99) %in% TRUE)
}

test_that("sphase_score reproduces the prototype (p13c_lib.R sphase_v3), with default and other thresholds", {
  types <- c(rep("G1", 14), rep("S", 4), "G2", "G2", "gc", "aneu")
  # S cells with b = 0.12: their early bins reach segmented levels 20-30% above the median (mask_dev matters)
  sce <- sp_sce(types, withr::with_seed(8, stats::runif(length(types), 3e5, 6e5)),
                b = ifelse(types == "S", 0.12, 0.07), seed = 500)
  same <- function(r, pr) {
    md <- S4Vectors::metadata(r)$sphase
    fitted <- is.finite(pr$f2[, "b_dep"])
    expect_equal(unname(cbind(r$s_rt_slope, r$s_rt_t, r$s_ce_slope, r$s_ce_t)), unname(pr$f2), tolerance = 1e-8)
    expect_equal(md$n_null_cells, length(pr$nonS))
    expect_equal(md$t99, pr$t99, tolerance = 1e-8)
    expect_equal(c(md$t99_lo, md$t99_hi), pr$t99ci, tolerance = 1e-8)
    expect_equal(c(md$fp_full, md$fp_depth), pr$fp, tolerance = 1e-12)
    # a failed fit: NA here, FALSE in the prototype (deviation 2)
    expect_equal(r$s_phase, ifelse(fitted, pr$s_full, NA))
    expect_equal(r$s_phase_depth, ifelse(fitted, pr$s_depth, NA))
    md
  }
  pr <- sp_proto(sce, n_rot = 6L, seed = 3)
  r <- sphase_score(sce, rt = "rt_true", min_fragments = 0, n_rot = 6L, seed = 3L)
  md <- same(r, pr)
  expect_true(all(is.finite(r$s_rt_slope)))
  expect_true(sum(r$s_phase) >= 4)

  # non-default thresholds: a constant left hard-coded in one place of sphase_score would break the match. Each one
  # matters here: slope_min / t_floor change the pass-1 flags, t_quantile the threshold, mask_dev the bins of the
  # S cells, and min_bins (with the aneuploid cell's gain masked) makes one fit fail
  th <- list(slope_min = 0.001, t_floor = 0.5, t_quantile = 0.9, mask_dev = 0.3, min_bins = 1600)
  pr2 <- do.call(sp_proto, c(list(sce, n_rot = 4L, seed = 4), th))
  r2 <- do.call(sphase_score, c(list(sce, rt = "rt_true", min_fragments = 0, n_rot = 4L, seed = 4L), th))
  md2 <- same(r2, pr2)
  a <- types == "aneu"
  expect_true(is.na(r2$s_rt_slope[a]) && is.na(r2$s_phase[a]) && is.na(r2$s_phase_depth[a]))
  expect_true(all(is.finite(r2$s_rt_slope[!a])))
  # the thresholds matter: null fits pass the low slope_min (0 with 0.015), and S bins lie between the two mask
  # tolerances (the pass-1 use of slope_min and t_floor is checked in the next test)
  expect_gt(md2$fp_depth, 0)
  expect_gt(md2$fp_full, 0)
  seg <- SummarizedExperiment::assay(sce, "segmented")[, types == "S"]
  dev <- abs(sweep(seg, 2, apply(seg, 2, stats::median), "/") - 1)
  expect_gt(sum(dev > 0.2 & dev <= 0.3), 0)
  expect_true(md2$t99 < md$t99)
  expect_true(all(r2$s_phase[types == "S"]))
})

test_that("sphase_score uses slope_min and t_floor in the pass-1 flags and t_floor only in the full rule", {
  ty <- sp_small$types
  s <- ty == "S"
  # S slopes (about 0.07) below slope_min: no pass-1 flag, so the S cells stay in the reference and the null
  r <- sphase_score(sp_small$sce, rt = "rt_true", slope_min = 0.2, n_rot = 2L, n_boot = 0L)
  expect_true(all(r$s_ref))
  expect_equal(S4Vectors::metadata(r)$sphase$n_null_cells, length(ty))
  expect_false(any(r$s_phase) || any(r$s_phase_depth))
  # t_floor above every t: no pass-1 flag and no full-rule call, but the depth-only rule (t > t99) still calls S
  r2 <- sphase_score(sp_small$sce, rt = "rt_true", t_floor = 1e3, n_rot = 2L, n_boot = 0L)
  expect_true(all(r2$s_ref))
  expect_false(any(r2$s_phase))
  expect_true(all(r2$s_phase_depth[s]))
  expect_false(any(r2$s_phase_depth[!s]))
})

test_that("sphase_score: a scored cell whose fit fails gets NA calls, not FALSE", {
  r <- sphase_score(sp_small$sce, rt = "rt_true", min_bins = 1600, n_rot = 2L, n_boot = 10L)
  ty <- sp_small$types
  a <- ty == "aneu"                          # its gain (a quarter of the bins) is masked: 1500 bins < min_bins
  expect_equal(r$s_power[a], "ok")
  expect_true(is.na(r$s_rt_slope[a]) && is.na(r$s_phase[a]) && is.na(r$s_phase_depth[a]))
  expect_true(all(is.finite(r$s_rt_slope[!a])))
  expect_false(anyNA(r$s_phase[!a]))
  expect_true(all(r$s_phase[ty == "S"]))
})

test_that("sphase_score checks its inputs", {
  expect_error(sphase_score(sp_pop$sce, rt = 1:10), "one value per row")
  expect_error(sphase_score(sp_pop$sce, rt = "no_such_column"), "rowData")
  sce <- sp_pop$sce
  SummarizedExperiment::assay(sce, "overlap_C") <- NULL
  expect_error(sphase_score(sce, rt = "rt_true"), "overlap_C")
  expect_error(sphase_score(sp_pop$sce, rt = "rt_true", group = "no_such_group"), "not a colData column")
})

test_that("sphase_score: cells_per_well must name a colData column; only wells of exactly 1 cell get calls", {
  sce <- sp_small$sce
  n <- ncol(sce)
  # a misspelled column used to turn every count into NA, hence every call into NA, with a coercion warning only
  expect_error(sphase_score(sce, rt = "rt_true", cells_per_well = "welss"), "\"welss\" is not a colData column")
  sce$cpw <- c(NA, NA, 0, 2, rep(1, n - 4))
  expect_warning(r <- sphase_score(sce, rt = "rt_true", cells_per_well = "cpw", n_rot = 2L, n_boot = 10L),
                 "NA for 2 cell")
  expect_equal(r$s_uncalibrated, c(TRUE, TRUE, TRUE, TRUE, rep(FALSE, n - 4)))
  expect_true(all(is.na(r$s_phase[1:4])) && all(is.na(r$s_phase_depth[1:4])))
  expect_true(all(is.finite(r$s_rt_slope[1:4])))
  expect_false(anyNA(r$s_phase[-(1:4)]))
  # one value per cell, as a vector
  r2 <- sphase_score(sce, rt = "rt_true", cells_per_well = c(3, rep(1, n - 1)), n_rot = 2L, n_boot = 10L)
  expect_equal(r2$s_uncalibrated, c(TRUE, rep(FALSE, n - 1)))
  # the well counts only mask calls: fits, threshold and the other cells' calls do not change
  expect_identical(r2$s_rt_slope, r$s_rt_slope)
  expect_identical(r2$s_t99, r$s_t99)
  expect_identical(r2$s_phase[-(1:4)], r$s_phase[-(1:4)])
})

test_that("sphase_score: rotations of at least 1 bin, checked min_shift_bp, and the fallback range", {
  sce <- sp_small$sce
  shifts <- function(r) attr(S4Vectors::metadata(r)$sphase, "params")$shift_bins
  # min_shift_bp = 0 used to allow shifts of 0 and nb bins (the unrotated proxy) in the null
  expect_equal(shifts(sphase_score(sce, rt = "rt_true", min_shift_bp = 0, n_rot = 2L, n_boot = 0L)), c(1L, 1999L))
  expect_error(sphase_score(sce, rt = "rt_true", min_shift_bp = -1e8), "min_shift_bp")
  expect_error(sphase_score(sce, rt = "rt_true", min_shift_bp = NA), "min_shift_bp")
  expect_error(sphase_score(sce, rt = "rt_true", min_shift_bp = c(1e8, 2e8)), "min_shift_bp")
  # shifts of >= 6e8 bp do not fit 2000 bins of 500 kb: nb/4 to 3nb/4 with a warning
  expect_warning(r <- sphase_score(sce, rt = "rt_true", min_shift_bp = 6e8, n_rot = 2L, n_boot = 0L), "too few")
  expect_equal(shifts(r), c(500L, 1500L))
  expect_true(all(r$s_phase[sp_small$types == "S"]))
  # no bin size from start / end
  sce2 <- sce
  SummarizedExperiment::rowData(sce2)$start <- rep(NA_real_, nrow(sce2))
  expect_error(sphase_score(sce2, rt = "rt_true"), "bin size")
})

test_that("sphase_score: low_mode_tilt shows a two_pass reference tilted by many S cells; ref_tilt does not", {
  # 20 G1 and 40 early-S cells with a small slope (b = 0.02): the two_pass reference leans early (2026-11 test T3)
  types <- c(rep("G1", 20), rep("S", 40))
  sce <- sp_sce(types, withr::with_seed(5, stats::runif(length(types), 5e5, 8e5)),
                b = ifelse(types == "S", 0.02, 0), seed = 700)
  sce$wc_K <- ifelse(types == "S", 2.6, 2) * withr::with_seed(6, exp(stats::rnorm(length(types), sd = 0.02)))
  r <- sphase_score(sce, rt = "rt_true", n_rot = 2L, n_boot = 0L)
  md <- S4Vectors::metadata(r)$sphase
  expect_equal(md$reference, "two_pass")
  expect_equal(md$ref_k_source, "wc_K")
  expect_lt(sum(r$s_phase[types == "S"]), 10)                     # most S cells are missed
  expect_lt(abs(md$ref_tilt), 0.008)                                # the circular diagnostic stays small
  expect_lt(md$low_mode_tilt, -0.008)                               # the G1 mode is tilted against the reference
  expect_equal(md$low_mode_tilt, stats::median(r$s_rt_slope[types == "G1"]))
  expect_gt(md$ref_tilt - md$low_mode_tilt, 0.01)
  # the lowest-mode reference removes the tilt and finds the S cells
  r2 <- sphase_score(sce, rt = "rt_true", reference = "lowest_mode", n_rot = 2L, n_boot = 0L)
  md2 <- S4Vectors::metadata(r2)$sphase
  expect_equal(md2$reference, "lowest_mode")
  expect_lt(abs(md2$low_mode_tilt), 0.004)
  expect_gt(sum(r2$s_phase[types == "S"]), 35)
  expect_false(any(r2$s_phase[types == "G1"]))
})

test_that("sphase_score: lowest_mode from hmm_ploidy when wc_K has no usable value", {
  sce <- sp_small$sce
  ty <- sp_small$types
  sce$wc_K <- NA_real_
  sce$hmm_ploidy <- ifelse(ty == "G2", 4, ifelse(ty == "S", 3, ifelse(ty == "aneu", 2.5, 2)))
  r <- sphase_score(sce, rt = "rt_true", reference = "lowest_mode", n_rot = 2L, n_boot = 0L)
  md <- S4Vectors::metadata(r)$sphase
  expect_equal(md$ref_k_source, "hmm_ploidy")
  expect_equal(md$reference, "lowest_mode")
  expect_equal(r$s_ref, ty == "G1")
  expect_equal(md$n_ref, 16)
  expect_true(all(r$s_phase[ty == "S"]))
  expect_false(any(r$s_phase[ty != "S"]))
})

test_that("sphase_score takes a bin_rt_track proxy with NA rows (outside the bin set or without track data)", {
  sce <- sp_small$sce
  ty <- sp_small$types
  bins <- sp_bins()
  rd <- SummarizedExperiment::rowData(sce)
  rd$overlap_bin_set[1:30] <- FALSE
  SummarizedExperiment::rowData(sce) <- rd
  # the track has no positions in bins 501-520 (start of chromosome 2)
  tr <- data.frame(chr = paste0("chr", bins$chr), pos = bins$start + 250000, rt.X = bins$rt)[-(501:520), ]
  px <- bin_rt_track(sce, tr, "X")
  expect_equal(sum(is.na(px)), 50)
  expect_true(all(is.na(px[c(1:30, 501:520)])))
  r <- sphase_score(sce, rt = px, n_rot = 2L, n_boot = 10L)
  expect_equal(S4Vectors::metadata(r)$sphase$n_bins, 1950)
  expect_true(all(is.finite(r$s_rt_slope)))
  expect_true(all(r$s_phase[ty == "S"]))
  expect_false(any(r$s_phase[ty != "S"]))
})

# small object for bin_rt_track: chromosomes 1 and 2 with 5 bins of 1 kb, and X with 2 (left out)
rt_small <- function(chr_prefix = "") {
  chr <- c(rep("1", 5), rep("2", 5), "X", "X")
  st <- c(seq(1, by = 1000, length.out = 5), seq(1, by = 1000, length.out = 5), 1, 1001)
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(overlap_N = matrix(1, 12, 2)))
  rd <- SummarizedExperiment::rowData(sce)
  rd$chr <- paste0(chr_prefix, chr); rd$start <- st; rd$end <- st + 999
  rd$overlap_bin_set <- !(seq_len(12) == 3)              # bin 3 of chromosome 1 is outside the bin set
  SummarizedExperiment::rowData(sce) <- rd
  sce
}
rt_track_small <- function() withr::with_seed(21, {
  bins <- data.frame(chr = c(rep("1", 5), rep("2", 5), "X", "X", "3"),
                     start = c(seq(1, by = 1000, length.out = 5), seq(1, by = 1000, length.out = 5), 1, 1001, 1))
  tr <- do.call(rbind, lapply(seq_len(nrow(bins)), function(i) data.frame(chr = paste0("chr", bins$chr[i]),
                                                                           pos = bins$start[i] + c(100, 600))))
  tr$rt.A <- stats::rnorm(nrow(tr)); tr$rt.B <- stats::rnorm(nrow(tr))
  tr
})

test_that("bin_rt_track averages the track inside each bin, over cell types, and matches chromosome names", {
  tr <- rt_track_small()
  sce <- rt_small()
  hmm <- c(1, 2, 4, 5, 6:10)
  key <- paste(sub("^chr", "", tr$chr), (tr$pos - 1) %/% 1000)
  bkey <- paste(SummarizedExperiment::rowData(sce)$chr, (SummarizedExperiment::rowData(sce)$start - 1) %/% 1000)
  mA <- vapply(bkey, function(k) mean(tr$rt.A[key == k]), 1)
  mB <- vapply(bkey, function(k) mean(tr$rt.B[key == k]), 1)
  sc <- function(v) { out <- rep(NA_real_, 12); out[hmm] <- (v[hmm] - mean(v[hmm])) / stats::sd(v[hmm]); out }

  out <- bin_rt_track(sce, tr, c("A", "rt.B"), smooth_bins = 1, residualise = FALSE)
  expect_equal(out, sc((mA + mB) / 2))
  expect_true(all(is.na(out[c(3, 11, 12)])))
  expect_equal(bin_rt_track(sce, tr, "A", smooth_bins = 1, residualise = FALSE), sc(mA))
  # chromosome names with "chr" in the object and without in the track
  tr2 <- tr; tr2$chr <- sub("^chr", "", tr2$chr)
  expect_equal(bin_rt_track(rt_small("chr"), tr2, c("A", "B"), smooth_bins = 1, residualise = FALSE), out)
  # a start/end track is placed at its midpoints; an .rds holding a list with $track is read
  tr3 <- data.frame(chr = tr$chr, start = tr$pos - 50, end = tr$pos + 50, rt.A = tr$rt.A, rt.B = tr$rt.B)
  expect_equal(bin_rt_track(sce, tr3, c("A", "B"), smooth_bins = 1, residualise = FALSE), out)
  f <- file.path(withr::local_tempdir(), "track.rds")
  saveRDS(list(track = data.table::as.data.table(tr), note = "synthetic"), f)
  expect_equal(bin_rt_track(sce, f, c("A", "B"), smooth_bins = 1, residualise = FALSE), out)
  expect_error(bin_rt_track(sce, tr, "C", residualise = FALSE), "no track column")
  expect_error(bin_rt_track(sce, tr, "A", smooth_bins = 4, residualise = FALSE), "odd")
})

test_that("bin_rt_track smooths within chromosomes and residualises on GC and mappability", {
  bins <- sp_bins()
  sce <- sp_sce(c("G1", "G1"), c(4e5, 4e5), bins = bins)
  rd <- SummarizedExperiment::rowData(sce)
  raw <- withr::with_seed(5, bins$rt + 0.8 * bins$gcz + stats::rnorm(nrow(bins), sd = 0.3))
  tr <- data.frame(chr = paste0("chr", bins$chr), pos = bins$start + 250000, rt.X = raw)
  # smoothing only: a running median of 9 bins per chromosome, then centred and scaled
  sm <- unlist(lapply(split(raw, factor(bins$chr, levels = unique(bins$chr))),
                      function(v) stats::runmed(v, 9, endrule = "constant")), use.names = FALSE)
  expect_equal(bin_rt_track(sce, tr, "X", residualise = FALSE), (sm - mean(sm)) / stats::sd(sm))
  # residualised: SD 1, orthogonal to the GC and mappability polynomials, still the RT signal
  out <- bin_rt_track(sce, tr, "X")
  expect_equal(stats::sd(out), 1)
  expect_lt(max(abs(stats::cor(out, cbind(rd$gc, rd$gc^2, rd$gc^3, rd$mappability, rd$mappability^2)))), 1e-8)
  expect_gt(stats::cor(out, bins$rt), 0.7)
  expect_gt(stats::cor(raw, bins$gc), 0.5)
})

# ---- 1.15.0: the K-like value falls back to the ploidy that made the calls

test_that("sphase_k_like: wc_K, then the ploidy that made the calls, then the pooled ratio (1.15.0)", {
  sce <- default_sce()
  C <- SummarizedExperiment::assay(sce, "overlap_C"); E <- SummarizedExperiment::assay(sce, "overlap_E_panel")
  okn <- matrix(TRUE, nrow(C), ncol(C))
  k1 <- sphase_k_like(sce, 1:5, okn, C, E)
  expect_equal(k1$source, "corr.ploidy")
  expect_equal(k1$k, sce$corr.ploidy)                         # NA for the cell without a call
  # wc_K stays first
  w <- sce; w$wc_K <- c(2.2, 4.1, 2.2, 3.1, NA)
  expect_equal(sphase_k_like(w, 1:5, okn, C, E)$source, "wc_K")
  # both estimates on the object: the calls, not hmm_ploidy
  b <- sce; b$hmm_ploidy <- 7
  kb <- sphase_k_like(b, 1:5, okn, C, E)
  expect_equal(kb$source, "corr.ploidy"); expect_equal(kb$k, sce$corr.ploidy)
  # an object of the overlap HMM alone keeps hmm_ploidy of every cell, as in 1.14.0
  # (the record of the calling estimate is set too: the object is derived from one of the default pipeline)
  o <- sce; o$hmm_ploidy <- c(2, 4, 2, 3, 9.5); o$ploidy_source <- c("hmm", "hmm", "hmm", "pooled_ratio", "above_range")
  S4Vectors::metadata(o)$ploidy_method <- "overlap"
  ko <- sphase_k_like(o, 1:5, okn, C, E)
  expect_equal(ko$source, "hmm_ploidy"); expect_equal(ko$k, o$hmm_ploidy)
  # review of 1.15.0: the same columns with the default estimate recorded as the calling one: the calls
  S4Vectors::metadata(o)$ploidy_method <- "excess"
  expect_equal(sphase_k_like(o, 1:5, okn, C, E)$source, "corr.ploidy")
  # method "window" (ploidy_source "window"): corr.ploidy; and an object of method "window" before 1.15.0
  # (corr.ploidy, no ploidy_source, no hmm_ploidy): every finite corr.ploidy (Q4)
  w <- sce; w$ploidy_source <- "window"; S4Vectors::metadata(w)$ploidy_method <- "window"
  kw <- sphase_k_like(w, 1:5, okn, C, E)
  expect_equal(kw$source, "corr.ploidy"); expect_equal(kw$k, sce$corr.ploidy)
  lg <- sce; lg$ploidy_source <- NULL; S4Vectors::metadata(lg)$ploidy_method <- NULL
  kl <- sphase_k_like(lg, 1:5, okn, C, E)
  expect_equal(kl$source, "corr.ploidy"); expect_equal(kl$k, sce$corr.ploidy)
  # no cell with a call among the scored cells: the pooled ratio
  expect_equal(sphase_k_like(sce, 5, okn, C, E)$source, "pooled_ratio")
})
