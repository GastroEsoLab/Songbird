# 1.8.0 module 6: whole-cell ploidy call with a user-selectable prior (R/ploidyPrior.R). Synthetic data only.

# songbird-like object holding only the whole-cell columns ploidy_call reads: cells exactly on the overlap model
# C/E = g (k + N F - 1)/(k + N F) with DNA content v (so ploidy_call never needs the overlap assays)
pp_sce <- function(v, F = 0.17, g = 0.965, C = 5e4, frags = 1e6, flat = 1, N = 1) {
  n <- length(v)
  N <- rep_len(N, n)
  K <- v + N * F
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = matrix(0, 2, n)))
  colnames(sce) <- sprintf("cell_%02d", seq_len(n))
  sce$wc_r <- g * (K - 1) / K
  sce$wc_C <- rep_len(C, n)
  sce$flat_share <- rep_len(flat, n)
  sce$overlap_fragments <- rep_len(frags, n)
  sce$n_cells <- N
  sce$s_phase <- FALSE
  sce$qc_class <- "pass"
  sce
}
gate_of <- function(x) S4Vectors::metadata(x)$ploidy_prior$gate

test_that("posterior: flat weights for 'none', and the prior weight moves the argmax at a 2/3 midpoint", {
  states <- 1:10; g <- 0.965; F <- 0.17
  sig <- state_sigma(states, 0.03, 0.03, 0.03)
  mu <- log(g) + log((states + F - 1) / (states + F))
  r <- exp((mu[2] + mu[3]) / 2 + 0.002)           # just on the 3 side of the 2/3 midpoint
  expect_equal(prior_weights(states, "none", 10), rep(1, 10))
  expect_equal(prior_states(states, "even"), c(2L, 4L, 6L, 8L, 10L))
  fl <- call_posterior(r, 5e4, g, F, sig, prior_weights(states, "none", 10), states)
  pr <- call_posterior(r, 5e4, g, F, sig, prior_weights(states, "248", 10), states)
  ev <- call_posterior(r, 5e4, g, F, sig, prior_weights(states, "even", 10), states)
  expect_equal(fl$k, 3L)
  expect_equal(pr$k, 2L)
  expect_equal(ev$k, 2L)
  expect_equal(pr$P[1, 2] / pr$P[1, 3], 10 * fl$P[1, 2] / fl$P[1, 3], tolerance = 1e-10)
  # the prototype's formula (call_cell_v2), computed directly
  sd <- sqrt(0.03^2 + 1 / 5e4)
  p <- ifelse(states %in% c(2, 4, 8), 10, 1) * stats::dnorm(log(r), mu, sd); p <- p / sum(p)
  expect_equal(unname(pr$P[1, ]), p, tolerance = 1e-10)
  expect_equal(pr$z, (log(r) - mu[2]) / sd, tolerance = 1e-10)
  # sigma per state: G1 value up to 2, G2 value from 4, linear in between, floored
  expect_equal(state_sigma(1:5, 0.05, 0.01, 0.03)[1, ], c(0.05, 0.05, 0.04, 0.03, 0.03))
  # in ploidy_call, 'none' gives the posterior of flat weights (= '248' with weight 1) and calls nothing
  sce <- pp_sce(c(rep(2, 12), rep(4, 4), 2.6, 3.3))
  a <- ploidy_call(sce, "none", g = 0.965, F = 0.17)
  b <- ploidy_call(sce, "248", g = 0.965, F = 0.17, prior_weight = 1)
  expect_equal(a$ploidy_posterior, b$ploidy_posterior)
  expect_equal(a$ploidy_argmax, b$ploidy_argmax)
  expect_true(all(is.finite(a$ploidy_posterior)))
  expect_true(all(a$ploidy_class == "continuous"))
  expect_true(all(is.na(a$ploidy_call)))
  expect_false(any(a$prior_applied))
  expect_true(all(a$ploidy_prior == "none"))
  expect_true(is.na(gate_of(a)$gate_ok))
})

test_that("reachability at the frozen settings: 2 and 4 are reachable, 6 and 8 are not", {
  rt <- ploidy_reachability(0.965, 0.17)
  expect_named(rt, c("state", "v_lo", "v_hi", "preferred", "call_lo", "call_hi"))
  expect_true(all(c(2, 4) %in% rt$state[rt$preferred]))
  expect_false(any(c(6, 8) %in% rt$state))
  mp <- attr(rt, "max_posterior")
  expect_lt(mp$max_posterior[mp$state == 8], 0.9)
  # bands of the prototype's reachability run (g 0.9652, F 0.17, floor 0.03, C 5e4, w 10)
  band <- function(x, k) x[x$state == k, ]
  expect_lt(abs(band(rt, 2)$v_hi - 2.37), 0.015)
  expect_lt(abs(band(rt, 3)$v_lo - 2.45), 0.015)
  expect_lt(abs(band(rt, 3)$v_hi - 3.09), 0.015)
  expect_false(band(rt, 3)$preferred)                     # 3 is reported as non_lattice
  expect_lt(abs(band(rt, 4)$v_lo - 3.42), 0.015)
  expect_lt(abs(band(rt, 4)$v_hi - 4.42), 0.015)
  ev <- ploidy_reachability(0.965, 0.17, ploidy_prior = "even")
  expect_lt(abs(band(ev, 4)$v_hi - 4.29), 0.015)          # 'even' only narrows the 4-band
  expect_false(any(c(6, 8) %in% ev$state))
  no <- ploidy_reachability(0.965, 0.17, ploidy_prior = "none")
  expect_false(any(no$state >= 5))
  expect_false(any(no$preferred))
  # a looser floor and a larger weight make 8 reachable under '248'
  lo <- ploidy_reachability(0.965, 0.17, sigma = c(0.02, 0.02), sigma_floor = 0.02, prior_weight = 30)
  expect_true(8 %in% lo$state)
  # the called part of each band (frozen rule: preferred, |z| <= 3, 1.5 <= v < 9): narrower than the posterior
  # band for 2 (z), the whole band for 4, none for non-preferred states and for 'none'
  expect_lt(abs(band(rt, 2)$call_lo - 1.80), 0.015)
  expect_lt(abs(band(rt, 2)$call_hi - 2.27), 0.015)
  expect_equal(c(band(rt, 4)$call_lo, band(rt, 4)$call_hi), c(band(rt, 4)$v_lo, band(rt, 4)$v_hi))
  expect_true(all(is.na(rt$call_lo[!rt$preferred])))
  expect_true(all(is.na(no$call_lo)))
  expect_true(is.na(band(ploidy_reachability(0.965, 0.17, max_z = 3, below_v = 2.5), 2)$call_lo))
  # cell by cell, ploidy_call calls a state exactly inside its called band
  grid <- seq(1, 11, by = 0.01)
  vg <- grid[grid >= 1.4 & grid <= 4.6]
  o <- ploidy_call(pp_sce(vg), "248", g = 0.965, F = 0.17, sample_gate = FALSE)
  in_band <- vapply(vg, function(x) {
    k <- rt$state[!is.na(rt$call_lo) & x >= rt$call_lo & x <= rt$call_hi]
    if (length(k)) as.character(k) else NA_character_
  }, character(1))
  expect_equal(ifelse(grepl("^[0-9]+$", o$ploidy_class), o$ploidy_class, NA_character_), in_band)
  expect_true(any(o$ploidy_class == "out_of_model" & vg >= band(rt, 2)$v_lo & vg <= band(rt, 2)$v_hi))
  # sigma named by states (fit_offset_F details$sig) is read at '2' and '4'
  expect_equal(ploidy_reachability(0.965, 0.17, sigma = c(`1` = 0.2, `2` = 0.03, `4` = 0.03, `8` = 0.2)), rt)
})

test_that("gates apply in order: multi, shallow, qc_fail, S, F_unidentified, range, nonflat", {
  sce <- pp_sce(c(2, 2, 2, 2, 2, 12, 2), N = c(2, 1, 1, 1, 1, 1, 1),
                frags = c(1e5, 1e5, 1e6, 1e6, 1e6, 1e6, 1e6))
  sce$s_phase <- c(TRUE, TRUE, TRUE, TRUE, FALSE, FALSE, NA)
  sce$qc_class <- c("fail", "fail", "fail", "pass", "pass", "pass", NA)
  Fu <- list(F = 0.17, identified = FALSE)
  out <- ploidy_call(sce, "248", g = 0.965, F = Fu, cells_per_well = "n_cells")
  expect_equal(out$ploidy_class, c("multi", "shallow", "qc_fail", "S", rep("F_unidentified", 3)))
  expect_true(all(is.na(out$ploidy_posterior)))
  expect_true(all(is.na(out$ploidy_call)))
  expect_equal(out$dna_content[1], 2, tolerance = 1e-9)    # v = K - N F for the 2-cell well
  expect_true(is.finite(out$dna_content_lo[1]))
  # 'none' has no F gate
  out0 <- ploidy_call(sce, "none", g = 0.965, F = Fu, cells_per_well = "n_cells")
  expect_equal(out0$ploidy_class, c("multi", "shallow", "qc_fail", "S", "continuous", "above_range", "continuous"))
  # |F| >= max_F is unidentified even without a fit
  expect_equal(ploidy_call(sce, "248", g = 0.965, F = 1.2, cells_per_well = "n_cells")$ploidy_class[5],
               "F_unidentified")
  # range and flatness gates (F identified)
  sce2 <- pp_sce(c(2, 9.5, 1.3, 1.3, 2, 2, 4, 2), flat = c(1, 1, 1, 0.5, 0.5, NA, 1, 0.5))
  sce2$wc_r[1] <- 0.995 * 0.965                           # r/g >= above_rg
  sce2$wc_r[8] <- 1.02 * 0.965                            # r/g >= 1: K infinite
  out2 <- ploidy_call(sce2, "248", g = 0.965, F = list(F = 0.17, identified = TRUE), sample_gate = FALSE)
  expect_equal(out2$ploidy_class, c("above_range", "above_range", "below_range", "below_range", "nonflat", "nonflat",
                                    "4", "above_range"))
  expect_equal(out2$ploidy_call, c(rep(NA, 6), 4L, NA))
  expect_true(is.infinite(out2$dna_content[8]))
  expect_true(is.na(out2$dna_content_lo[8]) && is.na(out2$dna_content_hi[8]))
  # cells per well from a number: every cell is 'multi'
  expect_true(all(ploidy_call(sce2, "248", g = 0.965, F = 0.17, cells_per_well = 2)$ploidy_class == "multi"))
})

test_that("the sample gate switches the prior off on a v mode at 3 and on > 20% between", {
  # clean 2/4 population: the prior applies
  v_ok <- withr::with_seed(2, c(stats::rnorm(15, 2, 0.03), stats::rnorm(5, 4, 0.03)))
  ok <- ploidy_call(pp_sce(v_ok), "248", g = 0.965, F = 0.17)
  expect_true(gate_of(ok)$gate_ok)
  expect_equal(gate_of(ok)$n_eligible, 20L)
  expect_equal(ok$ploidy_call, c(rep(2L, 15), rep(4L, 5)))
  expect_true(all(ok$prior_applied))
  # the highest posterior per state is stored in metadata (8 stays below post_min)
  mp <- S4Vectors::metadata(ok)$ploidy_prior$max_posterior
  expect_named(mp, c("group", "state", "max_posterior", "C"))
  expect_equal(mp$max_posterior, attr(ploidy_reachability(0.965, 0.17), "max_posterior")$max_posterior)
  expect_lt(mp$max_posterior[mp$state == 8], 0.9)
  # a mode of v at 3
  v3 <- withr::with_seed(1, c(stats::rnorm(12, 2, 0.03), stats::rnorm(8, 3, 0.03)))
  off <- ploidy_call(pp_sce(v3), "248", g = 0.965, F = 0.17)
  expect_false(gate_of(off)$gate_ok)
  expect_match(gate_of(off)$reason, "odd state")
  expect_true(all(off$ploidy_class == "prior_off"))
  expect_true(all(is.na(off$ploidy_call)))
  expect_false(any(off$prior_applied))
  expect_true(all(is.finite(off$dna_content_lo) & is.finite(off$dna_content_hi)))
  nog <- ploidy_call(pp_sce(v3), "248", g = 0.965, F = 0.17, sample_gate = FALSE)
  expect_equal(nog$ploidy_class, c(rep("2", 12), rep("non_lattice", 8)))
  expect_true(all(nog$prior_applied))
  # prior_off cells report the flat-weight posterior, argmax, z and interval (as 'none'), not the prior's
  vm <- c(rep(2, 12), rep(2.42, 4), rep(3, 6))
  pm <- ploidy_call(pp_sce(vm), "248", g = 0.965, F = 0.17)
  fm <- ploidy_call(pp_sce(vm), "none", g = 0.965, F = 0.17)
  wm <- ploidy_call(pp_sce(vm), "248", g = 0.965, F = 0.17, sample_gate = FALSE)
  expect_true(all(pm$ploidy_class == "prior_off"))
  expect_equal(pm$ploidy_posterior, fm$ploidy_posterior)
  expect_equal(pm$ploidy_argmax, fm$ploidy_argmax)
  expect_equal(pm$ploidy_z, fm$ploidy_z)
  expect_equal(pm$dna_content_lo, fm$dna_content_lo)
  expect_gt(min(pm$ploidy_posterior[13:16] - wm$ploidy_posterior[13:16]), 0.1)   # w = 10 pulls 2.42 towards 2
  # no density mode near 2 or 4 (every eligible cell at v 1.55, out_of_model): the gate trips on that alone
  nm <- ploidy_call(pp_sce(rep(1.55, 12)), "248", g = 0.965, F = 0.17)
  expect_equal(gate_of(nm)$reason, "no v mode within 0.40 of 2 or 4")
  expect_true(all(nm$ploidy_class == "prior_off"))
  # a between share of exactly 0.2 passes (the gate needs more than gate_max_between)
  b20 <- ploidy_call(pp_sce(c(rep(2, 16), rep(2.41, 4))), "248", g = 0.965, F = 0.17)
  expect_equal(gate_of(b20)$between_share, 0.2)
  expect_true(gate_of(b20)$gate_ok)
  expect_equal(sum(b20$ploidy_class == "between"), 4L)
  # more than 20% 'between' (v = 2.41 lies between the 2- and 3-bands), no mode near 3
  vb <- c(rep(2, 12), rep(2.41, 6))
  bt <- ploidy_call(pp_sce(vb), "248", g = 0.965, F = 0.17)
  expect_equal(gate_of(bt)$between_share, 6 / 18)
  expect_false(gate_of(bt)$gate_ok)
  expect_match(gate_of(bt)$reason, "between share")
  expect_false(grepl("odd", gate_of(bt)$reason))
  expect_equal(ploidy_call(pp_sce(vb), "248", g = 0.965, F = 0.17, sample_gate = FALSE)$ploidy_class,
               c(rep("2", 12), rep("between", 6)))
  # too few eligible cells
  few <- ploidy_call(pp_sce(v_ok[1:9]), "248", g = 0.965, F = 0.17)
  expect_match(gate_of(few)$reason, "fewer than 10")
  # 'even' also gates on modes at 5, 7, 9; '248' only at 3
  v5 <- withr::with_seed(3, c(stats::rnorm(12, 2, 0.03), stats::rnorm(8, 5, 0.03)))
  expect_match(gate_of(ploidy_call(pp_sce(v5), "even", g = 0.965, F = 0.17))$reason, "odd state")
  expect_false(grepl("odd", gate_of(ploidy_call(pp_sce(v5), "248", g = 0.965, F = 0.17))$reason))
  # per group
  sg <- pp_sce(c(v_ok, v3))
  sg$exp <- rep(c("A", "B"), each = 20)
  gg <- ploidy_call(sg, "248", g = c(A = 0.965, B = 0.965), F = c(A = 0.17, B = 0.17), group = "exp")
  expect_equal(gate_of(gg)$group, c("A", "B"))
  expect_equal(gate_of(gg)$gate_ok, c(TRUE, FALSE))
  expect_equal(gg$prior_applied, rep(c(TRUE, FALSE), each = 20))
  expect_equal(sort(unique(S4Vectors::metadata(gg)$ploidy_prior$reachability$group)), c("A", "B"))
})

test_that("out_of_model, no_estimate and the post_min / max_z boundaries", {
  # confident (posterior >= 0.9) but |z| > 3: out_of_model, never called
  o <- ploidy_call(pp_sce(c(1.6, 2.3, 2)), "248", g = 0.965, F = 0.17, sample_gate = FALSE)
  expect_equal(o$ploidy_class, c("out_of_model", "out_of_model", "2"))
  expect_true(all(o$ploidy_posterior[1:2] >= 0.9))
  expect_true(all(abs(o$ploidy_z[1:2]) > 3))
  expect_equal(o$ploidy_argmax[1:2], c(2L, 2L))
  expect_equal(o$ploidy_call, c(NA, NA, 2L))
  expect_true(all(o$prior_applied))
  # out_of_model comes after non_lattice: a confident 3 with |z| > 3 stays non_lattice
  nl <- ploidy_call(pp_sce(2.47), "248", g = 0.965, F = 0.17, sample_gate = FALSE)
  expect_equal(nl$ploidy_argmax, 3L)
  expect_gte(nl$ploidy_posterior, 0.9)
  expect_gt(abs(nl$ploidy_z), 3)
  expect_equal(nl$ploidy_class, "non_lattice")
  # no finite r (or g): no_estimate, for every prior
  s <- pp_sce(c(2, 2, 2))
  s$wc_r[1] <- NA
  s$exp <- c("A", "A", "B")
  for (p in c("none", "248")) {
    e <- ploidy_call(s, p, g = c(A = 0.965, B = NA), F = 0.17, group = "exp", sample_gate = FALSE)
    expect_equal(e$ploidy_class, c("no_estimate", if (p == "none") "continuous" else "2", "no_estimate"))
    expect_true(all(is.na(e$dna_content[c(1, 3)])))
    expect_true(all(is.na(e$ploidy_posterior[c(1, 3)])))
  }
  # post_min: a posterior equal to post_min is called; just above it is 'between'
  b0 <- ploidy_call(pp_sce(2.36), "248", g = 0.965, F = 0.17, sample_gate = FALSE, max_z = Inf)
  p <- b0$ploidy_posterior
  expect_true(p > 0.9 && p < 0.99)
  expect_equal(b0$ploidy_class, "2")
  expect_equal(ploidy_call(pp_sce(2.36), "248", g = 0.965, F = 0.17, sample_gate = FALSE, max_z = Inf,
                           post_min = p)$ploidy_class, "2")
  expect_equal(ploidy_call(pp_sce(2.36), "248", g = 0.965, F = 0.17, sample_gate = FALSE, max_z = Inf,
                           post_min = p * (1 + 1e-9))$ploidy_class, "between")
  # max_z: |z| equal to max_z is called; just below it is out_of_model
  z0 <- abs(ploidy_call(pp_sce(2.2), "248", g = 0.965, F = 0.17, sample_gate = FALSE)$ploidy_z)
  expect_equal(ploidy_call(pp_sce(2.2), "248", g = 0.965, F = 0.17, sample_gate = FALSE, max_z = z0)$ploidy_class,
               "2")
  expect_equal(ploidy_call(pp_sce(2.2), "248", g = 0.965, F = 0.17, sample_gate = FALSE,
                           max_z = z0 * (1 - 1e-9))$ploidy_class, "out_of_model")
})

test_that("a non-finite F falls back to F = 0 with a warning; a non-positive g is an error", {
  s <- pp_sce(rep(2, 12))
  Fna <- list(F = NA_real_, identified = FALSE, reason = "too_few_cells")
  expect_warning(a <- ploidy_call(s, "none", g = 0.965, F = Fna), "F is not finite for group\\(s\\) all")
  expect_true(all(a$ploidy_class == "continuous"))
  expect_equal(a$dna_content, rep(2.17, 12), tolerance = 1e-9)           # F = 0: v = K
  md <- S4Vectors::metadata(a)$ploidy_prior
  expect_true(md$params$by_group$F_fallback)
  expect_equal(md$params$by_group$F, 0)
  expect_match(md$params$by_group$F_source, "F = 0 used")
  expect_equal(nrow(md$reachability), 0)
  expect_equal(nrow(md$max_posterior), 0)
  # with a prior: the same dna_content, and every cell F_unidentified (also for a plain NA number)
  expect_warning(b <- ploidy_call(s, "248", g = 0.965, F = Fna), "F_unidentified")
  expect_true(all(b$ploidy_class == "F_unidentified"))
  expect_equal(b$dna_content, a$dna_content)
  expect_true(all(is.finite(b$dna_content_lo)))
  expect_warning(d <- ploidy_call(s, "248", g = 0.965, F = NA_real_), "not finite")
  expect_true(all(d$ploidy_class == "F_unidentified"))
  # per group: only the group without F falls back
  s$exp <- rep(c("A", "B"), each = 6)
  expect_warning(e <- ploidy_call(s, "none", g = 0.965, F = list(A = 0.17, B = Fna), group = "exp"),
                 "group\\(s\\) B;")
  expect_equal(e$dna_content, rep(c(2, 2.17), each = 6), tolerance = 1e-9)
  expect_equal(S4Vectors::metadata(e)$ploidy_prior$params$by_group$F_fallback, c(FALSE, TRUE))
  expect_equal(unique(S4Vectors::metadata(e)$ploidy_prior$reachability$group), "A")
  # g must be positive
  expect_error(ploidy_call(s, "none", g = -0.5, F = 0.17), "g must be positive")
  expect_error(ploidy_call(s, "248", g = 0, F = 0.17), "g must be positive")
  expect_error(ploidy_call(s, "none", g = c(A = 0.965, B = -1), F = 0.17, group = "exp"), "g must be positive")
})

test_that("dna_content interval is the delta-method interval at the argmax state; sigma from the F fit", {
  sce <- pp_sce(c(rep(2, 12), rep(4, 4)), C = 4e4)
  Ff <- list(F = 0.17, identified = TRUE, details = list(sig = c(0.05, 0.04, 0.03)))
  out <- ploidy_call(sce, "248", g = 0.965, F = Ff)
  q <- stats::qnorm(0.975)
  sd2 <- sqrt(0.05^2 + 1 / 4e4); sd4 <- sqrt(0.04^2 + 1 / 4e4)
  expect_equal(out$dna_content, c(rep(2, 12), rep(4, 4)), tolerance = 1e-9)
  expect_equal(out$dna_content_hi[1] - 2, q * 2.17 * 1.17 * sd2, tolerance = 1e-9)
  expect_equal(2 - out$dna_content_lo[1], q * 2.17 * 1.17 * sd2, tolerance = 1e-9)
  expect_equal(out$dna_content_hi[13] - 4, q * 4.17 * 3.17 * sd4, tolerance = 1e-9)
  bg <- S4Vectors::metadata(out)$ploidy_prior$params$by_group
  expect_equal(c(bg$sig_G1, bg$sig_G2), c(0.05, 0.04))
  # fit_offset_F names details$sig by its states: read at '2' and '4', whatever the order or the other states
  Fn <- list(F = 0.17, identified = TRUE, details = list(sig = c(`1` = 0.09, `2` = 0.05, `4` = 0.04, `8` = 0.03)))
  outn <- ploidy_call(sce, "248", g = 0.965, F = Fn)
  bgn <- S4Vectors::metadata(outn)$ploidy_prior$params$by_group
  expect_equal(c(bgn$sig_G1, bgn$sig_G2), c(0.05, 0.04))
  expect_equal(outn$dna_content_hi, out$dna_content_hi)
  Fr <- list(F = 0.17, identified = TRUE, details = list(sig = c(`4` = 0.04, `2` = 0.05)))
  expect_equal(ploidy_call(sce, "248", g = 0.965, F = Fr)$dna_content_hi, out$dna_content_hi)
  # a sigma argument overrides the fit, floored at sigma_floor
  out2 <- ploidy_call(sce, "248", g = 0.965, F = Ff, sigma = c(0.01, 0.01))
  bg2 <- S4Vectors::metadata(out2)$ploidy_prior$params$by_group
  expect_equal(c(bg2$sig_G1, bg2$sig_G2), c(0.03, 0.03))
  # gated cells: interval from the flat-weight argmax
  sce$n_cells[1] <- 2
  out3 <- ploidy_call(sce, "248", g = 0.965, F = Ff, cells_per_well = "n_cells")
  expect_equal(out3$ploidy_class[1], "multi")
  expect_equal(out3$dna_content[1], 2 - 0.17, tolerance = 1e-9)   # K built with N = 1, read with N = 2
  expect_equal(out3$dna_content_hi[1] - out3$dna_content[1], q * 2.17 * 1.17 * sd2, tolerance = 1e-9)
})

test_that("g from colData overlap_g (with a message), from a fit list, or per group", {
  sce <- pp_sce(rep(2, 3))
  sce$overlap_g <- 0.965
  expect_message(a <- ploidy_call(sce, F = 0.17), "overlap_g")
  b <- ploidy_call(sce, g = list(g = 0.965, lo = 0.96, hi = 0.97), F = 0.17)
  expect_equal(a$dna_content, b$dna_content)
  expect_equal(b$dna_content, rep(2, 3), tolerance = 1e-9)
  sce$exp <- c("A", "A", "B")
  d <- ploidy_call(sce, g = c(A = 0.965, B = 0.975), F = list(A = 0.17, B = list(F = 0.1, identified = TRUE)),
                   group = "exp")
  expect_equal(d$dna_content[1:2], c(2, 2), tolerance = 1e-9)
  expect_false(isTRUE(all.equal(d$dna_content[3], 2)))
  bg <- S4Vectors::metadata(d)$ploidy_prior$params$by_group
  expect_equal(bg$F, c(0.17, 0.1))
  expect_equal(bg$F_identified, c(NA, TRUE))
  sce$overlap_g <- NULL
  expect_error(ploidy_call(sce, F = 0.17), "overlap_g")
  expect_error(ploidy_call(sce, g = c(0.9, 0.95), F = 0.17), "g must be")
})

test_that("ploidy_call on overlap assays is report-only and writes its metadata", {
  cells <- c(lapply(1:15, function(i) flat(2.17, 700 + i)), lapply(1:5, function(i) flat(4.17, 800 + i)))
  sce <- qc_sce(cells, g_true = 0.965)
  colnames(sce) <- sprintf("c%02d", 1:20)
  SummarizedExperiment::assay(sce, "hmm_cn", withDimnames = FALSE) <- matrix(2, nrow(sce), ncol(sce))
  SummarizedExperiment::assay(sce, "copy", withDimnames = FALSE) <- matrix(2, nrow(sce), ncol(sce))
  sce$corr.ploidy <- 2
  sce$cycle_label <- "G1"
  sce$s_phase <- c(FALSE, FALSE, TRUE, rep(FALSE, 17))
  sce$qc_class <- "pass"
  before <- SummarizedExperiment::colData(sce)
  out <- ploidy_call(sce, "248", g = 0.965, F = list(F = 0.17, identified = TRUE))
  for (nm in names(before)) expect_identical(out[[nm]], before[[nm]])
  for (a in SummarizedExperiment::assayNames(sce)) {
    expect_identical(SummarizedExperiment::assay(out, a), SummarizedExperiment::assay(sce, a))
  }
  new_cols <- c("wc_r", "wc_C", "flat_share", "dna_content", "dna_content_lo", "dna_content_hi", "ploidy_class",
                "ploidy_call", "ploidy_posterior", "ploidy_argmax", "ploidy_z", "ploidy_prior", "prior_applied")
  expect_true(all(new_cols %in% names(SummarizedExperiment::colData(out))))
  expect_equal(out$ploidy_class[3], "S")
  expect_equal(out$ploidy_call[-3], c(rep(2L, 14), rep(4L, 5)))
  expect_lt(max(abs(out$dna_content[-3] - c(rep(2, 14), rep(4, 5)))), 0.1)
  expect_true(all(out$dna_content_lo[-3] < out$dna_content[-3] & out$dna_content[-3] < out$dna_content_hi[-3]))
  md <- S4Vectors::metadata(out)$ploidy_prior
  expect_named(md, c("gate", "reachability", "max_posterior", "params"))
  expect_equal(sort(unique(md$max_posterior$state)), 1:10)
  expect_named(md$gate, c("group", "n_eligible", "between_share", "v_modes", "gate_ok", "reason"))
  expect_true(md$gate$gate_ok)
  expect_equal(md$gate$n_eligible, 19L)
  expect_true(all(c(2, 4) %in% md$reachability$state))
  expect_equal(md$params$ploidy_prior, "248")
  expect_true(all(out$ploidy_prior == "248"))
  # a second run reads the stored whole-cell columns and gives the same result
  again <- ploidy_call(out, "248", g = 0.965, F = list(F = 0.17, identified = TRUE))
  expect_equal(again$ploidy_class, out$ploidy_class)
  expect_equal(again$dna_content, out$dna_content)
})

test_that("ploidy_call(F = 'cell'): v = K - F_cell per cell, and F_unreliable is gated with any prior", {
  # cells on the model with their own F (cell 6 has no F estimate: planted 0.2, F_cell NA)
  Fc <- c(0.05, 0.17, 0.30, 0.17, 0.70, NA, 0.17, 0.10, 0.17, 0.25, 0.17, 0.12)
  v <- c(2, 2, 2, 4, 2, 2, 2, 2, 2, 4, 2, 2)
  sce <- pp_sce(v, F = ifelse(is.finite(Fc), Fc, 0.2), frags = c(rep(1e6, 10), 1e5, 1e6))
  sce$F_cell <- Fc
  sce$F_reliable <- is.finite(Fc) & Fc <= 0.6          # as cell_offset_F sets it (F_max = 0.6)
  sce$F_reliable[9] <- NA                              # NA counts as unreliable
  sce$s_phase[8] <- TRUE; sce$F_reliable[8] <- FALSE   # S comes before F_unreliable
  sce$F_reliable[11] <- FALSE                          # shallow comes before F_unreliable
  out <- ploidy_call(sce, "none", g = 0.965, F = "cell")
  K <- 1 / (1 - sce$wc_r / 0.965)
  expect_equal(out$dna_content, K - Fc)
  expect_equal(out$dna_content[-6], v[-6], tolerance = 1e-9)
  expect_true(is.na(out$dna_content[6]))
  expect_equal(out$dna_content[5], 2, tolerance = 1e-9)        # unreliable: gated, but v still uses its F_cell
  expect_true(is.finite(out$dna_content_lo[5]))
  expect_equal(out$ploidy_class, c(rep("continuous", 4), "F_unreliable", "F_unreliable", "continuous", "S",
                                   "F_unreliable", "continuous", "shallow", "continuous"))
  expect_true(all(is.na(out$ploidy_posterior[c(5, 6, 8, 9, 11)])))
  # the posterior of the eligible cells uses each cell's own F: argmax at its v
  expect_equal(out$ploidy_argmax[c(1:4, 7, 10, 12)], as.integer(v[c(1:4, 7, 10, 12)]))
  bg <- S4Vectors::metadata(out)$ploidy_prior$params$by_group
  expect_equal(bg$F, stats::median(Fc, na.rm = TRUE))
  expect_equal(bg$F_source, "cell (colData F_cell)")
  expect_false(bg$F_fallback)
  expect_true(is.na(bg$F_identified))
  # with a prior: the same F_unreliable gate, and no group F_unidentified gate (even with max_F below every F_cell)
  pr <- ploidy_call(sce, "248", g = 0.965, F = "cell", max_F = 0.01, sample_gate = FALSE)
  expect_false(any(pr$ploidy_class == "F_unidentified"))
  expect_equal(pr$ploidy_class[c(5, 6, 8, 9, 11)], c("F_unreliable", "F_unreliable", "S", "F_unreliable", "shallow"))
  expect_equal(pr$ploidy_call[c(1, 4, 10)], c(2L, 4L, 4L))
  expect_equal(pr$dna_content, out$dna_content)
  # per group: the group median of F_cell
  sce$exp <- rep(c("A", "B"), each = 6)
  gg <- ploidy_call(sce, "none", g = 0.965, F = "cell", group = "exp")
  expect_equal(S4Vectors::metadata(gg)$ploidy_prior$params$by_group$F,
               c(stats::median(Fc[1:6], na.rm = TRUE), stats::median(Fc[7:12])))
  expect_equal(gg$dna_content, out$dna_content)
})

test_that("ploidy_call(F = 'cell') with one F_cell for every cell equals the same number as F", {
  s <- pp_sce(c(rep(2, 12), rep(4, 4), 2.6, 3.3))
  s$F_cell <- 0.17
  s$F_reliable <- TRUE
  for (p in c("none", "248")) {
    a <- ploidy_call(s, p, g = 0.965, F = "cell")
    b <- ploidy_call(s, p, g = 0.965, F = 0.17)
    for (nm in c("dna_content", "dna_content_lo", "dna_content_hi", "ploidy_class", "ploidy_call", "ploidy_posterior",
                 "ploidy_argmax", "ploidy_z", "prior_applied")) {
      expect_equal(a[[nm]], b[[nm]])
    }
    ma <- S4Vectors::metadata(a)$ploidy_prior; mb <- S4Vectors::metadata(b)$ploidy_prior
    expect_equal(ma$gate, mb$gate)
    expect_equal(ma$reachability, mb$reachability)
  }
  # without F_reliable: a finite F_cell counts as reliable, with a message; without F_cell: an error
  s$F_cell[3] <- NA
  s$F_reliable <- NULL
  expect_message(m <- ploidy_call(s, "none", g = 0.965, F = "cell"), "F_reliable not found")
  expect_equal(m$ploidy_class[2:4], c("continuous", "F_unreliable", "continuous"))
  s$F_cell <- NULL
  expect_error(ploidy_call(s, "none", g = 0.965, F = "cell"), "needs colData F_cell")
})

test_that("ploidy_call(F = 'cell') without F_reliable: an F_cell above F_max is unreliable (review S3)", {
  # before: every finite F_cell counted as reliable, so cell 2 (F_cell 0.8) was not gated F_unreliable but reached
  # the DNA-content gates (v = K - 0.8)
  s <- pp_sce(c(2, 2, 2))
  s$F_cell <- c(0.17, 0.8, 0.5)
  expect_message(m <- ploidy_call(s, "none", g = 0.965, F = "cell"), "finite F_cell <= 0.6 count as reliable")
  expect_equal(m$ploidy_class, c("continuous", "F_unreliable", "continuous"))
  expect_equal(m$dna_content, 2.17 - s$F_cell, tolerance = 1e-9)
  # F_max of cell_offset_F (metadata) when present
  S4Vectors::metadata(s)$cell_offset_F <- list(F_max = 0.4)
  expect_message(m2 <- ploidy_call(s, "none", g = 0.965, F = "cell"), "finite F_cell <= 0.4 count as reliable")
  expect_equal(m2$ploidy_class, c("continuous", "F_unreliable", "F_unreliable"))
})
