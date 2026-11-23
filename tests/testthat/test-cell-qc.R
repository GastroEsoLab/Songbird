# cell_qc_score (module 3) on songbird-like objects with constructed colData. Synthetic values only.

# object with the given colData columns (one row per cell) and a dummy assay
cd_sce <- function(cd) {
  n <- nrow(cd)
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = matrix(0, 2, n)))
  colnames(sce) <- paste0("cell", seq_len(n))
  for (v in names(cd)) SummarizedExperiment::colData(sce)[[v]] <- cd[[v]]
  sce
}

# a clean cell, repeated n times
clean_cd <- function(n) {
  data.frame(contam_local = rep(0.001, n), contam_z_local = 0.5, contam_noindex = 1e-4, contam_z_noindex = 0.2,
             contam_line = 0.01, contam_total = 0.012, contam_n = 5e5, overlap_fragments = 5e5, s_phase = FALSE,
             wc_K = 2.2, hmm_ploidy = 2.05, qc_pass = TRUE, stringsAsFactors = FALSE)
}

test_that("each check triggers exactly when its rule holds", {
  cd <- clean_cd(21)
  cd[2, c("contam_local", "contam_z_local")] <- c(0.03, 5)      # local fail
  cd[3, c("contam_local", "contam_z_local")] <- c(0.03, 2)      # share high, z low: no
  cd[4, c("contam_local", "contam_z_local")] <- c(0.01, 10)     # z high, share low: no
  cd[5, c("contam_local", "contam_z_local")] <- c(0.02, 5)      # at the threshold: no (strict)
  cd[6, c("contam_noindex", "contam_z_noindex")] <- c(0.01, 4)  # no-index fail
  cd[7, c("contam_noindex", "contam_z_noindex")] <- c(0.01, 1)  # z low: no
  cd$contam_line[8] <- 0.04                                      # hopping: warn
  cd$overlap_fragments[9] <- 1e5; cd$contam_line[9] <- 0.05      # low library; hopping not counted there
  cd$s_phase[10] <- TRUE                                         # S: warn
  cd[11, c("contam_local", "contam_z_local", "contam_line")] <- c(0.05, 8, 0.05); cd$s_phase[11] <- TRUE
  cd$overlap_fragments[12] <- 3e5                                # at the threshold: not low
  cd$contam_noindex[13] <- 0.004; cd$contam_z_noindex[13] <- 9   # below noindex_max: no
  cd$contam_line[14] <- 0.03                                     # at line_max: no
  cd$overlap_fragments[15] <- NA; cd$contam_n[15] <- 1e5         # library from contam_n
  cd$overlap_fragments[16] <- 2.9e5                              # low library alone
  cd[17, c("contam_noindex", "contam_z_noindex", "contam_line")] <- c(0.02, 3.5, 0.08)  # fail + hopping
  cd[18, c("contam_local", "contam_z_local")] <- c(0.03, 3)      # z at z_min: no (strict)
  cd[19, c("contam_noindex", "contam_z_noindex")] <- c(0.005, 9) # no-index share at noindex_max: no (strict)
  cd[20, c("contam_noindex", "contam_z_noindex")] <- c(0.01, 3)  # no-index z at z_min: no (strict)
  cd[21, c("overlap_fragments", "contam_n", "contam_line")] <- c(NA, NA, 0.05)  # hopping counts, library unknown
  out <- cell_qc_score(cd_sce(cd))
  expect_equal(out$qc_class, c("pass", "fail", "pass", "pass", "pass", "fail", "pass", "warn", "warn", "warn",
                               "fail", "pass", "pass", "pass", "warn", "warn", "fail", "pass", "pass", "pass",
                               "warn"))
  expect_equal(out$qc_score, c(0L, 1L, 0L, 0L, 0L, 1L, 0L, 1L, 1L, 1L, 3L, 0L, 0L, 0L, 1L, 1L, 2L, 0L, 0L, 0L,
                               1L))
  expect_equal(out$qc_flags[c(1, 2, 6, 8, 9, 10, 11, 15, 17, 18, 19, 20, 21)],
               c("", "contam_local", "contam_noindex", "hopping_high", "low_library", "S_phase",
                 "contam_local;hopping_high;S_phase", "low_library", "contam_noindex;hopping_high", "", "", "",
                 "hopping_high;library_not_assessed"))
})

test_that("thresholds are arguments", {
  out <- cell_qc_score(cd_sce(clean_cd(1)), line_max = 0.005)
  expect_equal(out$qc_flags, "hopping_high")
  out <- cell_qc_score(cd_sce(clean_cd(1)), min_fragments = 1e6)
  expect_equal(out$qc_flags, "low_library")
  out <- cell_qc_score(cd_sce(clean_cd(1)), local_max = 5e-4, z_min = 0.1)
  expect_equal(out$qc_class, "fail")
})

test_that("missing inputs are not assessed and not counted", {
  cd <- clean_cd(6)
  cd[1, c("contam_local", "contam_z_local", "contam_noindex", "contam_z_noindex", "contam_line")] <- NA
  cd$s_phase[2] <- NA
  cd$contam_local[3] <- 0.05; cd$contam_z_local[3] <- NA          # share high but no z: not assessed
  cd$contam_line[4] <- NA
  cd$overlap_fragments[5] <- NA; cd$contam_n[5] <- NA
  cd[6, c("contam_noindex", "contam_z_noindex")] <- c(NA, 10)
  out <- cell_qc_score(cd_sce(cd))
  expect_equal(out$qc_flags, c("contamination_not_assessed", "S_not_assessed", "contam_local_not_assessed",
                               "hopping_not_assessed", "library_not_assessed", "contam_noindex_not_assessed"))
  expect_equal(out$qc_score, rep(0L, 6))
  expect_equal(out$qc_class, rep("pass", 6))

  # absent columns: only the library check can be made
  only <- cd_sce(data.frame(overlap_fragments = c(5e5, 1e5)))
  out <- cell_qc_score(only)
  expect_equal(out$qc_flags, c("contamination_not_assessed;S_not_assessed",
                               "low_library;contamination_not_assessed;S_not_assessed"))
  expect_equal(out$qc_class, c("pass", "warn"))
  expect_equal(out$qc_contam_copies, c(NA_real_, NA_real_))

  # nothing at all: class NA
  none <- cd_sce(data.frame(other = 1:2))
  out <- cell_qc_score(none)
  expect_equal(out$qc_class, c(NA_character_, NA_character_))
  expect_equal(out$qc_score, c(0L, 0L))
  expect_equal(out$qc_flags[1], "contamination_not_assessed;library_not_assessed;S_not_assessed")
})

test_that("the S check can be switched off", {
  cd <- clean_cd(2)
  cd$s_phase <- c(TRUE, NA)
  out <- cell_qc_score(cd_sce(cd), use_s_phase = FALSE)
  expect_equal(out$qc_class, c("pass", "pass"))
  expect_equal(out$qc_flags, c("", ""))
  out <- cell_qc_score(cd_sce(cd))
  expect_equal(out$qc_class, c("warn", "pass"))
  expect_equal(out$qc_flags, c("S_phase", "S_not_assessed"))
})

test_that("fail takes precedence over warn, warn over pass", {
  cd <- clean_cd(4)
  cd$s_phase[1:3] <- TRUE                                        # warn in all three
  cd[2, c("contam_noindex", "contam_z_noindex")] <- c(0.02, 6)   # + fail
  cd$overlap_fragments[3] <- 1e4                                 # + another warn
  out <- cell_qc_score(cd_sce(cd))
  expect_equal(out$qc_class, c("warn", "fail", "warn", "pass"))
  expect_equal(out$qc_score, c(1L, 2L, 2L, 0L))
})

test_that("contamination in copies is k / (1 - f)^2 - k", {
  cd <- clean_cd(8)
  cd$contam_total[2] <- NA; cd$contam_line[2] <- 0.02; cd$contam_noindex[2] <- 0.001   # f = line + noindex
  cd$wc_K[3] <- NA; cd$hmm_ploidy[3] <- 3.9                                           # k from hmm_ploidy
  cd$wc_K[4] <- Inf                                                                   # above range: NA
  cd$contam_total[5] <- -0.01                                                         # negative share: 0
  cd$contam_total[6] <- NA; cd$contam_line[6] <- NA                                   # no f: NA
  cd$wc_K[7] <- 4.4; cd$contam_total[7] <- 0.1
  cd$contam_total[8] <- NA; cd$contam_line[8] <- 0.02; cd$contam_noindex[8] <- -0.015 # negative part: 0
  out <- cell_qc_score(cd_sce(cd))
  Fc <- function(f, k) k / (1 - f)^2 - k
  expect_equal(out$qc_contam_copies,
               c(Fc(0.012, 2), Fc(0.021, 2), Fc(0.012, 4), NA, 0, NA, Fc(0.1, 4), Fc(0.02, 2)))
  # about 2 f k for small f
  expect_equal(out$qc_contam_copies[1], 2 * 0.012 * 2, tolerance = 0.05)

  # k given: a number, one per cell, or a colData column
  expect_equal(cell_qc_score(cd_sce(cd), k = 2)$qc_contam_copies[c(1, 4, 7)], Fc(c(0.012, 0.012, 0.1), 2))
  expect_equal(cell_qc_score(cd_sce(cd), k = 1:8)$qc_contam_copies[7], Fc(0.1, 7))
  cd$my_k <- 3
  expect_equal(cell_qc_score(cd_sce(cd), k = "my_k")$qc_contam_copies[1], Fc(0.012, 3))
  expect_error(cell_qc_score(cd_sce(cd), k = 1:3), "one value per cell")
  expect_error(cell_qc_score(cd_sce(cd), k = "no_such_column"), "not a colData column")   # a misspelt name
  expect_error(cell_qc_score(cd_sce(cd), k = TRUE), "must be a number")
})

test_that("existing columns are kept and the settings are recorded", {
  cd <- clean_cd(3)
  cd$qc_pass <- c(TRUE, FALSE, NA)
  cd[2, c("contam_local", "contam_z_local")] <- c(0.1, 20)
  sce <- cd_sce(cd)
  out <- cell_qc_score(sce, line_max = 0.04)
  before <- as.data.frame(SummarizedExperiment::colData(sce))
  after <- as.data.frame(SummarizedExperiment::colData(out))
  expect_identical(after[, names(before)], before)
  expect_true(all(c("qc_contam_copies", "qc_flags", "qc_score", "qc_class") %in% names(after)))
  expect_type(out$qc_flags, "character")
  expect_type(out$qc_score, "integer")
  md <- S4Vectors::metadata(out)$cell_qc_score
  expect_equal(md$line_max, 0.04)
  expect_equal(md$min_fragments, 3e5)
})

# ---- 1.15.0: the fallback of k is the ploidy that made the calls

test_that("qc_contam_copies falls back to the ploidy that made the calls (1.15.0)", {
  Fc <- function(f, k) k / (1 - f)^2 - k
  # an object of the default pipeline: no wc_K, no hmm_ploidy; corr.ploidy counts where the source is "excess"
  cd <- data.frame(contam_total = rep(0.012, 4), corr.ploidy = c(2.04, 3.6, NA, 2.9),
                   scale_ploidy = c(2.04, 3.6, NA, 2.9),
                   ploidy_source = c("excess", "excess", "too_shallow", "no_estimate"), stringsAsFactors = FALSE)
  out <- cell_qc_score(cd_sce(cd))
  expect_equal(out$qc_contam_copies, c(Fc(0.012, 2), Fc(0.012, 4), NA, NA))
  expect_equal(S4Vectors::metadata(out)$cell_qc_score$k, "round(wc_K), else round(corr.ploidy)")
  expect_identical(out$corr.ploidy, cd$corr.ploidy)
  # wc_K stays first
  cd$wc_K <- c(3.2, NA, NA, NA)
  expect_equal(cell_qc_score(cd_sce(cd))$qc_contam_copies, c(Fc(0.012, 3), Fc(0.012, 4), NA, NA))
  # both estimates: the calls (corr.ploidy), not hmm_ploidy
  cd$wc_K <- NULL; cd$hmm_ploidy <- 6
  expect_equal(cell_qc_score(cd_sce(cd))$qc_contam_copies, c(Fc(0.012, 2), Fc(0.012, 4), NA, NA))
  # an object of the overlap HMM alone: hmm_ploidy of every cell, as in 1.14.0 (an above-range cell included)
  old <- data.frame(contam_total = rep(0.012, 3), hmm_ploidy = c(2.1, 3.9, 10.2), corr.ploidy = c(2.1, NA, NA),
                    ploidy_source = c("hmm", "pooled_ratio", "above_range"), stringsAsFactors = FALSE)
  oo <- cell_qc_score(cd_sce(old))
  expect_equal(oo$qc_contam_copies, c(Fc(0.012, 2), Fc(0.012, 4), Fc(0.012, 10)))
  expect_equal(S4Vectors::metadata(oo)$cell_qc_score$k, "round(wc_K), else round(hmm_ploidy)")
  # review of 1.15.0: the calling estimate is read with ploidy_method(). Every cell of the default estimate too
  # shallow, an HMM run as a second opinion: the calls (none), not hmm_ploidy
  sh <- data.frame(contam_total = rep(0.012, 2), corr.ploidy = NA_real_, hmm_ploidy = c(2.1, 3.9),
                   ploidy_source = "too_shallow", hmm_source = "hmm", stringsAsFactors = FALSE)
  s2 <- cd_sce(sh); S4Vectors::metadata(s2)$ploidy_method <- "excess"
  expect_true(all(is.na(cell_qc_score(s2)$qc_contam_copies)))
  # method "window" of 1.15.0 (ploidy_source "window"): corr.ploidy, also next to an hmm_ploidy
  wn <- data.frame(contam_total = rep(0.012, 3), corr.ploidy = c(2.1, 3.9, NA), hmm_ploidy = 6,
                   ploidy_source = "window", stringsAsFactors = FALSE)
  ow <- cell_qc_score(cd_sce(wn))
  expect_equal(ow$qc_contam_copies, c(Fc(0.012, 2), Fc(0.012, 4), NA))
  expect_equal(S4Vectors::metadata(ow)$cell_qc_score$k, "round(wc_K), else round(corr.ploidy)")
  # Q4: method "window" before 1.15.0 (corr.ploidy, no ploidy_source, no hmm_ploidy): every finite corr.ploidy
  # (1.14.0 gave NA)
  lg <- data.frame(contam_total = rep(0.012, 3), corr.ploidy = c(2.1, 3.9, NA), stringsAsFactors = FALSE)
  expect_equal(cell_qc_score(cd_sce(lg))$qc_contam_copies, c(Fc(0.012, 2), Fc(0.012, 4), NA))
  # the synthetic object of the default pipeline
  sce <- default_sce(); sce$contam_total <- 0.012
  ds <- cell_qc_score(sce, min_fragments = 1e4)
  expect_equal(ds$qc_contam_copies, c(Fc(0.012, round(sce$corr.ploidy[1:4])), NA))
  expect_equal(ds$qc_flags[5], "low_library;contamination_not_assessed;S_not_assessed")
  expect_identical(SummarizedExperiment::assay(ds, "copy"), SummarizedExperiment::assay(sce, "copy"))
})
