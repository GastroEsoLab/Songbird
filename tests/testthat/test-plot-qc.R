# QC plot printer (plot_cn_qc) and its per-bin data (cn_profile_data); profile_sce() is in helper-synthetic.R

cn1 <- c(rep(2, 100), rep(2, 40), rep(3, 60), rep(4, 100))

test_that("cn_profile_data puts read depth, overlaps and adjacency on the same copy-number scale", {
  sce <- profile_sce(list(cn1), g = 0.98)
  p <- cn_profile_data(sce, 1, g = 0.98, mu = 200)
  b <- p$bins
  inner <- c(20:80, 160:180, 220:280)              # away from changes and chromosome ends
  expect_equal(b$depth_cn[inner], cn1[inner])
  expect_lt(max(abs(b$overlap_roll[inner] - cn1[inner])), 1e-6)
  expect_lt(max(abs(b$adjacency_roll[inner] - cn1[inner])), 1e-6)
  expect_equal(nrow(p$segments), 4L)
  expect_equal(p$segments$overlap_cn, c(2, 2, 3, 4))
  # without mu' no adjacency estimate
  expect_true(all(is.na(cn_profile_data(sce, 1, g = 0.98)$bins$adjacency_roll)))
})

test_that("qc_page_note shows the 1.8.0 per-cell results that are present, and nothing otherwise", {
  sce <- profile_sce(list(cn1, rep(2, 300)))
  cd <- as.data.frame(SummarizedExperiment::colData(sce))
  expect_identical(qc_page_note(cd, 1), "")
  cd$qc_class <- c("warn", "pass"); cd$qc_flags <- c("S_phase;low_library", "")
  cd$s_phase <- c(TRUE, FALSE); cd$s_rt_slope <- c(0.042, -0.001); cd$s_rt_t <- c(6.1, -0.2); cd$s_power <- c("ok", "low")
  cd$s_uncalibrated <- c(FALSE, FALSE)
  cd$contam_line <- c(0.012, NA); cd$contam_local <- c(0.001, NA); cd$contam_scale <- "foreign"
  cd$ploidy_prior <- "248"; cd$ploidy_call <- c(NA, 2L); cd$ploidy_class <- c("S", "2")
  cd$ploidy_posterior <- c(NA, 0.99); cd$dna_content <- c(2.9, 2.03); cd$dna_content_lo <- c(2.7, 1.96); cd$dna_content_hi <- c(3.1, 2.1)
  n1 <- qc_page_note(cd, 1); n2 <- qc_page_note(cd, 2)
  expect_match(n1, "QC warn (S_phase, low_library)", fixed = TRUE)
  expect_match(n1, "S phase yes (slope +4.2%/SD, t 6.1), power ok", fixed = TRUE)
  expect_match(n1, "contamination 1.20% (local 0.10%)", fixed = TRUE)
  expect_match(n1, "prior 248: class S, DNA content 2.90 [2.70, 3.10]", fixed = TRUE)
  expect_match(n2, "QC pass; S phase no", fixed = TRUE)
  expect_match(n2, "prior 248: call 2 (posterior 0.99), DNA content 2.03 [1.96, 2.10]", fixed = TRUE)
  expect_false(grepl("contamination", n2))           # NA share: left out
  cd$s_uncalibrated <- c(TRUE, FALSE); cd$s_phase[1] <- NA
  expect_match(qc_page_note(cd, 1), "S phase uncalibrated (multi-cell well)", fixed = TRUE)
})

test_that("qc_page_note adds the 1.9.0 results (overall verdict, F_cell, unidentified bins) on a line of their own", {
  sce <- profile_sce(list(cn1, rep(2, 300), rep(4, 300)))
  cd <- as.data.frame(SummarizedExperiment::colData(sce))
  cd$qc_class <- c("warn", "pass", "fail"); cd$qc_flags <- c("S_phase", "", "contam_local")
  base <- vapply(1:3, function(j) qc_page_note(cd, j), "")
  expect_false(any(grepl("\n", base)))                        # without the 1.9.0 columns: one line, as in 1.8.0
  expect_identical(base[2], "QC pass")
  cd$qc_overall <- c("warn", NA, "fail")
  cd$qc_overall_flags <- c("S_phase;karyotype", "contamination_not_assessed", "F_unreliable")
  cd$F_cell <- c(0.0823, NA, 0.71); cd$F_cell_se <- c(0.0104, NA, NA)
  cd$F_status <- c("ok", "no_estimate", "unreliable")
  cd$hmm_unidentified_frac <- c(0.15, 0, NA)
  n <- vapply(1:3, function(j) qc_page_note(cd, j), "")
  expect_identical(n[1], paste0("overall warn (S_phase, karyotype); F_cell 0.082 +- 0.010 (ok); unidentified bins 15.0%\n",
                                base[1]))
  expect_identical(n[2], paste0("F_cell no_estimate; unidentified bins 0.0%\n", base[2]))  # qc_overall NA: left out
  expect_identical(n[3], paste0("overall fail (F_unreliable); F_cell 0.710 (unreliable)\n", base[3]))  # NA SE, NA share
  # 1.9.0 columns only: the 1.9.0 line alone; F_cell without SE or status column
  cd0 <- as.data.frame(SummarizedExperiment::colData(sce))
  cd0$F_cell <- c(0.1, -0.05, NA)
  expect_identical(qc_page_note(cd0, 1), "F_cell 0.100")
  expect_identical(qc_page_note(cd0, 2), "F_cell -0.050")
  expect_identical(qc_page_note(cd0, 3), "")
  cd0$F_cell <- NULL; cd0$qc_overall <- c("pass", "fail", NA); cd0$hmm_unidentified_frac <- c(NA, 0.02, NA)
  expect_identical(qc_page_note(cd0, 1), "overall pass")
  expect_identical(qc_page_note(cd0, 2), "overall fail; unidentified bins 2.0%")
  expect_identical(qc_page_note(cd0, 3), "")
})

test_that("plot_cn_qc writes one PDF with a summary and a page per cell", {
  sce <- profile_sce(list(cn1, rep(2, 300), rep(4, 300)))
  sce$cycle_label <- c("S", "G1", "G2")
  f <- withr::local_tempfile(fileext = ".pdf")
  expect_equal(plot_cn_qc(sce, f), f)
  expect_gt(file.size(f), 10000)
  f2 <- withr::local_tempfile(fileext = ".pdf")
  plot_cn_qc(sce, f2, cells = "cell2")
  expect_lt(file.size(f2), file.size(f))
  # with the 1.8.0 columns the pages get a second subtitle line
  sce$qc_class <- c("pass", "warn", "fail"); sce$qc_flags <- c("", "S_phase", "contam_local")
  sce$s_phase <- c(FALSE, TRUE, NA); sce$ploidy_prior <- "none"; sce$ploidy_class <- "continuous"; sce$dna_content <- c(3, 2, 4)
  f3 <- withr::local_tempfile(fileext = ".pdf")
  expect_equal(plot_cn_qc(sce, f3), f3)
  expect_gt(file.size(f3), 10000)
  # and with the 1.9.0 columns a third line
  sce$qc_overall <- c("pass", "warn", "fail"); sce$qc_overall_flags <- c("", "S_phase", "contam_local;F_unreliable")
  sce$F_cell <- c(0.02, 0.1, 0.7); sce$F_cell_se <- 0.01; sce$F_status <- c("ok", "ok", "unreliable")
  sce$hmm_unidentified_frac <- c(0, 0.15, 0.01)
  f4 <- withr::local_tempfile(fileext = ".pdf")
  expect_equal(plot_cn_qc(sce, f4), f4)
  expect_gt(file.size(f4), 10000)
})
