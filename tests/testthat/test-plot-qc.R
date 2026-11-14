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
})
