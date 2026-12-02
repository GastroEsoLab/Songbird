# 1.8.0 QC module 1: contamination scorer from exact-fragment twins (R/chipContamination.R). Synthetic plates
# from helper-plate.R; files only in temporary folders.

bedpe_lines <- function(...) {
  x <- list(...)
  data.table::rbindlist(lapply(x, function(v) data.table::as.data.table(as.list(v))))
}
write_lines <- function(dt, file) data.table::fwrite(dt, file, sep = "\t", col.names = FALSE)

test_that("chip_wells names wells like process.cell, reads positions and joins M and s by cell ID", {
  f <- c("/x/SYN-R01-C02.bam.bedpe.gz", "/x/SYN-R03-C04.bedpe.gz", "/x/SYN-R05-C06.bedpe")
  w <- chip_wells(f, experiment = "E1")
  expect_equal(w$cell_id, c("SYN-R01-C02", "SYN-R03-C04", "SYN-R05-C06"))
  expect_equal(w$row, c(1L, 3L, 5L)); expect_equal(w$column, c(2L, 4L, 6L))
  expect_equal(w$experiment, rep("E1", 3)); expect_equal(w$control, rep(FALSE, 3))
  expect_true(all(is.na(w$M)) && all(is.na(w$s)))
  # M and s from a well_exposure-like table (other order, one cell missing)
  ex <- data.frame(cell_id = c("SYN-R05-C06", "SYN-R01-C02"), M = c(500, 100), s = c(0.5, 0.1))
  w2 <- chip_wells(f, M = ex, control = c(FALSE, TRUE, FALSE))
  expect_equal(w2$M, c(100, NA, 500)); expect_equal(w2$s, c(0.1, NA, 0.5))
  expect_equal(w2$control, c(FALSE, TRUE, FALSE))
  w3 <- chip_wells(f, M = c(1, 2, 3), s = 0.4)
  expect_equal(w3$M, c(1, 2, 3)); expect_equal(w3$s, rep(0.4, 3))
  expect_error(chip_wells(c("/a/SYN-R01-C01.bedpe", "/b/SYN-R01-C01.bedpe")), "duplicated cell ID")
  expect_error(chip_wells(c("/a/SYN-R01-C01.bedpe", "/b/nopos.bedpe")), "no plate position")
  expect_error(chip_wells(f, experiment = c("a", "b")), "one value per bedpe")
  # an NA path needs cell IDs (the ID is otherwise read from the file name)
  expect_error(chip_wells(c(NA, f[1])), "give cell_ids for wells without a file")
  wn <- chip_wells(c(NA, f[1]), cell_ids = c("SYN-R09-C09", "SYN-R01-C02"))
  expect_equal(wn$bedpe, c(NA, f[1])); expect_equal(wn$row, c(9L, 1L))
})

test_that("only same-chromosome, opposite-strand read pairs within max_length are keyed", {
  dir <- withr::local_tempdir()
  ok <- bedpe_lines(
    c("chr1", 100, 150, "chr1", 250, 300, "a", 60, "+", "-"),   # chr1:100, length 200, read 1 '+'
    c("chr2", 1250, 1300, "chr2", 1000, 1050, "b", 60, "-", "+"), # chr2:1000, length 300, read 1 '-'
    c("3", 100, 150, "3", 200, 250, "c", 60, "+", "-"))           # no 'chr' prefix: chromosome 3
  bad <- bedpe_lines(
    c("chr1", 500, 550, "chr3", 700, 750, "d", 60, "+", "-"),     # mates on different chromosomes
    c("chr1", 600, 650, "chr1", 800, 850, "e", 60, "+", "+"),     # FF
    c("chr1", 900, 950, "chr1", 1100, 1150, "f", 60, "-", "-"),   # RR
    c("chrM", 100, 150, "chrM", 250, 300, "g", 60, "+", "-"),     # not 1-22, X, Y
    c("chr1", 1000, 1050, "chr1", 3950, 4000, "h", 60, "+", "-"), # length 3000 > max_length
    c("chr1", 100, 150, "chr1", 250, 300, "a2", 60, "+", "-"))    # same molecule as line 1: one key
  f1 <- file.path(dir, "SYN-R01-C01.bedpe"); f2 <- file.path(dir, "SYN-R01-C02.bedpe")
  write_lines(rbind(ok, bad), f1); write_lines(rbind(bad, ok), f2)
  k <- twin_keys(f1)
  expect_length(k, 3)
  expect_true((((1 * 2^28 + 100) * 2^11 + 200) * 2 + 1) %in% k)
  expect_true((((2 * 2^28 + 1000) * 2^11 + 300) * 2 + 0) %in% k)
  expect_length(twin_keys(f1, max_length = 250), 2)
  # empty and missing files give no fragments
  f3 <- file.path(dir, "SYN-R02-C01.bedpe"); file.create(f3)
  f4 <- file.path(dir, "SYN-R02-C02.bedpe")
  expect_warning(tw <- count_twins(chip_wells(c(f1, f2, f3, f4)), n_cpu = 1, chr_cores = 1), "1 bedpe file")
  expect_equal(tw$wells$n, c(3, 3, 0, 0))
  expect_equal(unname(tw$T[1, 2]), 3)        # only the three valid molecules are twins
  expect_equal(unname(tw$T_all), unname(tw$T))
  expect_equal(tw$multiplicity$wells_per_key, 2L); expect_equal(tw$multiplicity$keys, 3L)
  expect_output(print.songbird_twins(tw), "songbird_twins: 4 wells")   # S3 dispatch needs the NAMESPACE entry
  # a file that is not a bedpe stops the run
  f5 <- file.path(dir, "SYN-R03-C01.bedpe"); write_lines(data.table::data.table(a = "chr1", b = 1, c = 2), f5)
  expect_error(count_twins(chip_wells(c(f1, f5)), n_cpu = 1, chr_cores = 1), "reading failed")
  expect_error(count_twins(chip_wells(c(f1, f2)), max_length = 3000), "max_length")
  # an empty gzipped file (about 20 bytes) and an NA path (with a cell ID) are wells without fragments
  f6 <- file.path(dir, "SYN-R04-C01.bedpe.gz"); con <- gzfile(f6, "w"); close(con)
  expect_gt(file.size(f6), 0)
  w6 <- chip_wells(c(f1, f6, NA), cell_ids = c("SYN-R01-C01", "SYN-R04-C01", "SYN-R05-C01"))
  expect_warning(tw6 <- count_twins(w6, n_cpu = 1, chr_cores = 1), "1 bedpe file")
  expect_equal(tw6$wells$n, c(3, 0, 0))
  # a line with the wrong number of fields stops the run instead of silently dropping the rest of the file
  # (plain or gzipped, in the middle or at the end); the message does not quote the line
  okl <- c("chr1\t100\t150\tchr1\t250\t300\tm1\t60\t+\t-", "chr2\t1250\t1300\tchr2\t1000\t1050\tm2\t60\t-\t+")
  short <- "chr1\t500\t550\tchr1\t700\t750\tSECRETREAD\t60\t+"                  # 9 fields
  long <- "chr1\t500\t550\tchr1\t700\t750\tSECRETREAD\t60\t+\t-\textra"           # 11 fields
  f7 <- file.path(dir, "SYN-R06-C01.bedpe"); writeLines(c(okl, short, rev(okl)), f7)
  f8 <- file.path(dir, "SYN-R06-C02.bedpe.gz"); con <- gzfile(f8, "w"); writeLines(c(okl, long, rev(okl)), con); close(con)
  f9 <- file.path(dir, "SYN-R06-C03.bedpe"); writeLines(c(okl, okl, short), f9)
  for (f in c(f7, f8, f9)) {
    msg <- tryCatch({twin_keys(f); "no error"}, error = conditionMessage)
    expect_match(msg, "wrong number of fields")
    expect_false(grepl("SECRETREAD", msg))
  }
  expect_match(tryCatch(twin_keys(f7), error = conditionMessage), "at line 3 \\(Expected 10 fields but found 9\\)")
  # a position that is not a number stops it too (fread reads the column as text, without a warning)
  f10 <- file.path(dir, "SYN-R06-C04.bedpe")
  writeLines(c(okl, "chr1\t500\tSECRET\tchr1\t700\t750\tm3\t60\t+\t-"), f10)
  expect_error(twin_keys(f10), "1 line\\(s\\) with a position that is not a number in column 3")
  # in forked mode the error reaches the caller
  expect_error(count_twins(chip_wells(c(f1, f7)), n_cpu = 2, chr_cores = 1), "reading failed for 1 file.*wrong number of fields")
})

test_that("worker failures in forked mode stop count_twins with a clear message", {
  skip_on_os("windows")
  dir <- withr::local_tempdir()
  files <- file.path(dir, sprintf("WRK-R01-C%02d.bedpe", 1:3))
  for (f in files) write_lines(bedpe_lines(c("chr1", 100, 150, "chr1", 250, 300, "a", 60, "+", "-")), f)
  w <- chip_wells(files)
  expect_equal(unname(count_twins(w, n_cpu = 2, chr_cores = 2)$T[1, 2]), 1)
  # a counting worker that fails (chromosomes 1 and 2 of the first batch)
  testthat::local_mocked_bindings(twin_chr = function(keys, ci, cap) stop("planted failure"), .package = "Songbird")
  expect_error(count_twins(w, n_cpu = 2, chr_cores = 2), "twin counting failed for 2 chromosome\\(s\\): planted failure")
  # a reading worker that dies (killed; only ever inside a forked worker, never this R session)
  ppid <- Sys.getpid()
  # (1.18.0: count_twins passes autosomes_only to twin_keys, so the mock takes it too)
  testthat::local_mocked_bindings(twin_keys = function(file, max_length = 2047L, autosomes_only = FALSE) {
    if (Sys.getpid() != ppid) tools::pskill(Sys.getpid(), tools::SIGKILL)
    stop("not in a worker")
  }, .package = "Songbird")
  expect_error(suppressWarnings(count_twins(w, n_cpu = 2, chr_cores = 1)), "reading failed for 3 file\\(s\\).*worker died")
})

test_that("keys found in more wells than the cap (pile-ups) are left out of T but kept in T_all", {
  dir <- withr::local_tempdir()
  mol <- function(st, nm) c("chr5", st, st + 50, "chr5", st + 250, st + 300, nm, 60, "+", "-")
  files <- file.path(dir, sprintf("CAP-R01-C%02d.bedpe", 1:8))
  for (i in 1:8) {
    l <- list(mol(1000, "k8"), mol(5000 + i * 1000, "own"))   # k8 in all 8 wells, one own molecule each
    if (i <= 6) l <- c(l, list(mol(2000, "k6")))              # k6 in wells 1-6
    if (i <= 2) l <- c(l, list(mol(3000, "k2")))              # k2 in wells 1-2
    write_lines(do.call(bedpe_lines, l), files[i])
  }
  tw <- count_twins(chip_wells(files), cap = 6, n_cpu = 2, chr_cores = 2)
  expect_equal(tw$wells$n, c(4, 4, 3, 3, 3, 3, 2, 2))
  expect_equal(unname(tw$T[1, 2]), 2); expect_equal(unname(tw$T_all[1, 2]), 3)
  expect_equal(unname(tw$T[1, 3]), 1); expect_equal(unname(tw$T_all[1, 3]), 2)
  expect_equal(unname(tw$T[7, 8]), 0); expect_equal(unname(tw$T_all[7, 8]), 1)
  expect_equal(tw$multiplicity$wells_per_key, c(2L, 6L, 8L)); expect_equal(tw$multiplicity$keys, c(1L, 1L, 1L))
  tw8 <- count_twins(chip_wells(files), cap = 8, n_cpu = 1, chr_cores = 1)
  expect_equal(tw8$T, tw8$T_all)
  expect_equal(tw8$T_all, tw$T_all)
})

test_that("count_twins + fit_chip_contamination recover planted hopping and local exchange from bedpe files", {
  dir <- withr::local_tempdir()
  W <- plate_layout()                                # 12 x 12: experiments A (rows 1-6) and B (rows 7-12)
  R <- plate_rates(W, seed = 11)
  sim <- sim_plate_files(W, R, dir, seed = 12)
  wells <- chip_wells(sim$wells$bedpe, experiment = sim$wells$experiment, M = sim$wells$M, s = sim$wells$s)
  wells[, zone := sim$wells$zone]
  # the synthetic libraries are on chr1, chr2 and chrX (helper-plate.R); from 1.18.0 count_twins keys the autosomes
  # only by default, so the count over all three chromosomes is asked for: autosomes_only = FALSE
  tw <- count_twins(wells, n_cpu = 2, chr_cores = 2, autosomes_only = FALSE)
  expect_equal(tw$wells$n, sim$wells$n)
  expect_false(tw$params$autosomes_only)
  # the default of 1.18.0 (four wells are enough): chrX gives no key, about 2/3 of the molecules are left
  tw_auto <- count_twins(wells[1:4], n_cpu = 1, chr_cores = 1)
  expect_true(tw_auto$params$autosomes_only)
  expect_true(all(tw_auto$wells$n < sim$wells$n[1:4]))
  expect_equal(sum(tw_auto$wells$n) / sum(sim$wells$n[1:4]), 2 / 3, tolerance = 0.05)
  fit <- fit_chip_contamination(tw, region = "zone", breaks = c(1, 2, 3, 5))
  expect_true(fit$converged)
  expect_equal(fit$scale, "foreign")
  X <- merge(fit$wells, sim$truth, by = "cell_id")
  X[, zone := sim$wells$zone[match(cell_id, sim$wells$cell_id)]]
  line_true <- X$t_hop + X$t_local
  # per-well recovery (prototype v3: correlation 0.97-1.00 on its larger plates)
  expect_gt(stats::cor(X$contam_hop, X$t_hop), 0.9)
  expect_gt(stats::cor(X$contam_local, X$t_local), 0.85)
  expect_gt(stats::cor(X$contam_line, line_true), 0.9)
  expect_gt(stats::cor(X$contam_noindex, X$t_diag), 0.8)
  expect_lt(mean(abs(X$contam_line - line_true)) / mean(line_true), 0.2)
  # kernel: flood rows 4e-3 at d = 1 and 2e-3 at d = 2; zone A columns 2e-3 and 1e-3; none in zone B
  kr <- fit$kernel
  expect_equal(kr[cls == "row" & region == "flood" & dbin == "1", kernel], 4e-3, tolerance = 0.25)
  expect_equal(kr[cls == "row" & region == "flood" & dbin == "2", kernel], 2e-3, tolerance = 0.25)
  expect_equal(kr[cls == "col" & region == "A" & dbin == "1", kernel], 2e-3, tolerance = 0.25)
  expect_lt(kr[cls == "row" & region == "B" & dbin == "1", kernel], 1e-3)
  expect_true(all(kr[floor == TRUE, kernel] == 0))
  # twins over chance by class: shared rows and columns enriched, no shared index at chance, diagonal above
  cs <- fit$class_summary
  expect_gt(cs[cls == "row" & dbin == "all", enrichment], 5)
  expect_gt(cs[cls == "col" & dbin == "all", enrichment], 3)
  # (all 'none' pairs together are at 1 by construction, since kappa comes from them: check the far bins)
  expect_equal(cs[cls == "none" & dbin == "3-4", enrichment], 1, tolerance = 0.1)
  expect_equal(cs[cls == "none" & dbin == "5+", enrichment], 1, tolerance = 0.1)
  expect_gt(cs[cls == "none" & dbin == "1", enrichment], 1.2)
  # chance per experiment pair: B's narrow lengths give more chance twins
  expect_equal(fit$kappa$source, rep("experiment_pair", 3))
  expect_gt(fit$kappa[experiment_pair == "B|B", kappa], 3 * fit$kappa[experiment_pair == "A|A", kappa])
  # flags: local excess where it was planted, diagonal exchange in the diagonal block
  blk <- X$row %in% 2:4 & X$column %in% 2:6
  expect_gt(stats::median(X$contam_z_local[X$zone == "flood"]), 3)
  expect_lt(stats::median(X$contam_z_local[X$zone == "B"]), 2)
  expect_gt(stats::median(X$contam_noindex[blk]), 10 * abs(stats::median(X$contam_noindex[!blk])))
  expect_equal(X$contam_line, X$contam_hop + X$contam_local)
  expect_equal(X$contam_total, X$contam_hop + X$contam_local_model + X$contam_noindex)
  expect_true(all(X$contam_local >= 0))
  expect_equal(X$mates_row, rep(11L, nrow(X))); expect_equal(X$mates_col, rep(11L, nrow(X)))
  expect_true(all(fit$pairs_near$d <= 2))
  # without M and s: observed twin shares, a lower bound smaller by the donors' sequenced share s (per-well
  # accuracy needs similar reads per unique fragment in all wells: see the pair-level test below; here M/L
  # varies 3.6-fold between wells)
  tw2 <- tw; tw2$wells$M <- NA_real_
  fit2 <- fit_chip_contamination(tw2, region = "zone", breaks = c(1, 2, 3, 5))
  expect_equal(fit2$scale, "twin_share"); expect_equal(unique(fit2$wells$contam_scale), "twin_share")
  ratio <- stats::median(fit2$wells$contam_line / fit$wells$contam_line)
  expect_equal(ratio, stats::median(sim$wells$s), tolerance = 0.15)
})

test_that("without M and s, twin shares are the observed twins of the planted exchange", {
  W <- plate_layout()
  R <- plate_rates(W, seed = 11)
  s1 <- sim_plate_twins(W, R, n_per_exposure = 1.3, seed = 6)
  f_foreign <- fit_chip_contamination(s1$twins, region = "zone", breaks = c(1, 2, 3, 5))
  tw <- s1$twins; tw$wells$s <- NA_real_
  f_twin <- fit_chip_contamination(tw, region = "zone", breaks = c(1, 2, 3, 5))
  expect_equal(c(f_foreign$scale, f_twin$scale), c("foreign", "twin_share"))
  X <- merge(f_twin$wells, s1$seen, by = "cell_id")
  expect_gt(stats::cor(X$contam_line, X$seen_line), 0.9)
  expect_lt(mean(abs(X$contam_line - X$seen_line)) / mean(X$seen_line), 0.2)
  expect_equal(stats::median(f_twin$wells$contam_line / f_foreign$wells$contam_line),
               stats::median(s1$twins$wells$s), tolerance = 0.15)
})

test_that("pair-level synthetic plate (port of the p6 test mode): kernel, shares, regions, exclusions", {
  W <- plate_layout()
  R <- plate_rates(W, seed = 11)
  s1 <- sim_plate_twins(W, R, seed = 5)
  fit <- fit_chip_contamination(s1$twins, region = "zone", breaks = c(1, 2, 3, 5))
  expect_true(fit$converged)
  X <- merge(fit$wells, s1$truth, by = "cell_id")
  expect_gt(stats::cor(X$contam_hop, X$t_hop), 0.9)
  expect_gt(stats::cor(X$contam_local, X$t_local), 0.9)
  expect_gt(stats::cor(X$contam_line, X$t_hop + X$t_local), 0.9)
  kr <- fit$kernel
  expect_equal(kr[cls == "row" & region == "flood" & dbin == "1", kernel], 4e-3, tolerance = 0.2)
  expect_equal(kr[cls == "row" & region == "flood" & dbin == "2", kernel], 2e-3, tolerance = 0.2)
  expect_equal(kr[cls == "col" & region == "A" & dbin == "1", kernel], 2e-3, tolerance = 0.2)
  expect_equal(fit$kappa[experiment_pair == "B|B", kappa], 1.5e-7, tolerance = 0.1)
  expect_true(all(c("A", "B", "flood", "cross", "(all)") %in% fit$phi$region))
  expect_true(all(fit$phi$phi > 0.5 & fit$phi$phi < 2))           # Poisson twins: phi near 1
  # a region function gives the same fit as the region column
  fr <- function(a, b) ifelse(a$zone == b$zone, a$zone, "cross")
  expect_equal(fit_chip_contamination(s1$twins, region = fr, breaks = c(1, 2, 3, 5))$wells, fit$wells)
  # controls and excluded wells are left out of the fit; their shares are NA
  tw <- s1$twins
  tw$wells$control[1] <- TRUE
  ex <- W$cell_id[W$row == 8 & W$column %in% 3:5]
  f4 <- fit_chip_contamination(tw, region = "zone", breaks = c(1, 2, 3, 5), exclude = ex)
  out <- f4$wells[cell_id %in% c(ex, W$cell_id[1])]
  expect_false(any(out$in_fit))
  expect_true(all(is.na(out$contam_line)) && all(is.na(out$h_row)) && all(is.na(out$mates_row)))
  expect_equal(f4$params$wells_in_fit, nrow(W) - 4L)
  expect_equal(f4$wells$mates_row[f4$wells$cell_id == W$cell_id[W$row == 8 & W$column == 1]], 8L)
  expect_warning(fit_chip_contamination(tw, breaks = c(1, 2, 3, 5), exclude = "not-a-well"), "not in the chip")
  # one region for the whole chip
  f5 <- fit_chip_contamination(s1$twins, breaks = c(1, 2, 3, 5))
  expect_equal(sort(unique(f5$kernel$region)), "all")
  # with the default breaks the 12 x 12 plate has no pairs 20+ apart: warned
  wn <- testthat::capture_warnings(fit_chip_contamination(s1$twins, region = "zone", max_iter = 20))
  expect_true(any(grepl("no same-row pairs in the floor bin", wn)))
})

test_that("phi is estimated per region and kappa falls back to the chip-wide value", {
  W <- plate_layout()
  R <- plate_rates(W, seed = 11)
  # twins of pairs inside zone B overdispersed 3-fold (quasi-Poisson phi = 3), elsewhere Poisson
  s3 <- sim_plate_twins(W, R, seed = 5, disp = c(B = 3))
  ph <- fit_chip_contamination(s3$twins, region = "zone", breaks = c(1, 2, 3, 5))$phi
  expect_gt(ph[region == "B", phi], 2.2); expect_lt(ph[region == "B", phi], 4.5)
  for (r in c("A", "flood", "cross")) expect_lt(abs(ph[region == r, phi] - 1), 0.5)
  expect_gt(ph[region == "B", phi], 2 * ph[region == "A", phi])
  expect_equal(sum(ph[region != "(all)", df]), ph[region == "(all)", df])
  # kappa: every experiment pair below kappa_min_null gets the chip-wide value
  s1 <- sim_plate_twins(W, R, seed = 5)
  f1 <- fit_chip_contamination(s1$twins, region = "zone", breaks = c(1, 2, 3, 5))
  kg <- sum(f1$kappa$null_twins) / sum(f1$kappa$chance_pairs)
  fg <- fit_chip_contamination(s1$twins, region = "zone", breaks = c(1, 2, 3, 5), kappa_min_null = 1e9)
  expect_equal(fg$kappa$source, rep("global", 3))
  expect_equal(fg$kappa$kappa, rep(kg, 3)); expect_equal(fg$params$kappa_global, kg)
  thr <- max(f1$kappa$null_twins)                    # only B|B (most chance twins) keeps its own kappa
  fm <- fit_chip_contamination(s1$twins, region = "zone", breaks = c(1, 2, 3, 5), kappa_min_null = thr)
  own <- fm$kappa$null_twins >= thr
  expect_equal(fm$kappa$experiment_pair[own], "B|B")
  expect_equal(fm$kappa$source, ifelse(own, "experiment_pair", "global"))
  expect_equal(fm$kappa$kappa[own], fm$kappa$null_twins[own] / fm$kappa$chance_pairs[own])
  expect_equal(fm$kappa$kappa[!own], rep(kg, 2))
  # the chip-wide kappa misses B's extra chance twins and overstates A's: B wells' line shares rise (by 12% on this
  # plate), A wells' fall (12%), and the error against the planted truth grows (0.0049 to 0.0081)
  isB <- f1$wells$experiment == "B"
  ratio <- function(i) stats::median(fg$wells$contam_line[i]) / stats::median(f1$wells$contam_line[i])
  expect_gt(ratio(isB), 1.05); expect_lt(ratio(!isB), 0.95)
  err <- function(f) { X <- merge(f$wells, s1$truth, by = "cell_id"); mean(abs(X$contam_line - X$t_hop - X$t_local)) }
  expect_gt(err(fg), 1.3 * err(f1))
})

test_that("the dispersion is computed in doubles: no integer overflow on chips with many line pairs", {
  ph <- data.table::data.table(region = c("a", "b"), pairs = c(50000L, 50000L), chi2 = c(5e4, 1e5))
  out <- chip_phi(ph, n_line = 100000L, n_par = 1000L)          # pairs x df = 4.95e9 > 2^31
  expect_equal(out$region, c("a", "b", "(all)"))
  expect_equal(out$df, c(49500, 49500, 99000))
  expect_equal(out$phi, c(5e4 / 49500, 1e5 / 49500, 1.5e5 / 99000))
  small <- chip_phi(data.table::data.table(region = "a", pairs = 2L, chi2 = 3), n_line = 2L, n_par = 2L)
  expect_true(all(is.na(small$phi)))                             # no df left: no dispersion
  # end to end: a 4 x 160 plate has about 52k line pairs, one region (region = NULL)
  W <- plate_layout(4L, 160L)
  s <- sim_plate_twins(W, plate_rates(W, seed = 2), seed = 4)
  expect_no_warning(fit <- fit_chip_contamination(s$twins, breaks = c(1, 2, 3)))
  expect_gt(as.numeric(fit$params$line_pairs)^2, .Machine$integer.max)
  expect_true(all(is.finite(fit$phi$df)) && all(is.finite(fit$phi$phi)))
  expect_equal(fit$phi[region == "all", phi], fit$phi[region == "(all)", phi])
  expect_equal(fit$phi[region == "all", phi], 1, tolerance = 0.3)
})

test_that("a well without pairs of a type is not assessed: its share and z-score are NA", {
  W <- plate_layout()
  s1 <- sim_plate_twins(W, plate_rates(W, seed = 11), seed = 5)
  br <- c(1, 2, 3, 5)
  id <- function(r, c) W$cell_id[W$row == r & W$column == c]
  # well (6, 6) with every well within 4 excluded: line mates only in the floor bin (5+ apart), no diagonal or
  # ring-2 neighbours
  tgt <- id(6, 6)
  near <- W$cell_id[abs(W$row - 6) <= 4 & abs(W$column - 6) <= 4 & W$cell_id != tgt]
  f1 <- fit_chip_contamination(s1$twins, region = "zone", breaks = br, exclude = near)
  w1 <- f1$wells[cell_id == tgt]
  expect_true(w1$in_fit)
  expect_equal(c(w1$mates_row, w1$mates_col), c(3L, 3L))
  expect_true(is.finite(w1$contam_hop) && is.finite(w1$contam_equal_split))
  for (v in c("contam_local", "contam_local_model", "contam_z_local", "contam_line", "contam_noindex",
              "contam_z_noindex", "contam_total")) {
    expect_true(is.na(w1[[v]]), info = v)
  }
  for (cc in c(id(1, 12), id(12, 1), id(12, 12))) {              # wells with all pair types stay assessed
    expect_false(anyNA(unlist(f1$wells[cell_id == cc, list(contam_line, contam_z_local, contam_noindex, contam_z_noindex)])))
  }
  # well (3, 9) with its whole row and column excluded: no line mates, so hop, local, line and total are NA;
  # its no-index exchange is still measured
  tgt2 <- id(3, 9)
  line2 <- W$cell_id[(W$row == 3 | W$column == 9) & W$cell_id != tgt2]
  f2 <- fit_chip_contamination(s1$twins, region = "zone", breaks = br, exclude = line2)
  w2 <- f2$wells[cell_id == tgt2]
  expect_equal(c(w2$mates_row, w2$mates_col), c(0L, 0L))
  for (v in c("contam_hop", "contam_local", "contam_local_model", "contam_z_local", "contam_line", "contam_total")) {
    expect_true(is.na(w2[[v]]), info = v)
  }
  expect_true(is.finite(w2$contam_noindex) && is.finite(w2$contam_z_noindex))
  # add_contamination passes the NA on (read as "not assessed" downstream)
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = matrix(0, 2, 1, dimnames = list(NULL, tgt))))
  out <- add_contamination(sce, f1)
  expect_true(is.na(out$contam_z_local) && is.na(out$contam_z_noindex))
  expect_equal(out$contam_mates, 6L)
})

test_that("a chance-only plate gives line shares near 0", {
  W <- plate_layout()
  R0 <- plate_rates(W, hop_row = c(A = 0, flood = 0, B = 0), hop_col = 0, k_flood_row = 0, k_A_col = 0, diag = 0)
  s0 <- sim_plate_twins(W, R0, seed = 1)
  f0 <- fit_chip_contamination(s0$twins, region = "zone", breaks = c(1, 2, 3, 5))
  w <- f0$wells
  expect_true(f0$converged)
  expect_lt(stats::median(w$contam_line), 0.002)              # planted plates: about 0.05
  expect_lt(max(w$contam_line), 0.01)
  expect_lt(abs(stats::median(w$contam_noindex)), 5e-4)
  expect_lte(sum(w$contam_z_local > 3), 2)
  cs <- f0$class_summary
  expect_equal(cs[cls == "row" & dbin == "all", enrichment], 1, tolerance = 0.1)
  expect_equal(cs[cls == "col" & dbin == "all", enrichment], 1, tolerance = 0.1)
})

test_that("add_contamination joins the shares by cell ID; absent cells get NA", {
  W <- plate_layout()
  s1 <- sim_plate_twins(W, plate_rates(W, seed = 11), seed = 5)
  tw <- s1$twins
  tw$wells$control[2] <- TRUE
  fit <- fit_chip_contamination(tw, region = "zone", breaks = c(1, 2, 3, 5))
  ids <- c(W$cell_id[c(40, 2, 7)], "not-on-chip")
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = matrix(0, 3, 4, dimnames = list(NULL, ids))))
  out <- add_contamination(sce, fit)
  w <- fit$wells[match(ids, fit$wells$cell_id)]
  expect_equal(out$chip_row, c(W$row[c(40, 2, 7)], NA))
  expect_equal(out$chip_column, c(W$column[c(40, 2, 7)], NA))
  expect_equal(out$contam_line, w$contam_line)
  expect_equal(out$contam_hop[c(1, 3)], w$contam_hop[c(1, 3)])
  expect_true(is.na(out$contam_line[2]) && is.na(out$contam_line[4]))   # control well, absent cell
  expect_equal(out$contam_n[1:3], w$n[1:3])
  expect_equal(out$contam_mates[1], w$mates_row[1] + w$mates_col[1])
  expect_equal(out$contam_scale[c(1, 4)], c("foreign", NA))
  for (v in c("contam_local", "contam_noindex", "contam_total", "contam_z_local", "contam_z_noindex")) {
    expect_equal(out[[v]], w[[v]])
  }
  md <- S4Vectors::metadata(out)$contamination
  expect_equal(md$kernel, fit$kernel); expect_true(md$converged)
  expect_error(add_contamination(sce, list(a = 1)), "fit_chip_contamination")
})
