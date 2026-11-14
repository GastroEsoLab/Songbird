# chip_table and plot_chip_qc (module 7) on synthetic objects with DLP-style "-R##-C##" cell IDs. No real data.

# songbird-like object with QC columns for the wells rows x cols
chip_sce <- function(prefix, rows, cols, seed) {
  pos <- expand.grid(row = rows, column = cols)
  n <- nrow(pos)
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = matrix(0, 2, n)))
  colnames(sce) <- sprintf("%s-SYN-R%02d-C%02d", prefix, pos$row, pos$column)
  withr::with_seed(seed, {
    sce$contam_hop <- stats::runif(n, 0.002, 0.02)
    sce$contam_local <- c(-0.001, 1, stats::runif(n - 2, 0, 0.03))   # a negative share and one above the limit
    sce$contam_line <- sce$contam_hop + pmax(sce$contam_local, 0)
    sce$contam_noindex <- c(NA, stats::runif(n - 1, 0, 0.004))
    sce$contam_total <- sce$contam_line + ifelse(is.na(sce$contam_noindex), 0, sce$contam_noindex)
    sce$contam_n <- round(stats::runif(n, 1e5, 2e6))
    sce$s_phase <- sample(c(TRUE, FALSE, NA), n, replace = TRUE)
    sce$qc_class <- sample(c("pass", "warn", "fail", NA), n, replace = TRUE)
    sce$wc_K <- c(Inf, stats::runif(n - 1, 1.8, 4.5))
    sce$flat_share <- stats::runif(n)
    sce$overlap_fragments <- round(stats::runif(n, 5e4, 2e6))
    sce$km_label <- factor(sample(c("G1", "S", "G2"), n, replace = TRUE))
  })
  sce
}

# number of pages in a PDF written by grDevices::pdf
pdf_pages <- function(f) {
  b <- readBin(f, "raw", file.size(f))
  length(grepRaw("/Type /Page[^s]", b, all = TRUE))
}

# a minimal contamination fit with the column names of fit_chip_contamination: adjacent pairs (plus a diagonal
# and a far pair, which are not drawn) with exchange_share, and a kernel with kernel / dbin / d_lo
fake_fit <- function(tab) {
  w <- tab[, c("chip_row", "chip_column")]
  right <- merge(w, transform(w, chip_column = chip_column - 1L), by = c("chip_row", "chip_column"))
  down <- merge(w, transform(w, chip_row = chip_row - 1L), by = c("chip_row", "chip_column"))
  pr <- rbind(data.frame(row_a = right$chip_row, column_a = right$chip_column, row_b = right$chip_row,
                         column_b = right$chip_column + 1L),
              data.frame(row_a = down$chip_row, column_a = down$chip_column, row_b = down$chip_row + 1L,
                         column_b = down$chip_column),
              data.frame(row_a = 3L, column_a = 3L, row_b = c(4L, 3L), column_b = c(4L, 6L)))
  pr$exchange_share <- withr::with_seed(5, stats::runif(nrow(pr), 0.001, 0.02))
  pr$exchange_share[1:4] <- c(0, 1e-5, 0.5, -0.003)                  # below the limit, below, above, negative
  pr$excess <- 100 * pr$exchange_share                               # counts: not used while exchange_share exists
  pr$kind <- "cell"
  kern <- expand.grid(dbin = c("1", "2", "3-4", "5-9", "10-19"), cls = c("row", "col"), region = c("A", "B"),
                      stringsAsFactors = FALSE)
  kern$d_lo <- c(1, 2, 3, 5, 10)[match(kern$dbin, c("1", "2", "3-4", "5-9", "10-19"))]
  kern$kernel <- 1e-4 * 0.5^(seq_len(nrow(kern)) %% 5)
  kern$kernel[kern$region == "B" & kern$cls == "col"] <- 0
  list(pairs_near = pr, kernel = kern)
}

# a real fit of module 1 on a synthetic 12 x 12 plate (helper-plate.R), and its wells as a chip table
real_fit <- function() {
  W <- plate_layout(12L, 12L)
  fit <- fit_chip_contamination(sim_plate_twins(W, plate_rates(W))$twins, region = "zone", breaks = c(1, 2, 3, 5))
  tab <- data.frame(experiment = W$experiment, cell_id = W$cell_id, chip_row = W$row, chip_column = W$column,
                    stringsAsFactors = FALSE)
  tab$contam_line <- fit$wells$contam_line[match(tab$cell_id, fit$wells$cell_id)]
  list(fit = fit, tab = tab)
}

test_that("chip_table joins objects with positions from the cell IDs", {
  a <- chip_sce("A", 3:6, 3:7, 1)
  b <- chip_sce("B", 7:9, 3:7, 2)
  b$flat_share <- NULL
  SummarizedExperiment::colData(a)$lst <- as.list(seq_len(ncol(a)))   # a list column: dropped
  tab <- chip_table(list(expA = a, expB = b))
  expect_s3_class(tab, "data.frame")
  expect_equal(nrow(tab), ncol(a) + ncol(b))
  expect_equal(names(tab)[1:4], c("experiment", "cell_id", "chip_row", "chip_column"))
  expect_equal(tab$experiment, rep(c("expA", "expB"), c(ncol(a), ncol(b))))
  expect_equal(tab$cell_id, c(colnames(a), colnames(b)))
  pos <- well_position(tab$cell_id)
  expect_equal(tab$chip_row, pos$row)
  expect_equal(tab$chip_column, pos$column)
  expect_false("lst" %in% names(tab))
  expect_true(all(c("contam_line", "s_phase", "qc_class", "wc_K", "overlap_fragments") %in% names(tab)))
  expect_type(tab$km_label, "character")
  expect_true(all(is.na(tab$flat_share[tab$experiment == "expB"])))
  expect_false(anyNA(tab$flat_share[tab$experiment == "expA"]))

  # one object; given labels
  expect_true(all(is.na(chip_table(a)$experiment)))
  expect_equal(unique(chip_table(a, experiment = "X")$experiment), "X")
  expect_equal(unique(chip_table(list(a, b), experiment = c("p", "q"))$experiment), c("p", "q"))
  expect_error(chip_table(list(a, b), experiment = c("p", "q", "r")), "one per object")
  expect_error(chip_table(list(a, a)), "more than once")
  expect_error(chip_table(data.frame(x = 1)), "songbird object")
})

test_that("chip_table prefers colData chip_row / chip_column", {
  a <- chip_sce("A", 3:4, 3:4, 1)
  a$chip_row <- c(20L, NA, NA, NA)
  a$chip_column <- c(30L, NA, NA, NA)
  tab <- chip_table(a)
  expect_equal(tab$chip_row, c(20L, 4L, 3L, 4L))
  expect_equal(tab$chip_column, c(30L, 3L, 4L, 4L))
})

test_that("plot_chip_qc writes one page per value", {
  tab <- chip_table(list(expA = chip_sce("A", 3:6, 3:7, 1), expB = chip_sce("B", 7:9, 3:7, 2)))
  dir <- withr::local_tempdir()
  devs <- grDevices::dev.list()

  f1 <- file.path(dir, "default.pdf")
  expect_identical(plot_chip_qc(tab, f1), f1)
  expect_gt(file.size(f1), 5000)
  expect_equal(pdf_pages(f1), 10)                                    # all default values are present
  expect_identical(grDevices::dev.list(), devs)                      # device closed

  f2 <- file.path(dir, "mixed.pdf")
  plot_chip_qc(tab, f2, values = c("contam_local", "s_phase", "qc_class", "km_label", "overlap_fragments"),
               crop = FALSE, limits = list(contam_local = c(1e-3, 0.1), overlap_fragments = c(0, 1e6)))
  expect_gt(file.size(f2), 5000)
  expect_equal(pdf_pages(f2), 5)

  # a songbird object list directly; a table with row / column only; a missing value is skipped with a warning
  f3 <- file.path(dir, "list.pdf")
  plot_chip_qc(list(expA = chip_sce("A", 3:6, 3:7, 1)), f3, values = "contam_line")
  expect_equal(pdf_pages(f3), 1)
  f4 <- file.path(dir, "rowcol.pdf")
  rc <- data.frame(row = c(1L, 1L, 2L), column = c(1L, 2L, 1L), value = c(0.1, 0.5, NA))
  plot_chip_qc(rc, f4, values = "value")
  expect_equal(pdf_pages(f4), 1)
  expect_warning(plot_chip_qc(tab, file.path(dir, "w.pdf"), values = c("nope", "wc_K")), "not in x")
  expect_error(suppressWarnings(plot_chip_qc(tab, file.path(dir, "e.pdf"), values = "nope")), "nothing to plot")
  expect_identical(grDevices::dev.list(), devs)
})

test_that("shares are drawn on a log scale, squished into the limits", {
  tab <- chip_table(list(expA = chip_sce("A", 3:6, 3:7, 1)))
  win <- list(rows = c(2L, 7L), cols = c(2L, 8L), nr = 72L, nc = 72L)
  p <- chip_map_page(tab, "contam_local", win, NULL, NULL, NULL)
  fill <- p$layers[[2]]$data$fill
  expect_equal(fill[1], log10(0.05))                                 # negative share: lower limit (0.05%)
  expect_equal(fill[2], log10(20))                                   # 100%: upper limit (20%)
  expect_equal(fill[3:20], log10(pmin(pmax(100 * tab$contam_local[3:20], 0.05), 20)))
  p <- chip_map_page(tab, "contam_noindex", win, NULL, NULL, NULL)
  expect_true(is.na(p$layers[[2]]$data$fill[1]))                     # NA stays NA (grey)
  p <- chip_map_page(tab, "wc_K", win, NULL, NULL, NULL)
  expect_equal(p$layers[[2]]$data$fill[1], max(tab$wc_K[is.finite(tab$wc_K)]))   # Inf: top of the data range
  p <- chip_map_page(tab, "qc_class", win, NULL, NULL, NULL)
  expect_equal(levels(p$layers[[2]]$data$fill), c("pass", "warn", "fail"))

  expect_equal(chip_squish(c(-1, 0.5, 2, NA, Inf), c(0, 1)), c(0, 0.5, 1, NA, 1))
  b <- chip_log_breaks(c(0.05, 20))
  expect_true(all(b >= 0.05 & b <= 20) && length(b) >= 2 && length(b) <= 9)
  expect_true(chip_is_share("contam_line"))
  expect_false(any(chip_is_share(c("contam_n", "contam_z_local", "contam_mates", "qc_contam_copies"))))
})

test_that("experiment boxes are the bounding boxes, labelled outside when there is room", {
  tab <- chip_table(list(expA = chip_sce("A", 3:6, 3:7, 1), expB = chip_sce("B", 7:9, 3:7, 2)))
  win <- list(rows = c(2L, 10L), cols = c(2L, 8L), nr = 72L, nc = 72L)
  bl <- chip_blocks(tab, "experiment", win)
  expect_equal(bl$label, c("expA", "expB"))
  expect_equal(bl$ymin, c(2.5, 6.5)); expect_equal(bl$ymax, c(6.5, 9.5))
  expect_equal(bl$xmin, c(2.5, 2.5)); expect_equal(bl$xmax, c(7.5, 7.5))
  expect_equal(bl$vj, c(0, 1))                                       # A above its box, B below (row 6 taken)
  expect_null(chip_blocks(tab, "no_such_column", win))
})

test_that("plot_chip_qc adds the neighbour-pair and kernel pages of a fit", {
  tab <- chip_table(list(expA = chip_sce("A", 3:6, 3:7, 1), expB = chip_sce("B", 7:9, 3:7, 2)))
  fit <- fake_fit(tab)
  dir <- withr::local_tempdir()
  f <- file.path(dir, "fit.pdf")
  plot_chip_qc(tab, f, values = c("contam_line", "qc_class"), fit = fit)
  expect_gt(file.size(f), 5000)
  expect_equal(pdf_pages(f), 4)

  # only orthogonal neighbours are drawn, below-limit values in the well colour, high values squished
  win <- list(rows = c(2L, 10L), cols = c(2L, 8L), nr = 72L, nc = 72L)
  p <- expect_no_warning(chip_pair_page(fit$pairs_near, tab, win, NULL, NULL, NULL))   # negative share: no NaN warning
  q <- p$layers[[3]]$data
  expect_equal(nrow(q), nrow(fit$pairs_near) - 2)
  expect_true(all(abs(q$r1 - q$r2) + abs(q$c1 - q$c2) == 1))
  expect_equal(sort(q$value), sort(fit$pairs_near$exchange_share[1:(nrow(q))]))   # the share, not excess
  expect_equal(sum(is.na(q$v)), 3)                                   # 0, 1e-5 and -0.3% are below 0.05%
  expect_equal(max(q$v, na.rm = TRUE), log10(10))                    # 50% squished to 10%
  expect_equal(p$scales$get_scales("colour")$name, "% per neighbour")

  # kernel: column kernel, bins in d_lo order, zeros left out
  k <- chip_kernel_page(fit$kernel[rev(seq_len(nrow(fit$kernel))), ])
  expect_equal(nrow(k$data), sum(fit$kernel$kernel > 0))
  expect_equal(levels(k$data$dbin), c("1", "2", "3-4", "5-9", "10-19"))
  kn <- data.frame(dbin = c("near", "mid", "far"), d_lo = 1:3, kernel = c(3e-4, 2e-4, 1e-4))
  expect_equal(levels(chip_kernel_page(kn)$data$dbin), c("near", "mid", "far"))   # d_lo, not the label
  expect_equal(levels(chip_kernel_page(kn[, c("dbin", "kernel")])$data$dbin), c("far", "mid", "near"))

  # missing pieces: skipped with a message; a kernel without positive values gives a placeholder page
  f2 <- file.path(dir, "kernel_only.pdf")
  expect_message(plot_chip_qc(tab, f2, values = "contam_line", fit = list(kernel = fit$kernel)), "no pairs_near")
  expect_equal(pdf_pages(f2), 2)
  bad <- list(pairs_near = data.frame(a = 1, b = 2, excess = 0.1), kernel = transform(fit$kernel, kernel = 0))
  f3 <- file.path(dir, "bad.pdf")
  expect_message(plot_chip_qc(tab, f3, values = "contam_line", fit = bad), "no well positions")
  expect_equal(pdf_pages(f3), 2)
  f4 <- file.path(dir, "fit_only.pdf")
  plot_chip_qc(tab[, c("experiment", "cell_id", "chip_row", "chip_column")], f4,
               fit = list(pairs_near = fit$pairs_near, kernel = data.frame(dbin = "1", k_new = 1e-4)))
  expect_equal(pdf_pages(f4), 2)
  novalue <- fit$pairs_near[, c("row_a", "column_a", "row_b", "column_b")]
  expect_message(expect_null(chip_pair_page(novalue, tab, win, NULL, NULL, NULL)), "no value column")
})

test_that("excess twin counts are drawn as counts only without a share column", {
  tab <- chip_table(list(expA = chip_sce("A", 3:6, 3:7, 1), expB = chip_sce("B", 7:9, 3:7, 2)))
  pr <- fake_fit(tab)$pairs_near
  pr$exchange_share <- NULL
  pr$excess <- withr::with_seed(6, stats::runif(nrow(pr), -3, 0.5))   # small counts, negatives included
  pr$excess[1:3] <- c(0.5, 4, 40)
  win <- list(rows = c(2L, 10L), cols = c(2L, 8L), nr = 72L, nc = 72L)
  p <- expect_no_warning(chip_pair_page(pr, tab, win, NULL, NULL, NULL))
  q <- p$layers[[3]]$data
  expect_equal(sort(q$value), sort(pr$excess[seq_len(nrow(q))]))
  expect_equal(sum(!is.na(q$v)), 2)                                  # 4 and 40 twins; below 1 twin in grey
  expect_equal(max(q$v, na.rm = TRUE), log10(40))                    # default limits 1 to the maximum
  expect_equal(p$scales$get_scales("colour")$name, "excess twins")
  expect_match(p$labels$title, "Excess twins")
  # a rate column is a share even when all its values are above 1 (decided by name, not size)
  pr$rate <- 2
  p <- chip_pair_page(pr, tab, win, NULL, NULL, NULL)
  expect_equal(p$scales$get_scales("colour")$name, "% per neighbour")
  expect_equal(unique(p$layers[[3]]$data$v), log10(10))
})

test_that("plot_chip_qc draws all pages of a real fit_chip_contamination fit", {
  rf <- real_fit()
  fit <- rf$fit; tab <- rf$tab
  pn <- as.data.frame(fit$pairs_near)
  orth <- pn[abs(pn$row_a - pn$row_b) + abs(pn$column_a - pn$column_b) == 1, ]
  expect_true(all(c("excess", "exchange_share") %in% names(pn)))
  expect_true(any(orth$exchange_share < 0))                          # negative shares, as on real chips
  kern <- as.data.frame(fit$kernel)
  expect_true(any(kern$kernel > 0))

  dir <- withr::local_tempdir()
  devs <- grDevices::dev.list()
  f <- file.path(dir, "real_fit.pdf")
  expect_no_warning(expect_no_message(plot_chip_qc(tab, f, values = "contam_line", fit = fit)))
  expect_equal(pdf_pages(f), 3)                                      # map + neighbour pairs + kernel
  expect_gt(file.size(f), 5000)
  expect_identical(grDevices::dev.list(), devs)

  # the pair page colours the orthogonal pairs by exchange_share
  win <- list(rows = c(1L, 12L), cols = c(1L, 12L), nr = 72L, nc = 72L)
  p <- chip_pair_page(fit$pairs_near, chip_positions(tab), win, NULL, NULL, NULL)
  q <- p$layers[[3]]$data
  expect_equal(nrow(q), nrow(orth))
  m <- match(paste(q$r1, q$c1, q$r2, q$c2), paste(orth$row_a, orth$column_a, orth$row_b, orth$column_b))
  expect_false(anyNA(m))
  expect_equal(q$value, orth$exchange_share[m])
  ok <- orth$exchange_share[m] >= 5e-4
  expect_equal(q$v[ok], log10(pmin(100 * orth$exchange_share[m][ok], 10)))
  expect_true(all(is.na(q$v[!ok])))

  # the kernel page shows the rows with kernel > 0, bins in d_lo order
  k <- chip_kernel_page(fit$kernel)
  pos <- kern[kern$kernel > 0, ]
  expect_equal(nrow(k$data), nrow(pos))
  expect_equal(sort(k$data$kappa), sort(pos$kernel))
  expect_equal(levels(k$data$dbin), unique(pos$dbin[order(pos$d_lo)]))
})

test_that("limits are checked: two finite numbers, lower first, lower > 0 on log scales", {
  tab <- chip_table(list(expA = chip_sce("A", 3:6, 3:7, 1)))
  fit <- fake_fit(tab)
  dir <- withr::local_tempdir()
  devs <- grDevices::dev.list()
  f <- file.path(dir, "lim.pdf")
  expect_error(plot_chip_qc(tab, f, values = "contam_line", limits = list(contam_line = c(0, 0.1))), "log scale")
  expect_error(plot_chip_qc(tab, f, values = c("contam_line", "overlap_fragments"), limits = c(0, 2e6)), "log scale")
  expect_error(plot_chip_qc(tab, f, values = "wc_K", limits = list(wc_K = c(5, 1))), "lower one first")
  expect_error(plot_chip_qc(tab, f, values = "wc_K", limits = list(wc_K = c(NA, 1))), "two finite numbers")
  expect_error(plot_chip_qc(tab, f, values = "wc_K", limits = list(wc_K = 1)), "two finite numbers")
  expect_error(plot_chip_qc(tab, f, values = "wc_K", fit = fit, limits = list(pairs = c(-1, 0.1))), "log scale")
  expect_error(plot_chip_qc(tab, f, values = "wc_K", limits = "x"), "numeric pair")
  expect_false(file.exists(f))                                       # stopped before the PDF was opened
  expect_identical(grDevices::dev.list(), devs)
  expect_error(chip_log_breaks(c(0, 1)), "positive")

  # a lower limit of 0 is fine on a linear page; a single pair does not set the neighbour-pair page
  plot_chip_qc(tab, f, values = "overlap_fragments", limits = c(0, 2e6), fit = fit)
  expect_equal(pdf_pages(f), 3)
  win <- list(rows = c(2L, 7L), cols = c(2L, 8L), nr = 72L, nc = 72L)
  p <- chip_pair_page(fit$pairs_near, tab, win, NULL, list(pairs = c(1e-3, 0.05)), NULL)
  expect_equal(p$scales$get_scales("colour")$limits, log10(c(0.1, 5)))
  p <- chip_map_page(tab, "contam_local", win, NULL, list(contam_local = c(1e-3, 0.05)), NULL)
  expect_equal(range(p$layers[[2]]$data$fill, na.rm = TRUE), log10(c(0.1, 5)))   # -0.1% and 100% squished
})
