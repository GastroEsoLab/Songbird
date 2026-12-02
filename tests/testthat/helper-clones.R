# Synthetic objects for consensus_clones(), identify_subclones() and cell_cycle_label() (1.19.0). Bins of 500 kb on chromosomes
# 1-6 of hg38 (real lengths and centromeres from the package's arm table), so that arms, 3-Mb windows and the 15-Mb extent
# rule work as on real data. Synthetic data only.

# the bins: chr, start, end (500 kb), arm ("1p", "1q", ...)
clone_bins <- function(chrs = as.character(1:6), bin = 5e5) {
  tab <- utils::read.delim(system.file("extdata", "arms_hg38.tsv", package = "Songbird"), comment.char = "#",
                           colClasses = c(chr = "character"))
  do.call(rbind, lapply(chrs, function(ch) {
    len <- tab$chr_end[tab$chr == ch]; st <- seq(1, len, by = bin); en <- pmin(st + bin - 1, len)
    cen <- (tab$cen_start[tab$chr == ch] + tab$cen_end[tab$chr == ch]) / 2
    data.frame(chr = ch, start = st, end = en, arm = paste0(ch, ifelse((st + en) / 2 < cen, "p", "q")), stringsAsFactors = FALSE)
  }))
}

# copy profile of a clone: base copy everywhere, whole arms set by `arms` (e.g. c("1q" = 3, "4p" = 1)), regions set by
# `regions` (list of list(chr, start, end, copy))
clone_profile <- function(bins, base = 2, arms = NULL, regions = NULL) {
  p <- rep(base, nrow(bins))
  for (a in names(arms)) p[bins$arm == a] <- arms[[a]]
  for (r in regions) p[bins$chr == r$chr & bins$end >= r$start & bins$start <= r$end] <- r$copy
  p
}

# n cells of one profile. x = continuous copies (profile x mult + noise); segmented = x * rpcn; copy = round(x).
#  mult 2 = G2 / doubled cells; s_wave > 0 adds replication-like waves (period 20 Mb) of that amplitude (S-phase cells);
#  garble > 0 adds a random offset of that SD to every arm (garbled profiles that fit no clone); called = FALSE gives cells without
#  a call (copy NA, copy_anchor "none").
clone_cells <- function(bins, profile, n, name, seed = 1, sd = 0.15, rpcn = 50, mult = 1, s_phase = FALSE, low_depth = FALSE,
                        s_wave = 0, garble = 0, called = TRUE, A_status = "ok") {
  withr::with_seed(seed, {
    nb <- nrow(bins); pos <- (bins$start + bins$end) / 2
    X <- vapply(seq_len(n), function(j) {
      x <- profile * mult + stats::rnorm(nb, sd = sd)
      if (s_wave > 0) x <- x + s_wave * sin(2 * pi * pos / 2e7 + stats::runif(1, 0, 2 * pi))
      if (garble > 0) { blk <- bins$arm; off <- stats::rnorm(length(unique(blk)), sd = garble); x <- x + off[match(blk, unique(blk))] }
      pmax(x, 0.05)
    }, numeric(nb))
  })
  cp <- round(X); if (!called) cp[] <- NA
  list(copy = cp, segmented = X * rpcn,
       cd = data.frame(truth = rep(name, n), copy_anchor = if (called) "excess" else "none", scale_rpcn = if (called) rpcn else NA_real_,
                       qc_low_depth = if (called) low_depth else NA, s_phase = s_phase, A_status = if (called) A_status else NA_character_,
                       corr.ploidy = if (called) colMeans(cp) else NA_real_, ploidy_source = if (called) "excess" else "no_estimate",
                       stringsAsFactors = FALSE))
}

# the object: groups = list of clone_cells() results; sample = optional sample name per group (colData sample)
clone_sce <- function(bins, groups, sample = NULL) {
  cp <- do.call(cbind, lapply(groups, `[[`, "copy")); sg <- do.call(cbind, lapply(groups, `[[`, "segmented"))
  cd <- do.call(rbind, lapply(groups, `[[`, "cd"))
  if (!is.null(sample)) cd$sample <- rep(sample, vapply(groups, function(g) ncol(g$copy), 0L))
  colnames(cp) <- colnames(sg) <- rownames(cd) <- paste0("cell", seq_len(ncol(cp)))
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(copy = cp, segmented = sg), colData = S4Vectors::DataFrame(cd))
  SummarizedExperiment::rowData(sce) <- S4Vectors::DataFrame(chr = bins$chr, start = bins$start, end = bins$end,
                                                             overlap_bin_set = TRUE, arm_excluded = FALSE)
  S4Vectors::metadata(sce)$songbird <- list(genome = "hg38")
  sce
}

# a standard sample: normal cells, a tumour clone with four arm events, a subclone with two more; optional G2 tumour cells,
# S-phase tumour cells and garbled low-depth cells
clone_example <- function(n_normal = 60, n_tumour = 80, n_sub = 30, n_g2 = 0, n_s = 0, n_garbled = 0, seed = 1, bins = clone_bins()) {
  pn <- clone_profile(bins)
  pt <- clone_profile(bins, arms = c("1q" = 3, "2p" = 1, "3q" = 3, "5p" = 4))
  ps <- clone_profile(bins, arms = c("1q" = 3, "2p" = 1, "3q" = 3, "5p" = 4, "4q" = 3, "6p" = 1))
  g <- list()
  if (n_normal) g$normal <- clone_cells(bins, pn, n_normal, "normal", seed = seed)
  if (n_tumour) g$tumour <- clone_cells(bins, pt, n_tumour, "tumour", seed = seed + 1)
  if (n_sub) g$sub <- clone_cells(bins, ps, n_sub, "sub", seed = seed + 2)
  if (n_g2) g$g2 <- clone_cells(bins, pt, n_g2, "tumour_G2", seed = seed + 3, mult = 2)
  if (n_s) g$s <- clone_cells(bins, pt, n_s, "tumour_S", seed = seed + 4, mult = 1.5, s_phase = TRUE, s_wave = 0.4)
  if (n_garbled) g$garbled <- clone_cells(bins, pn, n_garbled, "garbled", seed = seed + 5, garble = 1, low_depth = TRUE)
  list(sce = clone_sce(bins, unname(g)), bins = bins, profiles = list(normal = pn, tumour = pt, sub = ps))
}

# adjusted Rand index of two labelings (NA left out)
clone_ari <- function(a, b) {
  ok <- !is.na(a) & !is.na(b); a <- a[ok]; b <- b[ok]; t <- table(a, b); n <- sum(t); s <- function(x) sum(choose(x, 2))
  e <- s(rowSums(t)) * s(colSums(t)) / choose(n, 2); (s(t) - e) / ((s(rowSums(t)) + s(colSums(t))) / 2 - e)
}
