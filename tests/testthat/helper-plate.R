# Synthetic chip plates for the contamination tests (R/chipContamination.R). No real data.
#
# Planted rates are matrices R[recipient, donor]: read pairs of the donor's library that end up in the recipient's
# reads, per donor read pair sequenced (index hopping along shared rows and columns, a distance kernel of local
# exchange on lines, exchange between diagonal neighbours). Ported from the test modes of p4_twins.R (L160-201) and
# p6_plate_qc.R (L12-76).
#  - plate_layout(): a grid with two experiments (top and bottom halves) and three zones (A, flood, B);
#  - plate_rates(): the planted rates;
#  - sim_plate_files(): molecules per well, written as bedpe files (end-to-end through count_twins);
#  - sim_plate_twins(): Poisson twin counts per pair of wells (pair-table level), as a songbird_twins object.

plate_layout <- function(nr = 12L, nc = 12L) {
  W <- data.table::CJ(row = seq_len(nr), column = seq_len(nc))
  W[, experiment := ifelse(row <= nr / 2, "A", "B")]
  W[, zone := data.table::fcase(row <= nr / 2, "A", row <= nr * 3 / 4, "flood", default = "B")]
  W[, cell_id := sprintf("SYN-%s-R%02d-C%02d", experiment, row, column)]
  W[]
}

# hopping: per recipient, row rate by zone and one column rate, each x U(1 - jitter, 1 + jitter) per well;
# kernel: rate(d) = k1 * 0.5^(d - 1) for d = 1..kmax on same-row pairs inside the flood zone (k_flood_row) and on
# same-column pairs inside zone A (k_A_col); diagonal exchange between diagonal neighbours inside diag_block.
plate_rates <- function(W, hop_row = c(A = 2e-3, flood = 4e-3, B = 4e-3), hop_col = 1e-3, jitter = 0.3,
                        k_flood_row = 4e-3, k_A_col = 2e-3, kmax = 4L, diag = 3e-3,
                        diag_block = list(rows = 2:4, cols = 2:6), seed = 1) {
  NW <- nrow(W)
  u <- withr::with_seed(seed, matrix(stats::runif(2 * NW, 1 - jitter, 1 + jitter), NW, 2))
  hr <- unname(hop_row[W$zone]) * u[, 1]; hc <- hop_col * u[, 2]
  same_r <- outer(W$row, W$row, "=="); same_c <- outer(W$column, W$column, "==")
  dr <- abs(outer(W$row, W$row, "-")); dc <- abs(outer(W$column, W$column, "-"))
  same_z <- outer(W$zone, W$zone, "==")
  zone_i <- matrix(W$zone, NW, NW)
  hop <- same_r * hr + same_c * hc
  diag(hop) <- 0
  loc <- matrix(0, NW, NW)
  fr <- same_r & same_z & zone_i == "flood" & dc >= 1 & dc <= kmax
  loc[fr] <- k_flood_row * 0.5^(dc[fr] - 1)
  ac <- same_c & same_z & zone_i == "A" & dr >= 1 & dr <= kmax
  loc[ac] <- k_A_col * 0.5^(dr[ac] - 1)
  inb <- W$row %in% diag_block$rows & W$column %in% diag_block$cols
  dg <- matrix(0, NW, NW)
  dg[outer(inb, inb, "&") & dr == 1 & dc == 1] <- diag
  list(hop = hop, local = loc, diag = dg)
}

# truth per well: expected foreign reads received / the well's fragments n
plate_truth <- function(W, R, n, M) {
  data.table::data.table(cell_id = W$cell_id,
                         t_hop = as.vector(R$hop %*% M) / n,
                         t_local = as.vector(R$local %*% M) / n,
                         t_diag = as.vector(R$diag %*% M) / n)
}

# bedpe lines (bedtools bamtobed -bedpe -mate1) for molecules (chr, s, len, o = read-1 strand), 50 bp reads
write_plate_bedpe <- function(u, file) {
  plus <- u$o == "+"
  e <- u$s + u$len
  dt <- data.table::data.table(
    c1 = u$chr, s1 = ifelse(plus, u$s, e - 50L), e1 = ifelse(plus, u$s + 50L, e),
    c2 = u$chr, s2 = ifelse(plus, e - 50L, u$s), e2 = ifelse(plus, e, u$s + 50L),
    name = paste0("r", seq_len(nrow(u))), score = 60L, st1 = u$o, st2 = ifelse(plus, "-", "+"))
  data.table::fwrite(dt, file, sep = "\t", col.names = FALSE)
  invisible(file)
}

# End-to-end synthetic chip: each well has a library of L molecules on chr1, chr2 and chrX (starts from a lumpy
# density over G positions per chromosome; lengths from its experiment's set: broad in A, narrow in B, so B pairs
# have more chance twins) and sequences M read pairs from it with replacement; foreign reads are drawn from the
# donors' libraries at the planted rates. Each well's unique molecules are written as one bedpe file in `dir`.
sim_plate_files <- function(W, R, dir, G = 5e5, L = c(5000L, 9000L), M = c(4000L, 8000L),
                            len_sets = list(A = seq(150L, 400L, 10L), B = c(190L, 200L, 210L)), seed = 2) {
  NW <- nrow(W)
  withr::with_seed(seed, {
    tiles <- G / 10
    dens <- stats::rgamma(tiles, 0.5)
    Lw <- sample(L[1]:L[2], NW, TRUE); Mw <- sample(M[1]:M[2], NW, TRUE)
    lib <- lapply(seq_len(NW), function(i) data.table::data.table(
      chr = sample(c("chr1", "chr2", "chrX"), Lw[i], TRUE),
      s = as.integer((sample.int(tiles, Lw[i], TRUE, prob = dens) - 1L) * 10L + sample(0:9, Lw[i], TRUE)),
      len = sample(len_sets[[W$experiment[i]]], Lw[i], TRUE),
      o = sample(c("+", "-"), Lw[i], TRUE)))
    own <- lapply(seq_len(NW), function(i) sample.int(Lw[i], Mw[i], TRUE))
    Rt <- R$hop + R$local + R$diag
    files <- file.path(dir, paste0(W$cell_id, ".bam.bedpe"))
    n <- numeric(NW)
    for (i in seq_len(NW)) {
      parts <- list(lib[[i]][own[[i]]])
      for (j in which(Rt[i, ] > 0)) {
        h <- stats::rpois(1, Rt[i, j] * Mw[j])
        if (h > 0) parts[[length(parts) + 1]] <- lib[[j]][sample.int(Lw[j], h, TRUE)]
      }
      u <- unique(data.table::rbindlist(parts))
      n[i] <- nrow(u)
      write_plate_bedpe(u, files[i])
    }
    s <- vapply(seq_len(NW), function(i) length(unique(own[[i]])) / Lw[i], 0)
  })
  wells <- data.table::copy(W)[, `:=`(bedpe = files, M = as.numeric(Mw), s = s, n = n)]
  list(wells = wells, truth = plate_truth(W, R, n, Mw))
}

# Pair-table-level synthetic chip: twins T_ab ~ Poisson(R[a, b] M_b s_b + R[b, a] M_a s_a + kappa_ep n_a n_b), with
# kappa per experiment pair (names "A|A", "A|B", "B|B"). n, M and s are drawn independently, or, with
# n_per_exposure, n = n_per_exposure * M s (equal reads per unique fragment in every well). disp (named by zone,
# e.g. c(B = 3)) makes the pairs inside a zone overdispersed: T = d * Poisson(mu / d), mean mu, variance d * mu
# (quasi-Poisson phi = d); without disp the draws are the same as before. Returns a songbird_twins object, the
# truth and the twins the planted exchange should show (seen: R M s / n).
sim_plate_twins <- function(W, R, kappa = c("A|A" = 2e-8, "A|B" = 2e-8, "B|B" = 1.5e-7), n = c(4000, 9000),
                            M = c(5000, 10000), s = c(0.4, 0.7), n_per_exposure = NULL, disp = NULL, seed = 3) {
  NW <- nrow(W)
  withr::with_seed(seed, {
    nw <- round(stats::runif(NW, n[1], n[2])); Mw <- round(stats::runif(NW, M[1], M[2])); sw <- stats::runif(NW, s[1], s[2])
    if (!is.null(n_per_exposure)) nw <- round(n_per_exposure * Mw * sw)
    Rt <- R$hop + R$local + R$diag
    ep <- outer(W$experiment, W$experiment, function(x, y) paste(pmin(x, y), pmax(x, y), sep = "|"))
    mu <- Rt * matrix(Mw * sw, NW, NW, byrow = TRUE)
    mu <- mu + t(mu) + matrix(kappa[ep], NW, NW) * outer(nw, nw)
    dd <- matrix(1, NW, NW)
    for (z in names(disp)) dd[W$zone == z, W$zone == z] <- disp[[z]]
    Tm <- matrix(0, NW, NW)
    up <- upper.tri(Tm)
    Tm[up] <- stats::rpois(sum(up), mu[up] / dd[up]) * dd[up]
  })
  Tm <- Tm + t(Tm)
  dimnames(Tm) <- list(W$cell_id, W$cell_id)
  wells <- data.table::copy(W)[, `:=`(bedpe = NA_character_, control = FALSE, M = as.numeric(Mw), s = sw, n = as.numeric(nw))]
  tw <- structure(list(T = Tm, T_all = Tm, wells = wells,
                       multiplicity = data.table::data.table(wells_per_key = integer(0), keys = integer(0)),
                       params = list(cap = 6L, max_length = 2047L, n_keys = sum(nw), shared_keys = NA, wells = NW, minutes = 0)),
                  class = "songbird_twins")
  seen <- data.table::data.table(cell_id = W$cell_id, seen_line = as.vector((R$hop + R$local) %*% (Mw * sw)) / nw)
  list(twins = tw, truth = plate_truth(W, R, nw, Mw), seen = seen)
}
