# The block model (1.18.0): the default estimate of the scale and the copy numbers of a cell.
#
# Expected overlaps of a segment with k own copies:
#     mu = g * E * [ 1 - (1 - A) * k / (k + f)^2 ]
#   E : expected overlaps if every pair of fragments came from two different molecules (process.batch)
#   g : calibration factor, the rate that fragments of two different cells reach against E (fit_overlap_g_pairs)
#   A : share of same-molecule pairs that overlap anyway (half-site Tn5 insertions; count_crossings). One value
#       per dispense block.
#   f : foreign DNA in the well, in copies:  f = phi_b * q_avg + P * h / (1 - h) * q_donor
#       phi_b   ambient DNA of the dispense block, in copies (the one fitted number, by profile likelihood)
#       q_avg   shape of the ambient DNA: the average depth profile of the block's deep cells
#       h       share of the well's fragments that came from other wells (index hopping; count_twins,
#               fit_chip_contamination: contam_hop)
#       q_donor shape of the hopped DNA: the average profile of the donor wells' samples
#       P       mean copy number of the cell at the candidate scale
# Why this form: every fragment comes from one of the k own copies or from the foreign pool. Two fragments of
# the same own copy cannot overlap (Tn5 cuts a molecule once per position); the chance that two fragments share
# an own copy is k / (k + f)^2. A is the part of these same-molecule pairs that overlaps anyway.
# With A = 0 and f = 0 the rate is g (k - 1) / k; with f = 0 it is the model of cell_excess_A, g (k - 1 + A) / k.
#
# The scale search (candidate scales, integer copy numbers per depth segment, depth term plus overlap term) is
# that of cell_excess_A; A, f and g are fixed, nothing is fitted per cell and there is no prior.

# colData written by overlap_adjacency_qc from the segment table of a fit (removed when the fit is replaced)
BLOCK_QC_COLUMNS <- c('adjacency_scale', 'overlap_agreement', 'adjacency_agreement', 'overlap_adjacency_share',
                      'qc_overlap_adjacency')
# colData that only a block-model fit writes
BLOCK_FIT_COLUMNS <- c('block_id', 'block_A', 'block_phi', 'block_h', 'block_pooled', 'block_deep', 'block_fragments',
                       'f_ambient', 'f_hopping', 'scale_lead', 'scale_lead_depth', 'scale_lead_overlap',
                       'overlap_misfit', 'qc_low_depth')

# Removes what only a block-model fit writes (its colData, the columns of overlap_adjacency_qc, metadata block_model
# and overlap_adjacency_qc, and the record ploidy_model "block"): called when another estimate takes over the
# calls, so that the QC checks and the plots do not read a fit that no longer made them.
block_clear <- function(sbird_sce){
  cdn <- names(SummarizedExperiment::colData(sbird_sce))
  for(v in intersect(c(BLOCK_FIT_COLUMNS, BLOCK_QC_COLUMNS), cdn)) SummarizedExperiment::colData(sbird_sce)[[v]] <- NULL
  md <- S4Vectors::metadata(sbird_sce)
  if(length(md)){
    keep <- !(names(md) %in% c('block_model', 'overlap_adjacency_qc'))
    if(identical(md$ploidy_model, 'block')) keep <- keep & names(md) != 'ploidy_model'
    S4Vectors::metadata(sbird_sce) <- md[keep]
  }
  sbird_sce
}

# rows of the fit: autosomal overlap_bin_set, without the excluded arms
block_used_rows <- function(sbird_sce){
  idx <- hmm_rows(sbird_sce)
  rd <- SummarizedExperiment::rowData(sbird_sce)
  if('arm_excluded' %in% names(rd)) idx <- idx[!(rd$arm_excluded[idx] %in% TRUE)]
  idx
}

# Depth segments of one cell as excess_segments(), plus the fragments N and the E-weighted means of the ambient
# (qa) and donor (qd) profiles over the bins of each segment
block_segments <- function(seg, chr_id, C, E, N, qa, qd, keep, min_segment_bins){
  o <- which(keep & is.finite(seg) & seg > 0 & is.finite(C) & is.finite(E) & E > 0)
  if(length(o) < 100) return(NULL)
  s <- seg[o]
  u <- cumsum(c(TRUE, diff(s) != 0 | diff(chr_id[o]) != 0))
  Eo <- E[o]; No <- N[o]; No[!is.finite(No)] <- 0
  sE <- rowsum(Eo, u)[, 1]
  out <- data.frame(n = tabulate(u), d = s[!duplicated(u)], C = rowsum(C[o], u)[, 1], E = sE, N = rowsum(No, u)[, 1],
                    qa = rowsum(Eo * qa[o], u)[, 1] / sE, qd = rowsum(Eo * qd[o], u)[, 1] / sE)
  big <- out$n >= min_segment_bins
  out <- out[big, , drop = FALSE]
  if(nrow(out) == 0 || sum(out$n) < 100) return(NULL)
  seg_of <- match(u, which(big))
  attr(out, 'bins') <- o[!is.na(seg_of)]
  attr(out, 'bin_segment') <- seg_of[!is.na(seg_of)]
  out
}

# expected overlap count per segment. par = list(mode = "cell" | "fixed", rho_b, A, phi_b, hh = h / (1 - h)).
# mode "cell": A of the segment from the block's crossings, A = k rho_b N / (g E) (pass 1);
# mode "fixed": the block constant A.
block_mu <- function(kk, P, sg, g, par){
  gE <- g * sg$E
  f <- par$phi_b * sg$qa + P * par$hh * sg$qd
  A <- if(par$mode == 'cell') kk * par$rho_b * sg$N / gE else par$A
  pmax(gE * (1 - (1 - A) * kk / (kk + f)^2), 0.5)
}
block_ovl_terms <- function(kk, P, sg, g, par, count_od, rate_sd){
  mu <- block_mu(kk, P, sg, g, par)
  V <- count_od * mu + (rate_sd * mu)^2
  (sg$C - mu)^2 / V + log(V)
}

# One candidate scale (excess_fit_scale with A and f fixed). The hopping part of f needs the mean copy number P
# of the cell: it is that of the current copy numbers, updated in each round.
block_fit_scale <- function(sg, rho, g, par, depth_sd, count_od, rate_sd){
  x <- sg$d / rho
  k <- pmax(round(x), 1)
  nb <- sg$n
  tdep <- function(kk) ((x - kk) / (kk * depth_sd))^2
  terms <- function(kk, P) tdep(kk) + block_ovl_terms(kk, P, sg, g, par, count_od, rate_sd)
  k0 <- k
  for(round_i in seq_len(5)){
    P <- sum(nb * k) / sum(nb)
    cand <- matrix(vapply(-2:2, function(dk) terms(pmax(k0 + dk, 1), P), numeric(length(k))), nrow = length(k))
    k_new <- pmax(k0 + (-2:2)[max.col(-cand, ties.method = 'first')], 1)
    if(all(k_new == k)) break
    k <- k_new
  }
  P <- sum(nb * k) / sum(nb)
  ld <- -0.5 * sum(tdep(k))
  lo <- -0.5 * sum(block_ovl_terms(k, P, sg, g, par, count_od, rate_sd))
  share <- tapply(nb, k, sum) / sum(nb)
  states <- as.numeric(names(share)[share >= 0.05])
  if(length(states) == 0) states <- as.numeric(names(share))
  A_cell <- if(par$mode == 'cell') par$rho_b * sum(k * sg$N) / sum(g * sg$E) else par$A
  list(ll = -0.5 * sum(terms(k, P)), ll_depth = ld, ll_ovl = lo, k = k, rho = rho, ploidy = P,
       min_state = min(states), n_states = length(states), A = A_cell)
}

# All candidate scales of one cell (excess_fit_cell): the reference depth level at 1 to states_max copies, each
# scale moved by up to +-5% to the best fit of the integer lattice. Returns the best candidate with its
# posterior and its lead (log-likelihood, and its depth and overlap parts) over the next best candidate.
block_fit_cell <- function(sg, g, par, depth_sd, states_max, count_od, rate_sd){
  o <- order(sg$d)
  d_ref <- sg$d[o][which(cumsum(sg$n[o]) >= sum(sg$n) / 2)[1]]
  shifts <- 1 + seq(-0.05, 0.05, by = 0.005)
  fits <- lapply(seq_len(states_max), function(m){
    rhos <- d_ref / m * shifts
    miss <- vapply(rhos, function(r) stats::weighted.mean(excess_lattice(sg$d, r)$rel^2, sg$n), numeric(1))
    block_fit_scale(sg, rhos[which.min(miss)], g, par, depth_sd, count_od, rate_sd)
  })
  ll <- vapply(fits, function(f) f$ll, numeric(1))
  post <- exp(ll - max(ll)); post <- post / sum(post)
  w <- which.max(ll)
  best <- fits[[w]]
  best$scale_k <- w
  best$posterior <- max(post)
  if(length(ll) > 1){
    r <- seq_along(ll)[-w][which.max(ll[-w])]
    best$lead <- ll[w] - ll[r]
    best$lead_depth <- best$ll_depth - fits[[r]]$ll_depth
    best$lead_ovl <- best$ll_ovl - fits[[r]]$ll_ovl
  }else{
    best$lead <- best$lead_depth <- best$lead_ovl <- NA_real_
  }
  best
}

block_status <- function(f, min_posterior, max_low_state){
  if(is.null(f)) 'no_estimate' else if(f$posterior < min_posterior) 'ambiguous' else
    if(f$min_state > max_low_state) 'no_low_state' else 'ok'
}

# top of a profile on an even grid: the grid maximum, refined by the parabola through its neighbours
block_vertex <- function(grid, l){
  m <- which.max(l)
  if(m == 1L || m == length(l)) return(grid[m])
  y <- l[(m - 1):(m + 1)]
  den <- y[3] - 2 * y[2] + y[1]
  if(!is.finite(den) || den >= 0) return(grid[m])
  grid[m] - (grid[2] - grid[1]) * (y[3] - y[1]) / (2 * den)
}

# copies from an overlap rate in g units: inverts r = 1 - (1 - A) k / (k + f)^2 (the root with k > f).
# A = f = 0 gives 1 / (1 - r). Capped at kmax.
block_inv_k <- function(rg, A = 0, f = 0, kmax = 12){
  t <- (1 - rg) / (1 - A)
  f <- rep_len(f, length(t))
  k <- ifelse(!is.finite(t), NA_real_,
              ifelse(t <= 0, kmax, ifelse(4 * t * f >= 1, f, ((1 - 2 * t * f) + sqrt(pmax(1 - 4 * t * f, 0))) / (2 * t))))
  pmin(pmax(k, 0), kmax)
}

# average depth profile of a set of cells on the rows idx: each cell's corrected
# depth is divided by its mean over the used rows, the cells are averaged per bin and the result is set to mean 1
# over the used rows. Rows outside the used set, and rows without a value, are 1. Fewer than 3 cells: flat.
block_profile <- function(R, used_i, cells){
  if(length(cells) < 3) return(rep(1, nrow(R)))
  Y <- sweep(R[, cells, drop = FALSE], 2, colMeans(R[used_i, cells, drop = FALSE], na.rm = TRUE), '/')
  q <- rowMeans(Y, na.rm = TRUE)
  q <- q / mean(q[used_i], na.rm = TRUE)
  q[!is.finite(q) | !used_i] <- 1
  q
}

# a per-cell logical from a colData column name or a vector; NULL or an absent default column = all FALSE
block_flag <- function(sbird_sce, x, name, default_col){
  n <- ncol(sbird_sce)
  cd <- SummarizedExperiment::colData(sbird_sce)
  if(is.null(x)) return(list(v = rep(FALSE, n), found = FALSE))
  if(is.character(x) && length(x) == 1){
    if(!(x %in% names(cd))){
      if(identical(x, default_col)) return(list(v = rep(FALSE, n), found = FALSE))
      stop(name, ' "', x, '" is not a colData column')
    }
    return(list(v = as.logical(cd[[x]]) %in% TRUE, found = TRUE))
  }
  if(length(x) != n) stop(name, ' must be a colData column name or one value per cell')
  list(v = as.logical(x) %in% TRUE, found = TRUE)
}

#' dispense_blocks
#'
#' Groups the cells of a sample by the order in which their wells were filled. Some terms of the overlap model
#' drift while a plate is dispensed (on the test chip the ambient DNA of the tumour sample rose from 0.09 to 0.24
#' copies from the first to the last rows), so \code{cell_block_model} estimates them per block. The wells of one
#' dispense are numbered in dispense order; \code{block} consecutive rows (or columns), counted from \code{first},
#' form a block. A block with fewer than \code{min_cells} cells is merged into the previous block (the first one
#' into the next), until no block is that small or one block is left.
#'
#' @param sbird_sce songbird object
#' @param row,col names of the colData columns with the chip row and column of each cell. NULL (default):
#'   \code{chip_row} / \code{chip_column} (\code{add_contamination}), else \code{well_row} / \code{well_column}
#'   (\code{read_well_metadata}), else the \code{-R##-C##} suffix of the cell IDs. Give both or neither
#' @param by NULL (default), or the name of a colData column that separates the dispenses on the chip (for example
#'   the sample); blocks are made within each value
#' @param direction "row" (default): the plate was filled row by row (blocks of rows); "column": column by column
#' @param first position (row or column number) at which the dispense started; NULL (default) = the smallest
#'   position of the cells (of each value of \code{by})
#' @param block number of rows (or columns) per block (default 8)
#' @param min_cells blocks with fewer cells are merged into a neighbour (default 30)
#' @param name name of the colData column that is written (default "dispense_block", the column that
#'   \code{cell_block_model} reads)
#'
#' @return the songbird object with the colData column \code{name}: labels such as "b2_11-18" (block number and
#'   the range of positions it holds; with \code{by}, the group in front, as "T:b2_11-18"), NA for cells without a
#'   position or without a value of \code{by}. A warning is given when no cell has a position.
#' @examples
#' # 80 synthetic cells in rows 1 to 40 of a chip; blocks of 8 rows
#' ids <- paste0("cell-R", rep(1:40, each = 2), "-C", rep(1:2, times = 40))
#' sce <- SingleCellExperiment::SingleCellExperiment(
#'   assays = list(counts = matrix(0, nrow = 2, ncol = 80, dimnames = list(NULL, ids))))
#' sce <- dispense_blocks(sce, min_cells = 10)
#' table(sce$dispense_block)
#' @export
dispense_blocks <- function(sbird_sce, row = NULL, col = NULL, by = NULL, direction = c('row', 'column'), first = NULL,
                            block = 8L, min_cells = 30L, name = 'dispense_block'){
  direction <- match.arg(direction)
  cd <- as.data.frame(SummarizedExperiment::colData(sbird_sce), optional = TRUE)
  if(is.null(row) != is.null(col)) stop('dispense_blocks: give both row and col, or neither')
  if(is.null(row)){
    if(all(c('chip_row', 'chip_column') %in% names(cd))){
      row <- 'chip_row'; col <- 'chip_column'
    }else if(all(c('well_row', 'well_column') %in% names(cd))){
      row <- 'well_row'; col <- 'well_column'
    }else{
      if(is.null(colnames(sbird_sce))){
        cd$chip_row <- rep(NA_real_, nrow(cd)); cd$chip_column <- rep(NA_real_, nrow(cd))
      }else{
        wp <- well_position(colnames(sbird_sce))
        cd$chip_row <- wp$row; cd$chip_column <- wp$column
      }
      row <- 'chip_row'; col <- 'chip_column'
    }
  }
  for(v in c(row, col, by)) if(!(v %in% names(cd))) stop('dispense_blocks: no colData column ', v)
  if(!is.numeric(block) || length(block) != 1 || !is.finite(block) || block < 1) stop('dispense_blocks: block must be a number >= 1')
  pos <- as.numeric(cd[[if(direction == 'row') row else col]])
  grp <- if(is.null(by)) rep('all', nrow(cd)) else as.character(cd[[by]])
  out <- rep(NA_character_, nrow(cd))
  for(gname in unique(stats::na.omit(grp))){
    i <- which(grp == gname & is.finite(pos))
    if(!length(i)) next
    f <- if(is.null(first)) min(pos[i]) else first
    b <- floor((pos[i] - f) / block)
    repeat{
      tb <- table(b)
      small <- as.numeric(names(tb)[tb < min_cells])
      if(!length(small) || length(tb) == 1) break
      s <- small[1]
      lv <- sort(as.numeric(names(tb)))
      w <- match(s, lv)
      b[b == s] <- if(w > 1) lv[w - 1] else lv[w + 1]
    }
    lv <- sort(unique(b))
    rng <- vapply(lv, function(x) sprintf('%g-%g', min(pos[i][b == x]), max(pos[i][b == x])), '')
    out[i] <- paste0(if(is.null(by)) '' else paste0(gname, ':'), 'b', match(b, lv), '_', rng[match(b, lv)])
  }
  if(all(is.na(out))){
    warning('dispense_blocks: no cell has a chip position (columns ', row, ' / ', col, ', or the -R##-C## suffix of the ',
            'cell IDs); every block label is NA')
  }
  SummarizedExperiment::colData(sbird_sce)[[name]] <- out
  sbird_sce
}

#' average_profile
#'
#' The depth profile of the average cell of a sample: per bin, the mean corrected read depth (assay
#' \code{reads}) of the deep cells, each divided by its own mean over the bins of the overlap fit, set to mean 1
#' over these bins. It is the shape that DNA from the sample's other cells has in a well: the ambient DNA of a
#' block (\code{cell_block_model} makes it per block) and the hopped DNA of a donor sample
#' (\code{hop_donor_profile}).
#'
#' @param sbird_sce songbird object with the assays \code{reads} and \code{overlap_N}
#' @param cells cells to average (logical, indices or column names); NULL (default) = all cells that pass the other
#'   two conditions
#' @param min_fragments cells with fewer fragments in the bins of the fit are left out (default 3e5)
#' @param s_phase name of a logical colData column (default \code{s_phase}, \code{sphase_score}) or a logical per
#'   cell: flagged cells are left out. An absent default column leaves out no cell; another name that is not a
#'   colData column is an error
#' @param min_bin_fraction near-empty bin threshold of the fragment count (default 0.1): a bin counts towards a
#'   cell's fragments when it holds at least this fraction of the cell's median fragments per non-empty bin
#'
#' @return a numeric vector with one value per row (bin) of the object: the relative depth of the average cell;
#'   1 for bins outside the overlap fit (sex chromosomes, masked bins, excluded arms) and for every bin when fewer
#'   than 3 cells qualify
#' @examples
#' \dontrun{
#' # one profile per sample of the chip, named as the experiments of chip_wells()
#' profiles <- list(normal = average_profile(sce_normal), tumour = average_profile(sce_tumour))
#' }
#' @export
average_profile <- function(sbird_sce, cells = NULL, min_fragments = 3e5, s_phase = 's_phase', min_bin_fraction = 0.1){
  an <- SummarizedExperiment::assayNames(sbird_sce)
  if(!all(c('reads', 'overlap_N') %in% an)) stop('average_profile needs the assays reads and overlap_N')
  idx <- hmm_rows(sbird_sce)
  used_i <- idx %in% block_used_rows(sbird_sce)
  N <- as.matrix(SummarizedExperiment::assay(sbird_sce, 'overlap_N')[idx, , drop = FALSE])
  frags <- colSums(ifelse(bin_mask(N, min_bin_fraction), N, 0), na.rm = TRUE)
  sph <- block_flag(sbird_sce, s_phase, 's_phase', 's_phase')$v
  use <- which(cell_index(sbird_sce, cells) & frags >= min_fragments & !sph)
  R <- as.matrix(SummarizedExperiment::assay(sbird_sce, 'reads')[idx, , drop = FALSE])
  out <- rep(1, nrow(sbird_sce))
  out[idx] <- block_profile(R, used_i, use)
  out
}

#' hop_donor_profile
#'
#' The shape of the hopped DNA of each well. Index hopping moves library molecules between wells that share an
#' index, that is between wells of the same row or the same column of the chip. On a chip with more than one
#' sample the donors of a well can belong to another sample, and the hopped DNA then has that sample's copy
#' number profile. For each well, the donors' share per sample is
#' \deqn{w_e = \frac{h_{row} \sum_{row\ mates\ in\ e} x + h_{col} \sum_{column\ mates\ in\ e} x}
#'                 {h_{row} \sum_{row\ mates} x + h_{col} \sum_{column\ mates} x}}
#' with the receiving rates \code{h_row}, \code{h_col} and the exposures \code{x} of
#' \code{fit_chip_contamination}; the profile of the well is the mix of the samples' average profiles with these
#' shares. Wells outside the fit, wells without hopping and cells absent from the fit's wells take the median shares
#' of the object's cells (when no cell has donors: the cells' own experiments, else equal shares).
#'
#' @param sbird_sce songbird object whose column names are cell IDs
#' @param fit output of \code{fit_chip_contamination} for the whole chip, with \code{experiment} in its wells
#'   table (\code{chip_wells(experiment = )})
#' @param profiles named list: for each experiment of the chip, its average profile (\code{average_profile}),
#'   one value per row of \code{sbird_sce}
#'
#' @return a matrix with one row per bin and one column per cell of \code{sbird_sce}, for
#'   \code{cell_block_model(donor_profile = )}; the donor shares per cell (cells x experiments) are in
#'   \code{attr(, "shares")}
#' @examples
#' \dontrun{
#' # a chip with a normal and a tumour sample; fit = fit_chip_contamination() over all its wells
#' profiles <- list(normal = average_profile(sce_normal), tumour = average_profile(sce_tumour))
#' dp <- hop_donor_profile(sce_tumour, fit, profiles)
#' sce_tumour <- ploidy_correction(sce_tumour, g = g, block_args = list(donor_profile = dp))
#' }
#' @export
hop_donor_profile <- function(sbird_sce, fit, profiles){
  if(!is.list(fit) || is.null(fit$wells)) stop('hop_donor_profile: fit must come from fit_chip_contamination()')
  w <- data.table::as.data.table(fit$wells)
  need <- c('cell_id', 'experiment', 'row', 'column', 'in_fit', 'x', 'h_row', 'h_col')
  if(!all(need %in% names(w))) stop('hop_donor_profile: the wells of the fit need the columns ', paste(need, collapse = ', '))
  if(!is.list(profiles) || is.null(names(profiles)) || any(!nzchar(names(profiles)))){
    stop('hop_donor_profile: profiles must be a named list, one profile per experiment')
  }
  bad <- vapply(profiles, function(p) !is.numeric(p) || length(p) != nrow(sbird_sce), logical(1))
  if(any(bad)) stop('hop_donor_profile: every profile needs one value per row of sbird_sce')
  cn <- colnames(sbird_sce)
  if(is.null(cn)) stop('hop_donor_profile: sbird_sce needs column names (cell IDs)')
  fitw <- w$in_fit %in% TRUE
  ex <- as.character(w$experiment)
  exps <- sort(unique(ex[fitw & !is.na(ex)]))
  if(length(exps) == 0) stop('hop_donor_profile: the wells of the fit have no experiment label')
  miss <- setdiff(exps, names(profiles))
  if(length(miss)) stop('hop_donor_profile: no profile for the experiment(s) ', paste(miss, collapse = ', '))
  # exposure of the row mates and the column mates of each well, per donor experiment
  xe <- ifelse(fitw & is.finite(w$x), w$x, 0)
  sh <- matrix(NA_real_, nrow(w), length(exps), dimnames = list(NULL, exps))
  rk <- as.character(w$row); ck <- as.character(w$column)
  num <- matrix(0, nrow(w), length(exps))
  for(j in seq_along(exps)){
    xj <- ifelse(ex %in% exps[j], xe, 0)
    rs <- tapply(xj, rk, sum); cs <- tapply(xj, ck, sum)
    # mates only: the well itself is in both its row and its column sum
    num[, j] <- w$h_row * (rs[rk] - xj) + w$h_col * (cs[ck] - xj)
  }
  tot <- rowSums(num)
  okw <- fitw & is.finite(tot) & tot > 0
  sh[okw, ] <- num[okw, , drop = FALSE] / tot[okw]
  m <- match(cn, w$cell_id)
  S <- sh[m, , drop = FALSE]
  med <- apply(S, 2, stats::median, na.rm = TRUE)
  if(any(!is.finite(med)) || sum(med) <= 0){
    # no cell of the object has donors: the experiment of the cells themselves, else equal shares
    own <- ex[m]
    med <- vapply(exps, function(e) mean(own %in% e), numeric(1))
    if(sum(med) <= 0) med <- rep(1 / length(exps), length(exps))
  }
  med <- med / sum(med)
  for(i in which(!is.finite(rowSums(S)))) S[i, ] <- med
  S <- S / rowSums(S)
  Q <- do.call(cbind, profiles[exps])
  out <- Q %*% t(S)
  dimnames(out) <- list(rownames(sbird_sce), cn)
  rownames(S) <- cn
  attr(out, 'shares') <- S
  out
}

#' cell_block_model
#'
#' The scale and the copy numbers of each cell from its read depth and its overlap counts, with the excess of
#' the overlap rate explained by three terms: A (measured from the crossings) and ambient DNA (shape measured,
#' amount fitted), both shared by the cells of a dispense block, and index hopping, measured per well (the
#' default estimate from 1.18.0; \code{ploidy_correction} runs it). For a segment with k own copies the expected
#' number of overlaps is
#' \deqn{\mu = g \, E \, \left[ 1 - (1 - A) \frac{k}{(k + f)^2} \right], \qquad
#'       f = \phi_b \, q_{avg} + P \, \frac{h}{1 - h} \, q_{donor}}
#' \itemize{
#'   \item \strong{E}: the overlaps expected if every pair of fragments came from two different molecules
#'     (assay \code{overlap_E_panel} of \code{process.batch}).
#'   \item \strong{g}: the calibration factor, the rate that the fragments of two different cells reach against
#'     E (\code{fit_overlap_g_pairs}; about 0.97).
#'   \item \strong{A}: the share of same-molecule pairs that overlap anyway (half-site Tn5 insertions). It is
#'     measured: \code{count_crossings} counts these pairs per cell, and A = k rho N / (g E) expresses the
#'     crossings per fragment rho of the block as a share of the expected same-molecule pairs.
#'   \item \strong{f}: foreign DNA in the well, in copies. Ambient DNA: the amount \eqn{\phi_b} of the block
#'     times the shape \eqn{q_{avg}}, the average depth profile of the block's deep cells. Index hopping: h is
#'     the share of the well's fragments that came from other wells (colData \code{contam_hop} of
#'     \code{add_contamination}); h / (1 - h) is foreign per own DNA, and times the mean copy number P of the
#'     cell it is in copies; \eqn{q_{donor}} is the shape of the donors' DNA.
#' }
#' Every fragment comes from one of the k own copies or from the foreign DNA. Two fragments of the same own copy
#' cannot overlap, and the chance that two fragments share an own copy is k / (k + f)^2; A is the part of
#' these pairs that overlaps anyway. Without A and f the rate is g (k - 1) / k. Both raise the rate, as one
#' more copy would: left out, they push the calls one level up.
#'
#' \strong{Estimation, in two passes.} Nothing is fitted per cell, there is no prior, and nothing is carried
#' from one sample to another.
#' \enumerate{
#'   \item \emph{Block constants, from the deep cells} (at least \code{deep_fragments} fragments). The crossings
#'     of all deep cells of the block are pooled (rho_b = sum of crossings / sum of fragments; cells in S phase
#'     included, crossings do not depend on the copy number); a block with fewer than \code{min_block_cells} deep
#'     cells with a crossing count takes rho of all blocks pooled. The ambient amount
#'     \eqn{\phi_b} is the only number fitted to the overlaps, by profile likelihood: for each value of
#'     \code{phi_grid} every deep cell is called anew (with A of each segment from rho_b), the log-likelihoods
#'     of the block's cells are summed, and \eqn{\phi_b} is the top of that curve, refined by a parabola. Because
#'     the cells are called anew at each value the fit cannot stay at a wrong scale. Cells in S phase do not
#'     enter these sums. The cells are then called at their block's \eqn{\phi_b}, and A_b is the median of their
#'     A (= rho_b sum(k N) / sum(g E)) over the cells with status "ok" that are not in S phase. A block with
#'     fewer than \code{min_block_cells} deep cells outside S phase takes the \eqn{\phi_b} of all blocks pooled;
#'     a block with fewer than \code{min_block_cells} such cells with status "ok" takes the pooled A_b. With fewer
#'     than 3 deep cells a block also takes the sample's average profile as its ambient shape.
#'   \item \emph{Calls.} Every cell with at least \code{min_fragments} fragments is called with the fixed A_b
#'     and \eqn{\phi_b} of its block, its h and g. A cell below \code{deep_fragments} is called with the
#'     constants of the deep cells of its block and gets \code{qc_low_depth}.
#' }
#' \strong{The call of one cell} is the scale search of \code{cell_excess_A}: depth segments (runs of constant
#' \code{segmented} depth, at least \code{min_segment_bins} bins, autosomal bins of the overlap fit); the
#' bin-weighted median depth level at 1 to \code{states_max} copies, each scale moved by up to 5\% to the best
#' fit of the integer lattice; per candidate, every segment gets the integer k (within 2 of its depth rounding)
#' with the best sum of the depth term \eqn{((d / scale - k) / (k \cdot depth\_sd))^2} and the overlap term
#' \eqn{(C - \mu)^2 / V + \log V}, \eqn{V = count\_od \cdot \mu + (rate\_sd \cdot \mu)^2}; the candidate with the
#' highest total wins. \code{scale_posterior} is its share of the summed likelihoods, \code{scale_lead} its
#' log-likelihood lead over the next candidate.
#'
#' \strong{Depth SD.} Two values, as tested in 2026-11 on a test chip with one normal and one tumour sample. The
#' deep cells (and with them the block constants) use \code{depth_sd_deep} = 0.15, the value of
#' \code{cell_excess_A}. Cells below
#' \code{deep_fragments} use \code{depth_sd} = 0.25: with few overlaps a depth term of 0.15 decided the scale
#' (the finer lattice of the next scale up fits noisy segment levels better), and 0.25 brought the right calls of
#' normal diploid cells thinned to 100,000 fragments from 278 to 341 of 345. For deep cells 0.25 gives the same
#' main copy level per cell but lets the overlaps move more single segments away from their depth: bins called
#' right fell from 96.9\% to 95.2\% in the main tumour clone (and rose from 94.3\% to 94.9\% in normal diploid
#' cells). \code{depth_sd_deep = NULL} uses \code{depth_sd} for every cell.
#'
#' \strong{Limits} (2026-11 tests on the same chip). A cell without a copy state at or below \code{max_low_state}
#' cannot fix its scale firmly ("no_low_state"; about a third of doubled tumour cells were called one level too
#' high). Wrong calls are confident: the posterior of the block model is near 1 also when it is wrong; a small
#' \code{scale_lead} and \code{overlap_adjacency_qc} are the checks that do not rely on it (of the 45 wrong
#' truth cells of that chip a lead below 5 marked 8, a status other than "ok" 25, \code{overlap_adjacency} none,
#' and the verdict of \code{qc_overall} 44). Below 300,000 fragments 4-copy cells are limited by information, and
#' natively small libraries have fewer overlaps than the model predicts. Without deep cells A and \eqn{\phi_b}
#' cannot be measured (give them as numbers): with fewer than 3 deep cells outside S phase the function stops
#' unless both are given.
#'
#' @param sbird_sce songbird object with the assays \code{overlap_N}, \code{overlap_C}, the expectation,
#'   \code{segmented} and \code{reads}
#' @param g calibration factor (> 0): a number, one value per cell, the list of \code{fit_overlap_g_pairs}, or NULL
#'   (default) for colData \code{overlap_g}. Cells without a finite g are not called
#' @param block name of the colData column with the dispense block of each cell (default "dispense_block", from
#'   \code{dispense_blocks}). When the default column is absent, or \code{block = NULL}, all cells form one block.
#'   Cells with NA take the pooled constants
#' @param A NULL (default): measured from the crossings (colData \code{cross_pairs} and \code{cross_fragments} of
#'   \code{count_crossings}; counted here when they are absent and the fragment files are on disk). Or a
#'   number in [0, 1), or a vector named by block: A is then fixed and no crossings are needed
#' @param phi_b NULL (default): the ambient amount of each block is fitted (pass 1). Or a number >= 0, or a vector
#'   named by block: fixed
#' @param hop the hopped share h of each cell: the name of a colData column (default \code{contam_hop}), one
#'   value per cell, one number, or NULL for none. Values must lie in [0, 1). An absent default column means
#'   h = 0. Missing values take the median of their block, else of all cells, else 0. With the default column the
#'   scale of the contamination fit (colData \code{contam_scale}) should be "foreign"; "twin_share" is a lower
#'   bound and gives a warning
#' @param donor_profile shape of the hopped DNA: NULL (default: the average profile of this object's deep cells), a
#'   vector with one value per bin, or a matrix bins x cells (\code{hop_donor_profile}; matched to the cells by
#'   column name when both have names)
#' @param s_phase name of a logical colData column (default \code{s_phase}, \code{sphase_score}) or a logical
#'   per cell: flagged cells are called like all others but do not enter the profiles, the sums that give
#'   \eqn{\phi_b} or the median that gives A_b (their crossings are pooled with the others). An absent default
#'   column leaves out no cell
#' @param expectation 'panel' (default) or 'mask' expected counts
#' @param depth_sd relative SD of the depth level of a segment, for the cells below \code{deep_fragments}
#'   (default 0.25)
#' @param depth_sd_deep the same for the cells with at least \code{deep_fragments} fragments (the cells that
#'   give the block constants; default 0.15). NULL: \code{depth_sd} for every cell
#' @param min_fragments cells with fewer fragments in the bins of the fit get no estimate (default 1e5)
#' @param deep_fragments cells with at least this many fragments give the block constants and the profiles
#'   (default 3e5; at least \code{min_fragments})
#' @param phi_grid values of the ambient amount (copies) tried in the profile (default 0 to 0.6 in steps of
#'   0.025); at least 3, evenly spaced, increasing, the first one at least 0 (the smallest and largest values are
#'   the limits of \eqn{\phi_b}; \code{phi_at_bound} marks a block at a limit)
#' @param min_block_cells a block with fewer deep cells outside S phase takes the pooled constants (default 8)
#' @param states_max highest copy number tried for the reference depth level (default 9)
#' @param count_od,rate_sd variance of an overlap count: \code{count_od * mu + (rate_sd * mu)^2} (defaults 1.3 and
#'   0.02)
#' @param min_posterior a best scale with a smaller \code{scale_posterior} is "ambiguous" (default 0.9)
#' @param max_low_state a cell without a state at or below this copy number is "no_low_state" (default 4)
#' @param min_bin_fraction,min_segment_bins near-empty bin threshold (default 0.1 of the cell's median fragments
#'   per non-empty bin); segments with fewer bins (default 10) are left out of the fit
#' @param n_boot resamples of the cells of a block for the range of \eqn{\phi_b} (default 200; 0 = none)
#' @param seed seed of the bootstrap (the caller's random number state is restored)
#' @param n_cpu number of cores (default 1)
#'
#' @return the songbird object with
#' \itemize{
#'   \item the colData of \code{cell_excess_A}, so that \code{copyCall} and the QC and plot functions read the
#'     estimate unchanged: \code{scale_k}, \code{scale_ploidy}, \code{scale_rpcn}, \code{scale_posterior},
#'     \code{A_states}, \code{A_min_state}, \code{A_status} ("ok", "ambiguous", "no_low_state" or
#'     "no_estimate"), \code{A_cell} (the A used for the cell: its block's A_b; NA for a cell without a call), and
#'     \code{A_cell_se}, \code{A_prior}, \code{A_prior_sd} (NA: nothing is fitted per cell);
#'   \item the terms used for the cell: \code{block_id}, \code{block_A}, \code{block_phi}, \code{block_h},
#'     \code{block_pooled} (A_b or \eqn{\phi_b} of the cell is the pooled value), \code{block_deep} (a deep cell
#'     outside S phase: the cells that enter the constants when these are estimated), \code{block_fragments}
#'     (fragments in the bins of the fit, as counted here), \code{f_ambient} and \code{f_hopping} (foreign DNA
#'     in copies, E-weighted means over the segments);
#'   \item \code{scale_lead}, \code{scale_lead_depth}, \code{scale_lead_overlap} (lead of the chosen scale over
#'     the next best, and its two parts), \code{overlap_misfit} (observed / expected overlaps - 1) and
#'     \code{qc_low_depth} (TRUE for a called cell below \code{deep_fragments});
#'   \item the assay \code{copy_A} (as \code{cell_excess_A}: the fitted copy number of its segment for a bin of
#'     a fitted segment, the call of its depth run for a bin outside the fit, NA on excluded arms and, from 1.21.1,
#'     on the bins that QDNAseq filtered: rowData or assay \code{reads_filtered});
#'   \item \code{metadata(sbird_sce)$block_model}: \code{constants} (per block: cells, rho_b, A_b, phi_b, whether
#'     it lies at an end of the grid, its bootstrap range, pooled or not), \code{profile} (the log-likelihood
#'     curves), \code{segments} (one row per fitted segment of each cell: bins, k, depth in copies, C, E, mu,
#'     z, f, copies by overlaps with and without A and f, and the adjacency sums; read by
#'     \code{overlap_adjacency_qc}), \code{pooled} (rho, A and \eqn{\phi} of all blocks pooled) and
#'     \code{settings};
#'   \item when the crossings were counted here: colData \code{cross_pairs}, \code{cross_fragments},
#'     \code{cross_share}, \code{cross_rho} and \code{metadata(sbird_sce)$crossings} (see \code{count_crossings}).
#' }
#' The colData of \code{overlap_adjacency_qc} and the metadata of an earlier block-model fit are removed.
#' \code{ploidy_correction} adds \code{corr.ploidy}, \code{ploidy_source} and the record of the method.
#' @examples
#' \dontrun{
#' # usually run through ploidy_correction(sbird_sce, g = g); directly:
#' g <- fit_overlap_g_pairs(sbird_sce)$g
#' sbird_sce <- dispense_blocks(sbird_sce)
#' sbird_sce <- count_crossings(sbird_sce, n_cpu = 8)
#' sbird_sce <- cell_block_model(sbird_sce, g = g, n_cpu = 8)
#' S4Vectors::metadata(sbird_sce)$block_model$constants
#' # after a direct call the anchor must be named
#' sbird_sce <- copyCall(sbird_sce, anchor = "excess")
#' }
#' @export
cell_block_model <- function(sbird_sce, g = NULL, block = 'dispense_block', A = NULL, phi_b = NULL, hop = 'contam_hop',
                             donor_profile = NULL, s_phase = 's_phase', expectation = c('panel', 'mask'),
                             depth_sd = 0.25, depth_sd_deep = 0.15, min_fragments = 1e5, deep_fragments = 3e5,
                             phi_grid = seq(0, 0.6, by = 0.025), min_block_cells = 8L, states_max = 9L,
                             count_od = 1.3, rate_sd = 0.02, min_posterior = 0.9, max_low_state = 4,
                             min_bin_fraction = 0.1, min_segment_bins = 10L, n_boot = 200L, seed = 20261126L, n_cpu = 1L){
  expectation <- match.arg(expectation)
  an <- SummarizedExperiment::assayNames(sbird_sce)
  needed <- c('overlap_N', 'overlap_C', paste0('overlap_E_', expectation), 'segmented', 'reads')
  if(!all(needed %in% an)) stop('cell_block_model needs the assays ', paste(needed, collapse = ', '))
  cd <- as.data.frame(SummarizedExperiment::colData(sbird_sce), optional = TRUE)
  n <- ncol(sbird_sce)
  if(is.list(g) && !is.null(g$g)) g <- g$g
  if(is.null(g)){
    if(!('overlap_g' %in% names(cd))) stop('cell_block_model needs g (fit_overlap_g_pairs): a number, one value per cell, or colData overlap_g')
    g <- cd$overlap_g
  }
  g <- per_cell(sbird_sce, g, 'g')
  if(any(is.finite(g) & g <= 0)) stop('cell_block_model: g must be > 0')
  num1 <- function(x) is.numeric(x) && length(x) == 1 && is.finite(x)
  if(!num1(states_max) || states_max < 1) stop('cell_block_model: states_max must be one number >= 1')
  if(!num1(depth_sd) || depth_sd <= 0) stop('cell_block_model: depth_sd must be one number > 0')
  if(!is.null(depth_sd_deep) && (!num1(depth_sd_deep) || depth_sd_deep <= 0)) stop('cell_block_model: depth_sd_deep must be NULL or one number > 0')
  if(!num1(min_fragments) || !num1(deep_fragments) || min_fragments < 0 || deep_fragments < min_fragments){
    stop('cell_block_model: deep_fragments must be at least min_fragments, and both >= 0')
  }
  if(!is.numeric(phi_grid) || length(phi_grid) < 3 || any(!is.finite(phi_grid)) || any(phi_grid < 0) ||
     any(abs(diff(diff(phi_grid))) > 1e-9) || any(diff(phi_grid) <= 0)){
    stop('cell_block_model: phi_grid must be at least 3 evenly spaced, increasing values >= 0')
  }
  calib_check_seed(seed)
  n_cpu <- max(1L, as.integer(n_cpu))

  idx <- hmm_rows(sbird_sce)
  if(length(idx) == 0) stop('no autosomal bins in overlap_bin_set')
  used_i <- idx %in% block_used_rows(sbird_sce)
  rd_all <- SummarizedExperiment::rowData(sbird_sce)
  unit_all <- if('arm_unit' %in% names(rd_all)) as.character(rd_all$arm_unit) else as.character(rd_all$chr)
  chr_id <- match(unit_all[idx], unique(unit_all[idx]))
  asy <- function(a) as.matrix(SummarizedExperiment::assay(sbird_sce, a)[idx, , drop = FALSE])
  N <- asy('overlap_N'); C <- asy('overlap_C'); E <- asy(paste0('overlap_E_', expectation))
  S <- asy('segmented'); R <- asy('reads')
  keep <- bin_mask(N, min_bin_fraction)
  frags <- unname(colSums(ifelse(keep, N, 0), na.rm = TRUE))

  # ---- blocks, S phase, hopping, donor profile -------------------------------------------------------------
  if(is.null(block)){
    blk <- rep('all', n)
  }else{
    if(!is.character(block) || length(block) != 1) stop('cell_block_model: block must be NULL or the name of a colData column')
    if(block %in% names(cd)){
      blk <- as.character(cd[[block]])
    }else if(identical(block, 'dispense_block')){
      message('cell_block_model: no colData dispense_block (dispense_blocks()); all cells form one block')
      blk <- rep('all', n)
    }else{
      stop('cell_block_model: block "', block, '" is not a colData column')
    }
  }
  blk[blk %in% ''] <- NA_character_
  if(all(is.na(blk))) message('cell_block_model: no cell has a block label; all cells take the pooled constants')
  sp <- block_flag(sbird_sce, s_phase, 's_phase', 's_phase')
  sph <- sp$v
  if(!sp$found) message('cell_block_model: no S-phase flag (sphase_score()); no cell is left out of the block constants')
  hop_scale <- NA_character_
  if(is.null(hop)){
    h <- rep(0, n)
  }else if(is.character(hop) && length(hop) == 1 && !(hop %in% names(cd))){
    if(!identical(hop, 'contam_hop')) stop('cell_block_model: hop "', hop, '" is not a colData column')
    message('cell_block_model: no colData contam_hop (count_twins(), fit_chip_contamination(), add_contamination()); ',
            'index hopping is taken as 0')
    h <- rep(0, n)
  }else{
    h <- per_cell(sbird_sce, hop, 'hop')
    # the scale of the contamination fit: "foreign" (share of the well's fragments; needs the read totals M and the
    # sequenced share s of every well) or "twin_share" (twins only: a lower bound, smaller by the donors' sequenced share)
    if(identical(hop, 'contam_hop') && 'contam_scale' %in% names(cd)){
      sc <- unique(stats::na.omit(as.character(cd$contam_scale)))
      if(length(sc)) hop_scale <- paste(sc, collapse = ',')
      if(length(sc) && any(sc != 'foreign')){
        warning('cell_block_model: colData contam_hop is on the scale "', hop_scale, '": a lower bound of the hopped ',
                'share (twins are seen only where the donor well sequenced the molecule too), so the hopping part of ',
                'f is too small. Give chip_wells() the read totals and sequenced shares (M = well_exposure(...)) for ',
                'the scale "foreign".')
      }
    }
  }
  if(any(is.finite(h) & (h < 0 | h >= 1))) stop('cell_block_model: the hopped share must lie in [0, 1)')
  for(b in unique(stats::na.omit(blk))){
    i <- which(blk %in% b)
    h[i][!is.finite(h[i])] <- stats::median(h[i], na.rm = TRUE)
  }
  h[!is.finite(h)] <- stats::median(h, na.rm = TRUE)
  h[!is.finite(h)] <- 0
  hh <- h / (1 - h)

  deep <- frags >= deep_fragments
  base <- which(deep & !sph)
  q_sample <- block_profile(R, used_i, base)
  blocks <- sort(unique(stats::na.omit(blk)))
  # the ambient shape of a block: its own deep cells; with fewer than 3 of them the profile of the sample
  QA <- lapply(stats::setNames(blocks, blocks), function(b){
    cells_b <- intersect(which(blk %in% b), base)
    if(length(cells_b) < 3) q_sample else block_profile(R, used_i, cells_b)
  })
  qa_of <- function(j) if(is.na(blk[j])) q_sample else QA[[blk[j]]]
  if(is.null(donor_profile)){
    qd_of <- function(j) q_sample
  }else if(is.matrix(donor_profile)){
    if(nrow(donor_profile) != nrow(sbird_sce) || ncol(donor_profile) != n) stop('cell_block_model: a donor_profile matrix needs one row per bin and one column per cell')
    # by cell ID when both carry names (hop_donor_profile writes them), else by position
    if(!is.null(colnames(donor_profile)) && !is.null(colnames(sbird_sce))){
      mm <- match(colnames(sbird_sce), colnames(donor_profile))
      if(anyNA(mm)) stop('cell_block_model: the columns of donor_profile do not name the cells of the object')
      donor_profile <- donor_profile[, mm, drop = FALSE]
    }
    DQ <- donor_profile[idx, , drop = FALSE]
    DQ[!is.finite(DQ)] <- 1
    qd_of <- function(j) DQ[, j]
  }else{
    if(!is.numeric(donor_profile) || length(donor_profile) != nrow(sbird_sce)) stop('cell_block_model: donor_profile must be NULL, one value per bin, or a matrix bins x cells')
    dq <- donor_profile[idx]; dq[!is.finite(dq)] <- 1
    qd_of <- function(j) dq
  }

  # ---- segments ----------------------------------------------------------------------------------------------
  fitme <- which(is.finite(g) & frags >= min_fragments)
  segs <- vector('list', n)
  segs[fitme] <- lapply(fitme, function(j) block_segments(S[, j], chr_id, C[, j], E[, j], N[, j], qa_of(j), qd_of(j),
                                                         keep[, j], min_segment_bins))
  has_seg <- !vapply(segs, is.null, logical(1))
  run <- function(X, FUN){
    out <- parallel::mclapply(X, function(z) tryCatch(FUN(z), error = function(e) e), mc.cores = n_cpu)
    bad <- vapply(out, function(o) is.null(o) || inherits(o, 'error') || inherits(o, 'try-error'), logical(1))
    if(any(bad)){
      o <- out[[which(bad)[1]]]
      stop('cell_block_model: ', sum(bad), ' cell fit(s) failed: ',
           if(is.null(o)) 'a worker died (memory?)' else if(inherits(o, 'error')) conditionMessage(o) else as.character(o))
    }
    out
  }
  # depth SD per cell: depth_sd_deep for the deep cells (which also give the block constants), depth_sd below
  sd_cell <- if(is.null(depth_sd_deep)) rep(depth_sd, n) else ifelse(deep, depth_sd_deep, depth_sd)
  fit_one <- function(j, par) block_fit_cell(segs[[j]], g[j], par, sd_cell[j], states_max, count_od, rate_sd)
  by_block <- function(x, what){                                # a constant per block from a number or a named vector
    if(length(x) == 1 && is.null(names(x))) return(stats::setNames(rep(as.numeric(x), length(blocks)), blocks))
    if(is.null(names(x)) || !all(blocks %in% names(x))) stop('cell_block_model: ', what, ' must be one number or a vector named by block (', paste(blocks, collapse = ', '), ')')
    stats::setNames(as.numeric(x[blocks]), blocks)
  }
  fixed_A <- !is.null(A); fixed_phi <- !is.null(phi_b)
  if(fixed_A){
    if(!is.numeric(A) || any(!is.finite(A)) || any(A < 0) || any(A >= 1)) stop('cell_block_model: A must lie in [0, 1)')
    A_blk <- by_block(A, 'A'); A_pool <- if(length(A) == 1) as.numeric(A) else stats::median(A_blk)
    if(!is.finite(A_pool)) stop('cell_block_model: no cell has a block label, so A must be one number')
  }
  if(fixed_phi){
    if(!is.numeric(phi_b) || any(!is.finite(phi_b)) || any(phi_b < 0)) stop('cell_block_model: phi_b must be >= 0')
    phi_blk <- by_block(phi_b, 'phi_b'); phi_pool <- if(length(phi_b) == 1) as.numeric(phi_b) else stats::median(phi_blk)
    if(!is.finite(phi_pool)) stop('cell_block_model: no cell has a block label, so phi_b must be one number')
  }

  # ---- pass 1: block constants from the deep cells ---------------------------------------------------------
  p1 <- which(has_seg & deep)
  p1_ref <- p1[!sph[p1]]                                        # cells that enter the constants
  nbk <- length(blocks)
  est <- data.frame(block = blocks, cells = vapply(blocks, function(b) sum(blk[p1_ref] %in% b), integer(1)),
                    cells_ok = rep(NA_integer_, nbk), rho_b = rep(NA_real_, nbk), A_b = rep(NA_real_, nbk),
                    phi_b = rep(NA_real_, nbk), phi_at_bound = rep(NA, nbk), phi_boot_lo = rep(NA_real_, nbk),
                    phi_boot_hi = rep(NA_real_, nbk), phi_boot_sd = rep(NA_real_, nbk), pooled = rep(FALSE, nbk),
                    stringsAsFactors = FALSE)
  prof <- NULL
  rho_blk <- stats::setNames(rep(NA_real_, length(blocks)), blocks); rho_pool <- NA_real_
  if(!(fixed_A && fixed_phi) && length(p1_ref) < 3){
    stop('cell_block_model: ', length(p1_ref), ' cell(s) with at least ', deep_fragments, ' fragments outside S phase: ',
         'the block constants cannot be measured. Lower deep_fragments, or give A and phi_b as numbers.')
  }
  if(!fixed_A){
    # crossings per fragment of each block (count_crossings)
    if(!all(c('cross_pairs', 'cross_fragments') %in% names(cd))){
      files <- if('bedpe_file' %in% names(cd)) as.character(cd$bedpe_file) else rep(NA_character_, n)
      if(length(p1) > 0 && all(!is.na(files[p1]) & file.exists(files[p1]))){
        message('cell_block_model: counting crossings (count_crossings) from the fragment files')
        cc <- count_crossings(sbird_sce, min_fragments = deep_fragments, min_bin_fraction = min_bin_fraction, n_cpu = n_cpu)
        cd$cross_pairs <- cc$cross_pairs; cd$cross_fragments <- cc$cross_fragments
        sbird_sce$cross_pairs <- cc$cross_pairs; sbird_sce$cross_fragments <- cc$cross_fragments
        sbird_sce$cross_share <- cc$cross_share; sbird_sce$cross_rho <- cc$cross_rho
        S4Vectors::metadata(sbird_sce)$crossings <- S4Vectors::metadata(cc)$crossings
        rm(cc)
      }else{
        stop('cell_block_model: A is measured from the crossings, which are counted from the fragment files: run ',
             'count_crossings() while the files of colData bedpe_file are on disk, or give A as a number. ',
             '(The estimate of 1.17.0, which fits A per cell, is ploidy_correction(method = "excess").)')
      }
    }
    X <- as.numeric(cd$cross_pairs); Fx <- as.numeric(cd$cross_fragments)
    okx <- is.finite(X) & is.finite(Fx) & Fx > 0 & deep
    if(!any(okx)) stop('cell_block_model: no deep cell has a crossing count (count_crossings)')
    rho_pool <- max(sum(X[okx]) / sum(Fx[okx]), 0)
    for(b in blocks){
      i <- okx & blk %in% b
      rho_blk[b] <- if(sum(i) >= min_block_cells) max(sum(X[i]) / sum(Fx[i]), 0) else rho_pool
    }
  }
  rho_of <- function(j) if(is.na(blk[j])) rho_pool else rho_blk[[blk[j]]]
  par1 <- function(j, ph){                                      # pass-1 parameters of cell j at ambient amount ph
    if(fixed_A) list(mode = 'fixed', rho_b = NA_real_, A = if(is.na(blk[j])) A_pool else A_blk[[blk[j]]], phi_b = ph, hh = hh[j])
    else list(mode = 'cell', rho_b = rho_of(j), A = NA_real_, phi_b = ph, hh = hh[j])
  }
  if(!fixed_phi){
    LL <- matrix(NA_real_, n, length(phi_grid))
    for(i in seq_along(phi_grid)){
      LL[p1, i] <- unlist(run(p1, function(j) fit_one(j, par1(j, phi_grid[i]))$ll))
    }
    sets <- lapply(stats::setNames(blocks, blocks), function(b) p1_ref[blk[p1_ref] %in% b])
    small <- vapply(sets, length, integer(1)) < min_block_cells
    l_pool <- colSums(LL[p1_ref, , drop = FALSE])
    phi_pool <- block_vertex(phi_grid, l_pool)
    boot_of <- function(set){
      if(n_boot < 1 || length(set) < 2) return(c(NA_real_, NA_real_, NA_real_))
      v <- replicate(n_boot, block_vertex(phi_grid, colSums(LL[set[sample.int(length(set), replace = TRUE)], , drop = FALSE])))
      c(stats::quantile(v, c(0.025, 0.975), names = FALSE), stats::sd(v))
    }
    pr <- list()
    calib_with_seed(seed, {
      for(b in blocks){
        set <- if(small[[b]]) p1_ref else sets[[b]]
        l <- colSums(LL[set, , drop = FALSE])
        m <- which.max(l)
        bt <- boot_of(set)
        r <- match(b, est$block)
        est$phi_b[r] <- block_vertex(phi_grid, l)
        est$phi_at_bound[r] <- m == 1L || m == length(l)
        est$phi_boot_lo[r] <- bt[1]; est$phi_boot_hi[r] <- bt[2]; est$phi_boot_sd[r] <- bt[3]
        est$pooled[r] <- small[[b]]
        pr[[b]] <- data.frame(block = b, phi = phi_grid, ll = l, rel = l - max(l), cells = length(set), stringsAsFactors = FALSE)
      }
    })
    pr[['(pooled)']] <- data.frame(block = '(pooled)', phi = phi_grid, ll = l_pool, rel = l_pool - max(l_pool),
                                   cells = length(p1_ref), stringsAsFactors = FALSE)
    prof <- do.call(rbind, pr); rownames(prof) <- NULL
    phi_blk <- stats::setNames(est$phi_b, est$block)
    rm(LL)
  }else{
    est$phi_b <- as.numeric(phi_blk[est$block]); est$phi_at_bound <- rep(NA, nrow(est))
  }
  phi_of <- function(j) if(is.na(blk[j])) phi_pool else phi_blk[[blk[j]]]
  if(!fixed_A){
    # the deep cells at their block's phi: status and A of each cell; A_b = block median over ok cells outside S
    f1 <- run(p1, function(j) fit_one(j, par1(j, phi_of(j))))
    st1 <- vapply(f1, block_status, '', min_posterior = min_posterior, max_low_state = max_low_state)
    A1 <- vapply(f1, function(f) f$A, numeric(1))
    okc <- st1 == 'ok' & !sph[p1]
    pool_set <- if(any(okc)) okc else !sph[p1]                  # no ok cell at all: every deep cell outside S
    A_pool <- max(stats::median(A1[pool_set], na.rm = TRUE), 0)
    A_blk <- stats::setNames(rep(NA_real_, length(blocks)), blocks)
    for(b in blocks){
      i <- okc & blk[p1] %in% b
      r <- match(b, est$block)
      est$cells_ok[r] <- sum(i)
      if(sum(i) >= min_block_cells){
        A_blk[b] <- max(stats::median(A1[i], na.rm = TRUE), 0)
      }else{
        A_blk[b] <- A_pool
        est$pooled[r] <- TRUE
      }
    }
    rm(f1)
  }
  est$rho_b <- as.numeric(rho_blk[est$block]); est$A_b <- as.numeric(A_blk[est$block])
  if(any(!is.finite(est$A_b)) || any(!is.finite(est$phi_b)) || !is.finite(A_pool) || !is.finite(phi_pool)){
    stop('cell_block_model: a block constant could not be estimated (A_b or phi_b is not finite)')
  }

  # ---- pass 2: every cell with the fixed constants ---------------------------------------------------------
  par2 <- function(j) list(mode = 'fixed', rho_b = NA_real_, A = if(is.na(blk[j])) A_pool else A_blk[[blk[j]]],
                           phi_b = phi_of(j), hh = hh[j])
  p2 <- which(has_seg)
  fits <- vector('list', n)
  fits[p2] <- run(p2, function(j) fit_one(j, par2(j)))
  get <- function(what) vapply(fits, function(f) if(is.null(f)) NA_real_ else as.numeric(f[[what]]), numeric(1))
  rho <- get('rho')
  status <- vapply(fits, block_status, '', min_posterior = min_posterior, max_low_state = max_low_state)
  called <- is.finite(rho)

  # per-cell components and the segment table
  Ds <- if('overlap_D_sig' %in% an) asy('overlap_D_sig') else NULL
  Db <- if('overlap_D_bg' %in% an) asy('overlap_D_bg') else NULL
  Lb <- if(all(c('start', 'end') %in% names(rd_all))) as.numeric(rd_all$end - rd_all$start + 1)[idx] else rep(NA_real_, length(idx))
  ids <- calib_ids(sbird_sce)
  f_amb <- f_hop <- misfit <- rep(NA_real_, n)
  seg_tab <- vector('list', n)
  for(j in p2){
    f <- fits[[j]]; sg <- segs[[j]]; p <- par2(j)
    pos <- attr(sg, 'bins'); bs <- attr(sg, 'bin_segment')
    w <- sg$E / sum(sg$E)
    fa <- p$phi_b * sg$qa; fh <- f$ploidy * p$hh * sg$qd
    mu <- block_mu(f$k, f$ploidy, sg, g[j], p)
    V <- count_od * mu + (rate_sd * mu)^2
    f_amb[j] <- sum(w * fa); f_hop[j] <- sum(w * fh); misfit[j] <- sum(sg$C) / sum(mu) - 1
    s2 <- dex <- rep(NA_real_, nrow(sg))
    if(!is.null(Ds) && !is.null(Db)){
      Nj <- N[pos, j]
      S2 <- Nj * (Nj - 1) / Lb[pos]
      Dex <- Ds[pos, j] - 3 / 26 * Db[pos, j]
      oka <- used_i[pos] & is.finite(S2) & is.finite(Dex)
      s2 <- as.numeric(tapply(ifelse(oka, S2, 0), bs, sum))
      dex <- as.numeric(tapply(ifelse(oka, Dex, 0), bs, sum))
    }
    rg <- sg$C / (g[j] * sg$E)
    seg_tab[[j]] <- data.frame(cell = ids[j], segment = seq_len(nrow(sg)),
                               row_first = idx[as.numeric(tapply(pos, bs, min))], row_last = idx[as.numeric(tapply(pos, bs, max))],
                               n = sg$n, k = f$k, depth_cn = sg$d / f$rho, C = sg$C, E = sg$E, mu = mu,
                               z = (sg$C - mu) / sqrt(V), f = fa + fh, ovl = block_inv_k(rg, p$A, fa + fh),
                               ovl_raw = block_inv_k(rg), adj_s2 = s2, adj_dex = dex, stringsAsFactors = FALSE)
  }
  seg_tab <- if(length(p2)) as.data.frame(data.table::rbindlist(seg_tab[p2]), stringsAsFactors = FALSE) else NULL

  # ---- outputs ---------------------------------------------------------------------------------------------
  A_used <- vapply(seq_len(n), function(j) if(is.na(blk[j])) A_pool else A_blk[[blk[j]]], numeric(1))
  phi_used <- vapply(seq_len(n), function(j) phi_of(j), numeric(1))
  pooled_used <- is.na(blk) | est$pooled[match(blk, est$block)] %in% TRUE
  sbird_sce$A_cell <- ifelse(called, A_used, NA_real_)
  sbird_sce$A_cell_se <- rep(NA_real_, n)
  sbird_sce$A_prior <- rep(NA_real_, n)
  sbird_sce$A_prior_sd <- rep(NA_real_, n)
  sbird_sce$scale_k <- get('scale_k')
  sbird_sce$scale_ploidy <- get('ploidy')
  sbird_sce$scale_rpcn <- rho
  sbird_sce$scale_posterior <- get('posterior')
  sbird_sce$A_states <- get('n_states')
  sbird_sce$A_min_state <- get('min_state')
  sbird_sce$A_status <- status
  sbird_sce$block_id <- blk
  sbird_sce$block_A <- A_used
  sbird_sce$block_phi <- phi_used
  sbird_sce$block_h <- h
  sbird_sce$block_pooled <- pooled_used
  sbird_sce$block_deep <- seq_len(n) %in% p1_ref
  sbird_sce$f_ambient <- f_amb
  sbird_sce$f_hopping <- f_hop
  sbird_sce$scale_lead <- get('lead')
  sbird_sce$scale_lead_depth <- get('lead_depth')
  sbird_sce$scale_lead_overlap <- get('lead_ovl')
  sbird_sce$overlap_misfit <- misfit
  sbird_sce$qc_low_depth <- ifelse(called, frags < deep_fragments, NA)
  sbird_sce$block_fragments <- frags

  # copy numbers of all bins (chrX and chrY included) with the chosen scale, as cell_excess_A
  S_all <- as.matrix(SummarizedExperiment::assay(sbird_sce, 'segmented'))
  copy_A <- round(sweep(S_all, 2, rho, '/'))
  fit_chr <- unit_all %in% unique(unit_all[idx])
  for(j in which(called)){
    kj <- fits[[j]]$k[attr(segs[[j]], 'bin_segment')]
    rows <- idx[attr(segs[[j]], 'bins')]
    copy_A[rows[kj >= 1], j] <- kj[kj >= 1]
    v <- S_all[, j]; v[!is.finite(v)] <- -seq_len(sum(!is.finite(v)))
    rid <- cumsum(c(TRUE, diff(v) != 0 | unit_all[-1] != unit_all[-length(unit_all)]))
    run_k <- rep(NA_real_, max(rid)); ok <- kj >= 1
    run_k[rid[rows[ok]]] <- kj[ok]
    out <- setdiff(which(fit_chr & is.finite(run_k[rid])), rows[ok])
    copy_A[out, j] <- run_k[rid[out]]
  }
  # no call on the excluded short arms and (1.21.1) on the bins that QDNAseq filtered
  copy_A <- na_uncalled_bins(sbird_sce, copy_A)
  SummarizedExperiment::assay(sbird_sce, 'copy_A', withDimnames = FALSE) <- copy_A

  # the columns of overlap_adjacency_qc describe the segments of an earlier fit
  for(v in BLOCK_QC_COLUMNS){
    if(v %in% names(SummarizedExperiment::colData(sbird_sce))) SummarizedExperiment::colData(sbird_sce)[[v]] <- NULL
  }
  md <- S4Vectors::metadata(sbird_sce)
  # every earlier fit goes (after cbind() an object can hold several elements of the same name)
  if(length(md)) md <- md[!(names(md) %in% c('block_model', 'overlap_adjacency_qc'))]
  md$block_model <- list(
    constants = est, profile = prof, segments = seg_tab,
    pooled = list(rho = rho_pool, A = A_pool, phi = phi_pool),
    settings = list(depth_sd = depth_sd, depth_sd_deep = if(is.null(depth_sd_deep)) depth_sd else depth_sd_deep,
                    min_fragments = min_fragments, deep_fragments = deep_fragments,
                    phi_grid = phi_grid, min_block_cells = min_block_cells, states_max = states_max,
                    count_od = count_od, rate_sd = rate_sd, min_posterior = min_posterior,
                    max_low_state = max_low_state, min_bin_fraction = min_bin_fraction,
                    min_segment_bins = min_segment_bins, expectation = expectation, n_boot = n_boot, seed = seed,
                    A = if(fixed_A) 'fixed' else 'crossings', phi_b = if(fixed_phi) 'fixed' else 'profile',
                    hopping = !all(h == 0), donor_profile = if(is.null(donor_profile)) 'sample' else if(is.matrix(donor_profile)) 'per cell' else 'given',
                    s_phase = sp$found, block = if(is.null(block)) NA_character_ else block,
                    hop_scale = hop_scale, n_cells = n, cells_deep = length(p1_ref), cells_called = sum(called)))
  S4Vectors::metadata(sbird_sce) <- md
  sbird_sce
}
