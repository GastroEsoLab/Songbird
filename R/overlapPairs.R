# All-pairs overlap counting and its expected value.
#
# For every fragment R of a cell (the reference), C_R counts the other fragments T that cover R's start x,
# with T starting more than `nse` bp before x. Fragments of the same copy never overlap (Tn5 cuts one molecule
# into separate pieces, and the 9-10 bp target-site duplication is trimmed by load.preprocess.bed), so only
# fragments of the other k - 1 copies can do this. With a start density pi_b(s) inside bin b (sums to 1):
#   P(T covers x) = Pi(x - nse - 1) - Pi(x - L_T),   Pi = cumulative of pi_b
#   E[C_b] = (k - 1)/k * sum_{R in b} sum_{T in b, T != R} [Pi(x_R - nse - 1) - Pi(x_R - L_T)]
# The functions below return E without the factor (k - 1)/k, so that sum(C)/sum(E) estimates (k - 1)/k.
# The density pi_b is piecewise constant on 50 bp tiles and comes from the run's other cells:
#   panel : pooled fragment starts of all other cells (leave-one-out)
#   mask  : 1 on tiles with >= 1 pooled start of the other cells (data-driven mappable length), else 0
# Coordinates follow load.preprocess.bed: 0-based Start, End trimmed by tag_overlap, Length = End - Start.

TILE_BP <- 50L

#' overlap_fragments
#'
#' Selects the fragments used for all-pairs overlap counting: \code{nse + 1 < Length < max_length}, and not
#' within \code{max_length + nse + 1} bp of the chromosome start.
#'
#' @param bed fragments as returned by \code{load.preprocess.bed} (Chr, Start, End, Length, and Strandedness
#'   if available)
#' @param max_length fragments must be shorter than this (the cell's cap, usually its 99th percentile)
#' @param nse near-start exclusion (bp)
#'
#' @return a data.table with Chr, Start and Length (and Strandedness if \code{bed} has it), sorted by Chr and
#'   Start
#' @noRd
overlap_fragments <- function(bed, max_length, nse = 10L){
  keep <- bed$Length > nse + 1 & bed$Length < max_length & bed$Start > max_length + nse + 1
  keep[is.na(keep)] <- FALSE
  cols <- intersect(c('Chr', 'Start', 'Length', 'Strandedness'), names(bed))
  frag <- bed[keep, cols, with = FALSE]
  frag[, Start := as.integer(Start)]
  frag[, Length := as.integer(Length)]
  setorder(frag, Chr, Start)
  frag
}

#' count_fragment_pairs
#'
#' All-pairs overlap counts per bin: for each reference fragment, the number of other fragments that cover
#' its start and start more than \code{nse} bp before it. Each overlapping pair is counted once, with the
#' downstream fragment as the reference.
#'
#' @param frag fragments from \code{overlap_fragments}
#' @param bin_size bin size (bp); fragments are assigned to bins by their start
#' @param nse near-start exclusion (bp)
#'
#' @return a data.table with Chr, bin (1-based index along the chromosome), N (references), C (overlap
#'   count) and S (sum of Length - nse - 1)
#' @noRd
count_fragment_pairs <- function(frag, bin_size, nse = 10L){
  if(nrow(frag) == 0){
    return(data.table(Chr = character(0), bin = integer(0), N = integer(0), C = integer(0), S = numeric(0)))
  }
  frag[, {
    covered <- IRanges::countOverlaps(IRanges::IRanges(Start, width = 1L),
                                      IRanges::IRanges(Start + nse + 1L, Start + Length - 1L))
    data.table(bin = as.integer(Start %/% bin_size) + 1L, C = covered, S = Length - nse - 1)[
      , .(N = .N, C = sum(C), S = sum(S)), by = bin]
  }, by = Chr]
}

#' count_adjacency
#'
#' Counts same-molecule neighbours per bin. Adjacent fragments of one DNA molecule share the Tn5 target-site
#' duplication: the untrimmed end of the upstream fragment A lies 9 bp after the start of fragment B (8-10 bp
#' with alignment jitter), and their orientations (R1/R2 strand strings) differ, because both transposon ends of
#' one insertion carry the same adaptor. Pairs at larger d (15-40 bp) are a flat background of unrelated
#' fragments.
#'
#' @param frag fragments from \code{overlap_fragments} (needs Strandedness; End is trimmed by \code{tag})
#' @param bin_size bin size (bp); pairs are assigned to the bin of B's start
#' @param tag the \code{tag_overlap} trimmed from fragment ends by \code{load.preprocess.bed}
#' @param d_sig offsets (bp) that count as same-molecule neighbours
#' @param d_bg offsets (bp) used as background
#'
#' @return a data.table with Chr, bin, D_sig (opposite-orientation pairs at \code{d_sig}) and D_bg
#'   (opposite-orientation pairs at \code{d_bg}); an empty table if \code{frag} has no Strandedness
#' @noRd
count_adjacency <- function(frag, bin_size, tag = 10L, d_sig = 8:10, d_bg = 15:40){
  empty <- data.table(Chr = character(0), bin = integer(0), D_sig = integer(0), D_bg = integer(0))
  if(nrow(frag) < 2 || !('Strandedness' %in% names(frag))){
    return(empty)
  }
  dmin <- min(c(d_sig, d_bg))
  dmax <- max(c(d_sig, d_bg))
  out <- frag[, {
    A <- data.table(p1 = Start + Length + tag, p2 = Start + Length + tag, sA = Strandedness, startA = Start)
    B <- data.table(lo = Start + dmin, hi = Start + dmax, sB = Strandedness, startB = Start)
    setkey(B, lo, hi)
    m <- foverlaps(A, B, by.x = c('p1', 'p2'), type = 'within', nomatch = NULL)
    m <- m[startA < startB & sA != sB]
    m[, d := p1 - startB]
    m[, .(D_sig = sum(d %in% d_sig), D_bg = sum(d %in% d_bg)), by = .(bin = as.integer(startB %/% bin_size) + 1L)]
  }, by = Chr]
  if(nrow(out) == 0) empty else out
}

#' start_tile_counts
#'
#' Counts fragment starts per 50 bp tile.
#'
#' @param frag fragments from \code{overlap_fragments}
#'
#' @return a data.table with Chr, tile (1-based tile index along the chromosome) and n
#' @noRd
start_tile_counts <- function(frag){
  frag[, .(Chr, tile = Start %/% TILE_BP + 1L)][, .(n = .N), by = .(Chr, tile)]
}

#' new_start_pool
#'
#' @return an empty pool of fragment starts per tile: an environment with one integer vector per chromosome
#' @noRd
new_start_pool <- function(){
  new.env(parent = emptyenv())
}

#' pool_add
#'
#' Adds one cell's start-tile counts to the run-level pool (in place).
#'
#' @param pool a pool from \code{new_start_pool}
#' @param tiles output of \code{start_tile_counts}, or NULL
#'
#' @return the pool, invisibly
#' @noRd
pool_add <- function(pool, tiles){
  if(is.null(tiles) || nrow(tiles) == 0){
    return(invisible(pool))
  }
  for(tt in split(tiles, by = 'Chr')){
    ch <- tt$Chr[1]
    m <- max(tt$tile)
    p <- if(exists(ch, envir = pool, inherits = FALSE)) get(ch, envir = pool) else integer(0)
    if(length(p) < m){
      p <- c(p, integer(m - length(p)))
    }
    p[tt$tile] <- p[tt$tile] + as.integer(tt$n)
    assign(ch, p, envir = pool)
  }
  invisible(pool)
}

#' expected_pairs
#'
#' Expected all-pairs overlap counts per bin, without the copy-number factor (k - 1)/k, for two start
#' densities taken from the run's other cells: the pooled starts (\code{E_panel}) and the tiles with any
#' pooled start (\code{E_mask}). The cell's own starts are subtracted from the pool first. Targets are grouped
#' into length classes and evaluated at the class mean length.
#'
#' @param frag the cell's fragments from \code{overlap_fragments}
#' @param pool the run-level pool (\code{new_start_pool}, \code{pool_add}), including this cell
#' @param bin_size bin size (bp), a multiple of 50
#' @param nse near-start exclusion (bp)
#' @param n_len_cls number of fragment-length classes
#'
#' @return a data.table with Chr, bin, E_panel and E_mask for every bin with at least one reference; E is NA
#'   where the other cells have no starts in the bin
#' @noRd
expected_pairs <- function(frag, pool, bin_size, nse = 10L, n_len_cls = 48L){
  empty <- data.table(Chr = character(0), bin = integer(0), E_panel = numeric(0), E_mask = numeric(0))
  if(nrow(frag) < 2){
    return(empty)
  }
  tpb <- as.integer(bin_size %/% TILE_BP)

  # Length classes (quantiles of the cell's fragment lengths) and their mean lengths
  q <- unique(stats::quantile(frag$Length, seq(0, 1, length.out = n_len_cls + 1), names = FALSE))
  if(length(q) < 2){
    q <- c(q[1] - 0.5, q[1] + 0.5)
  }
  lcl <- findInterval(frag$Length, q, rightmost.closed = TRUE, all.inside = TRUE)
  ncls <- length(q) - 1L
  mt <- tapply(frag$Length, factor(lcl, levels = seq_len(ncls)), mean)
  lbar <- ifelse(is.na(mt), (q[-1] + q[-length(q)]) / 2, mt)

  out <- lapply(split(seq_len(nrow(frag)), frag$Chr), function(ii){
    ch <- frag$Chr[ii[1]]
    x <- frag$Start[ii]
    lc <- lcl[ii]
    t1 <- x %/% TILE_BP + 1L
    b1 <- as.integer(x %/% bin_size) + 1L
    nb <- max(b1)
    nt <- nb * tpb

    # Leave-one-out density on the tiles of bins 1..nb
    p <- if(exists(ch, envir = pool, inherits = FALSE)) get(ch, envir = pool) else integer(0)
    p <- c(p, integer(max(0L, nt - length(p))))[seq_len(nt)]
    other <- pmax(p - tabulate(t1, nt), 0L)

    Nb <- tabulate(b1, nb)
    nlc <- matrix(tabulate((b1 - 1L) * ncls + lc, nb * ncls), nb, ncls, byrow = TRUE)
    res <- data.table(Chr = ch, bin = seq_len(nb))
    for(model in c('E_panel', 'E_mask')){
      w <- if(model == 'E_panel') as.numeric(other) else as.numeric(other > 0L)
      CC <- c(0, cumsum(w))
      Z <- colSums(matrix(w, tpb))
      # Pi(y): density mass of positions <= y, linear within each tile
      Pi <- function(y){
        t <- y %/% TILE_BP
        CC[t + 1] + w[t + 1] * (y - t * TILE_BP + 1) / TILE_BP
      }
      acc <- (Nb[b1] - 1) * Pi(x - nse - 1) + Pi(x - lbar[lc])
      for(cc in seq_len(ncls)){
        acc <- acc - nlc[b1, cc] * Pi(x - lbar[cc])
      }
      e <- numeric(nb)
      rs <- rowsum(acc / Z[b1], b1)
      e[as.integer(rownames(rs))] <- rs[, 1]
      e[Z == 0] <- NA_real_
      set(res, j = model, value = e)
    }
    res[Nb > 0]
  })
  out <- rbindlist(out)
  if(nrow(out) == 0) empty else out
}

#' add_overlap_expectations
#'
#' Second pass of \code{process.batch}: re-reads each cell's bedpe, computes its expected all-pairs counts
#' from the run-level pool (\code{expected_pairs}), and adds per-bin columns to the cell's bin table:
#' overlap_N, overlap_C, overlap_E_panel and overlap_E_mask. Bins without references get N = C = E = 0.
#'
#' @param res list of per-cell bin tables from \code{process.cell}, with the "overlap" attribute
#' @param bedpes paths to the bedpe files, in the order of \code{res}
#' @param pool the run-level start pool
#' @param bin_size bin size (bp)
#' @param tag_overlap,dup_window as passed to \code{load.preprocess.bed}
#' @param nse near-start exclusion (bp)
#' @param n_cpu number of cores
#'
#' @return \code{res} with the overlap columns added
#' @noRd
add_overlap_expectations <- function(res, bedpes, pool, bin_size, tag_overlap, dup_window, nse, n_cpu){
  has_pairs <- vapply(res, function(x) is.data.frame(x) && !is.null(attr(x, 'overlap')$pairs), logical(1))
  ex <- parallel::mclapply(seq_along(res), function(i){
    if(!has_pairs[i] || sum(has_pairs) < 2){
      return(NULL)
    }
    ov <- attr(res[[i]], 'overlap')
    bed <- load.preprocess.bed(bedpes[i], tag_overlap, dup_window)
    expected_pairs(overlap_fragments(bed, ov$max_length, nse), pool, bin_size, nse)
  }, mc.cores = n_cpu)

  for(i in which(vapply(res, is.data.frame, logical(1)))){
    x <- res[[i]]
    if(!has_pairs[i]){
      # no bedpe or too few fragments: the columns exist so that all cells line up in create_sce()
      x$overlap_N <- NA_real_; x$overlap_C <- NA_real_
      x$overlap_E_panel <- NA_real_; x$overlap_E_mask <- NA_real_
      x$overlap_D_sig <- NA_real_; x$overlap_D_bg <- NA_real_
      res[[i]] <- x
      next
    }
    key <- paste0('chr', x$chromosome, '_', (x$start - 1) %/% bin_size + 1)
    pr <- attr(x, 'overlap')$pairs
    m <- match(key, paste0(pr$Chr, '_', pr$bin))
    x$overlap_N <- ifelse(is.na(m), 0, pr$N[m])
    x$overlap_C <- ifelse(is.na(m), 0, pr$C[m])
    has_adj <- all(c('D_sig', 'D_bg') %in% names(pr))
    x$overlap_D_sig <- if(has_adj) ifelse(is.na(m), 0, pr$D_sig[m]) else NA_real_
    x$overlap_D_bg <- if(has_adj) ifelse(is.na(m), 0, pr$D_bg[m]) else NA_real_
    if(is.data.frame(ex[[i]])){
      me <- match(key, paste0(ex[[i]]$Chr, '_', ex[[i]]$bin))
      x$overlap_E_panel <- ifelse(x$overlap_N == 0, 0, ex[[i]]$E_panel[me])
      x$overlap_E_mask <- ifelse(x$overlap_N == 0, 0, ex[[i]]$E_mask[me])
    }else{
      x$overlap_E_panel <- NA_real_
      x$overlap_E_mask <- NA_real_
    }
    attr(x, 'overlap') <- attr(res[[i]], 'overlap')
    res[[i]] <- x
  }
  res
}

#' summarise_overlap
#'
#' Per-cell overlap ratio r = sum(C) / sum(E) over the autosomal bins of \code{overlap_bin_set} with a finite
#' expectation, for both expectations, and the pooled overlap ploidy 1/(1 - r). Uncalibrated, and weighted by
#' fragments (high-copy regions count more): a quick summary written by \code{process.batch} (and again after
#' \code{mask_overlap_hotspots} and \code{annotate_arms}), not the ploidy that makes the calls.
#'
#' @param sbird_sce songbird object with the overlap assays
#' @param expectation 'panel' or 'mask': the expectation used for \code{overlap_ploidy}
#'
#' @return the songbird object with overlap_r_panel, overlap_r_mask and overlap_ploidy in colData
#' @noRd
summarise_overlap <- function(sbird_sce, expectation = 'panel'){
  rd <- SummarizedExperiment::rowData(sbird_sce)
  sel <- rd$overlap_bin_set %in% TRUE & !(as.character(rd$chr) %in% c('X', 'Y', 'MT', 'chrX', 'chrY', 'chrM'))
  C <- SummarizedExperiment::assay(sbird_sce, 'overlap_C')[sel, , drop = FALSE]
  for(model in c('panel', 'mask')){
    E <- SummarizedExperiment::assay(sbird_sce, paste0('overlap_E_', model))[sel, , drop = FALSE]
    ok <- is.finite(E) & is.finite(C)
    r <- colSums(C * ok, na.rm = TRUE) / colSums(ifelse(ok, E, 0))
    r[!is.finite(r)] <- NA_real_
    SummarizedExperiment::colData(sbird_sce)[[paste0('overlap_r_', model)]] <- r
  }
  r <- SummarizedExperiment::colData(sbird_sce)[[paste0('overlap_r_', expectation)]]
  sbird_sce$overlap_ploidy <- ifelse(is.finite(r) & r < 1, 1 / (1 - r), ifelse(is.finite(r), Inf, NA_real_))
  sbird_sce
}
