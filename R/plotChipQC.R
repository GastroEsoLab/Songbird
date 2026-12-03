# Chip QC heatmaps (1.8.0): one 72 x 72 chip map per per-cell value, experiments outlined, plus the
# neighbour-pair and distance-kernel pages of the chip contamination fit (fit_chip_contamination).
# ggplot2 only: the log scale, squish and breaks are done here, without the scales package.

# colours of the chip maps
CHIP_BLUE <- c('#cde2fb', '#9ec5f4', '#6da7ec', '#3987e5', '#256abf', '#184f95', '#0d366b')
CHIP_INK <- '#0b0b0b'; CHIP_INK2 <- '#52514e'; CHIP_MUTED <- '#898781'
CHIP_EMPTY <- '#f0efec'; CHIP_NOVAL <- '#c3c2b7'; CHIP_SURFACE <- '#fcfcfb'; CHIP_WELL <- '#e1e0d9'
CHIP_CLASS <- c(pass = '#1baf7a', warn = '#fab219', fail = '#d03b3b')
CHIP_LOGICAL <- c(`TRUE` = '#eb6834', `FALSE` = '#cde2fb')

# values plotted by default (if present), and their page titles
CHIP_VALUES <- c(contam_line = 'Line exchange (hopping floor + local exchange)',
                 contam_hop = 'Index hopping (distance-free floor)',
                 contam_local = 'Local exchange with nearby row / column mates',
                 contam_noindex = 'Exchange with diagonal neighbours (no shared index)',
                 contam_total = 'Total twin contamination',
                 s_phase = 'S phase',
                 qc_class = 'Per-cell QC class (cell_qc_score)',
                 wc_K = 'Whole-cell overlap copies K',
                 flat_share = 'Flat share of the read-depth segmentation',
                 overlap_fragments = 'Fragments in the overlap HMM bins')

chip_is_sce <- function(x) methods::is(x, 'SummarizedExperiment')

#' chip_table
#'
#' One row per cell of one songbird object or a list of them (e.g. all experiments of a chip), with the cell's
#' chip position and its colData, for \code{plot_chip_qc} or other chip-level summaries.
#'
#' @param x a songbird object, or a (named) list of them
#' @param experiment experiment label: one value, or one per object. NULL uses the list names; for objects
#'   without a name, the colData column \code{experiment} if there is one, else NA.
#'
#' @return a data.frame with \code{experiment}, \code{cell_id} (column names), \code{chip_row} and
#'   \code{chip_column} (colData \code{chip_row} / \code{chip_column} where present and not NA, else read from the
#'   \code{-R##-C##} suffix of the cell ID by \code{well_position}), and every other colData column that is an
#'   atomic vector (factors become character; list, matrix and S4 columns are dropped). Columns missing in some
#'   objects are NA there. Stops if a cell ID occurs more than once.
#'
#' @examples
#' sce <- SingleCellExperiment::SingleCellExperiment(
#'   colData = S4Vectors::DataFrame(s_phase = c(FALSE, TRUE),
#'                                  row.names = c("cellA-R03-C05", "cellB-R03-C06")))
#' chip_table(list(sample1 = sce))
#' @export
chip_table <- function(x, experiment = NULL){
  objs <- if(chip_is_sce(x)) list(x) else x
  if(!is.list(objs) || length(objs) == 0 || !all(vapply(objs, chip_is_sce, logical(1)))){
    stop('chip_table needs a songbird object or a list of them')
  }
  n_obj <- length(objs)
  if(!is.null(experiment)){
    if(!length(experiment) %in% c(1, n_obj)) stop('experiment must have one value, or one per object')
    experiment <- rep_len(as.character(experiment), n_obj)
  }else{
    nm <- names(objs)
    experiment <- if(is.null(nm)) rep(NA_character_, n_obj) else ifelse(nzchar(nm), nm, NA_character_)
  }
  reserved <- c('experiment', 'cell_id', 'chip_row', 'chip_column')
  tabs <- lapply(seq_len(n_obj), function(i){
    sce <- objs[[i]]
    cd <- SummarizedExperiment::colData(sce)
    nc <- ncol(sce)
    ids <- colnames(sce)
    if(is.null(ids)){
      if(!'cell_id' %in% names(cd)) stop('chip_table: object ', i, ' has no column names (cell IDs)')
      ids <- as.character(cd$cell_id)
    }
    ex <- experiment[i]
    if(is.na(ex) && 'experiment' %in% names(cd)) ex <- as.character(cd$experiment) else ex <- rep(ex, nc)
    pos <- well_position(ids)
    take <- function(v, alt){
      out <- if(v %in% names(cd)) suppressWarnings(as.integer(cd[[v]])) else rep(NA_integer_, nc)
      out[is.na(out)] <- alt[is.na(out)]
      out
    }
    out <- data.frame(experiment = ex, cell_id = ids, chip_row = take('chip_row', pos$row),
                      chip_column = take('chip_column', pos$column), stringsAsFactors = FALSE)
    for(v in setdiff(names(cd), reserved)){
      col <- cd[[v]]
      if(!is.atomic(col) || !is.null(dim(col)) || length(col) != nc) next
      if(is.factor(col)) col <- as.character(col)
      out[[v]] <- col
    }
    out
  })
  res <- as.data.frame(data.table::rbindlist(tabs, fill = TRUE), stringsAsFactors = FALSE)
  dup <- duplicated(res$cell_id)
  if(any(dup)){
    obj <- rep(seq_len(n_obj), vapply(tabs, nrow, integer(1)))
    first <- which(res$cell_id == res$cell_id[which(dup)[1]])
    stop(sprintf('chip_table: %d cell ID(s) occur more than once (the first in object(s) %s)',
                 length(unique(res$cell_id[dup])), paste(unique(obj[first]), collapse = ' and ')))
  }
  rownames(res) <- NULL
  res
}

# chip table with integer chip_row / chip_column from a data.frame, a songbird object or a list of them
chip_positions <- function(x){
  if(chip_is_sce(x) || (is.list(x) && !is.data.frame(x))) x <- chip_table(x)
  if(!is.data.frame(x)) stop('x must be a data.frame from chip_table(), a songbird object or a list of them')
  d <- as.data.frame(x, stringsAsFactors = FALSE)
  if(!all(c('chip_row', 'chip_column') %in% names(d))){
    if(all(c('row', 'column') %in% names(d))){
      d$chip_row <- d$row; d$chip_column <- d$column
    }else if('cell_id' %in% names(d)){
      pos <- well_position(d$cell_id)
      d$chip_row <- pos$row; d$chip_column <- pos$column
    }else{
      stop('x needs columns chip_row and chip_column (or row and column, or cell_id)')
    }
  }
  d$chip_row <- suppressWarnings(as.integer(d$chip_row))
  d$chip_column <- suppressWarnings(as.integer(d$chip_column))
  miss <- is.na(d$chip_row) | is.na(d$chip_column)
  if(any(miss)) message('plot_chip_qc: ', sum(miss), ' cell(s) without a chip position left out')
  d <- d[!miss, , drop = FALSE]
  if(nrow(d) == 0) stop('plot_chip_qc: no cell has a chip position')
  dpos <- duplicated(d[, c('chip_row', 'chip_column')], fromLast = TRUE)
  if(any(dpos)) warning('plot_chip_qc: ', sum(dpos), ' well position(s) hold more than one cell; the last is drawn')
  d
}

# squish into a range (own version of scales::squish); NA stays NA, +-Inf go to the ends
chip_squish <- function(x, range){
  x[!is.na(x) & x < range[1]] <- range[1]
  x[!is.na(x) & x > range[2]] <- range[2]
  x
}

# breaks for a log scale: 1-2-5, 1-3 or 1 x powers of 10 inside the limits (positive, lower < upper), at most `n`
chip_log_breaks <- function(lim, n = 9){
  if(length(lim) != 2 || !all(is.finite(lim)) || lim[1] <= 0 || lim[1] >= lim[2]){
    stop('chip_log_breaks: limits must be two finite positive numbers, the lower one first')
  }
  lo <- floor(log10(lim[1])); hi <- ceiling(log10(lim[2]))
  b <- numeric(0)
  for(m in list(c(1, 2, 5), c(1, 3), 1)){
    b <- sort(as.vector(outer(m, 10^(lo:hi))))
    b <- b[b >= lim[1] * (1 - 1e-9) & b <= lim[2] * (1 + 1e-9)]
    if(length(b) <= n) break
  }
  if(length(b) < 2) b <- signif(exp(seq(log(lim[1]), log(lim[2]), length.out = 3)), 2)
  b
}

chip_labels <- function(b){
  vapply(b, function(v) format(v, scientific = FALSE, trim = TRUE, drop0trailing = TRUE, big.mark = ','), character(1))
}

chip_theme <- function(){
  ggplot2::theme_minimal(base_size = 9) +
    ggplot2::theme(panel.grid = ggplot2::element_blank(),
                   plot.background = ggplot2::element_rect(fill = CHIP_SURFACE, colour = NA),
                   axis.text = ggplot2::element_text(colour = CHIP_MUTED, size = 7),
                   axis.title = ggplot2::element_text(colour = CHIP_INK2, size = 8),
                   plot.title = ggplot2::element_text(colour = CHIP_INK, face = 'bold', size = 11),
                   plot.subtitle = ggplot2::element_text(colour = CHIP_INK2, size = 8.5),
                   plot.caption = ggplot2::element_text(colour = CHIP_MUTED, size = 7, hjust = 0),
                   legend.title = ggplot2::element_text(colour = CHIP_INK2, size = 8),
                   legend.text = ggplot2::element_text(colour = CHIP_INK2, size = 7),
                   plot.margin = ggplot2::margin(10, 12, 8, 12))
}

# layers of an empty chip: the pale background of the window (first element), axes with row 1 at the top,
# fixed aspect, titles and theme
chip_base <- function(win, title, subtitle, caption){
  bg <- expand.grid(chip_row = seq(win$rows[1], win$rows[2]), chip_column = seq(win$cols[1], win$cols[2]))
  xr <- win$cols + c(-0.5, 0.5); yr <- win$rows + c(-0.5, 0.5)
  list(
    ggplot2::geom_tile(data = bg, ggplot2::aes(chip_column, chip_row), fill = CHIP_EMPTY, width = 0.9, height = 0.9),
    ggplot2::scale_y_reverse(breaks = c(1, seq(6, win$nr, 6)), expand = c(0, 0), position = 'right'),
    ggplot2::scale_x_continuous(breaks = c(1, seq(6, win$nc, 6)), expand = c(0, 0), position = 'top'),
    ggplot2::coord_fixed(xlim = xr, ylim = rev(yr), clip = 'off'),
    ggplot2::labs(title = title, subtitle = subtitle, caption = caption, x = NULL, y = NULL),
    chip_theme()
  )
}

chip_blocks_layer <- function(blocks){
  if(is.null(blocks) || nrow(blocks) == 0) return(list())
  list(
    ggplot2::geom_rect(data = blocks, ggplot2::aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
                       inherit.aes = FALSE, fill = NA, colour = CHIP_INK2, linewidth = 0.35),
    ggplot2::geom_text(data = blocks, ggplot2::aes(x = lx, y = ly, label = label, vjust = vj), inherit.aes = FALSE,
                       hjust = 0, size = 2.3, colour = CHIP_INK2)
  )
}

# experiment boxes (bounding box of each experiment's wells, clipped to the window) and label positions:
# above the box if the row above is free of other wells, else below, else inside the top edge
chip_blocks <- function(d, experiment_col, win){
  if(is.null(experiment_col) || !experiment_col %in% names(d)) return(NULL)
  ex <- as.character(d[[experiment_col]])
  ok <- !is.na(ex)
  if(!any(ok)) return(NULL)
  b <- do.call(rbind, lapply(split(which(ok), ex[ok]), function(i){
    data.frame(label = ex[i[1]], r0 = min(d$chip_row[i]), r1 = max(d$chip_row[i]),
               c0 = min(d$chip_column[i]), c1 = max(d$chip_column[i]), stringsAsFactors = FALSE)
  }))
  b$r0 <- pmax(b$r0, win$rows[1]); b$r1 <- pmin(b$r1, win$rows[2])
  b$c0 <- pmax(b$c0, win$cols[1]); b$c1 <- pmin(b$c1, win$cols[2])
  b <- b[b$r0 <= b$r1 & b$c0 <= b$c1, , drop = FALSE]
  if(nrow(b) == 0) return(NULL)
  occupied <- function(r, c0, c1) any(d$chip_row == r & d$chip_column >= c0 & d$chip_column <= c1)
  b$ly <- b$r0 - 0.4; b$vj <- 1                                           # default: inside, under the top edge
  for(i in seq_len(nrow(b))){
    if(b$r0[i] - 1 >= win$rows[1] && !occupied(b$r0[i] - 1, b$c0[i], b$c1[i])){
      b$ly[i] <- b$r0[i] - 0.6; b$vj[i] <- 0                              # above the box
    }else if(b$r1[i] + 1 <= win$rows[2] && !occupied(b$r1[i] + 1, b$c0[i], b$c1[i])){
      b$ly[i] <- b$r1[i] + 0.6; b$vj[i] <- 1                              # below the box
    }
  }
  data.frame(label = b$label, xmin = b$c0 - 0.5, xmax = b$c1 + 0.5, ymin = b$r0 - 0.5, ymax = b$r1 + 0.5,
             lx = b$c0 - 0.4, ly = b$ly, vj = b$vj, stringsAsFactors = FALSE)
}

# is this value a share of the well's fragments (log scale)?
chip_is_share <- function(v) grepl('^contam_', v) & !grepl('^contam_(n|z_.*|mates|scale)$', v)

# limits for one value: a named list entry, a numeric pair for all map values (all = TRUE), or NULL (default).
# Checked: two finite numbers, lower < upper, and lower > 0 on a log scale (shares, neighbour-pair page)
chip_limits <- function(limits, v, log = FALSE, all = TRUE){
  if(is.null(limits)) return(NULL)
  if(is.list(limits)){
    lim <- limits[[v]]
  }else if(is.numeric(limits) && length(limits) == 2){
    lim <- if(all) limits else NULL
  }else{
    stop('plot_chip_qc: limits must be NULL, a numeric pair, or a named list of numeric pairs')
  }
  if(is.null(lim)) return(NULL)
  if(!is.numeric(lim) || length(lim) != 2 || !all(is.finite(lim)) || lim[1] >= lim[2]){
    stop('plot_chip_qc: limits for ', v, ' must be two finite numbers, the lower one first')
  }
  if(log && lim[1] <= 0){
    stop('plot_chip_qc: ', v, ' is drawn on a log scale; its lower limit must be > 0 (e.g. 5e-4 for shares)')
  }
  as.numeric(lim)
}

# one chip map page for value v
chip_map_page <- function(d, v, win, blocks, limits, caption){
  val <- d[[v]]
  title <- if(v %in% names(CHIP_VALUES)) paste0(CHIP_VALUES[[v]], ' (', v, ')') else v
  na_n <- sum(is.na(val))
  base <- chip_base(win, title, NULL, caption)
  if(is.numeric(val)){
    if(chip_is_share(v)){
      lim <- chip_limits(limits, v, log = TRUE)
      if(is.null(lim)) lim <- c(5e-4, 0.2)
      lp <- lim * 100
      x <- val * 100
      x[is.finite(x)] <- pmax(x[is.finite(x)], lp[1])
      d$fill <- log10(chip_squish(x, lp))
      b <- chip_log_breaks(lp)
      scale <- ggplot2::scale_fill_gradientn(colours = CHIP_BLUE, limits = log10(lp), breaks = log10(b),
                                             labels = chip_labels(b), na.value = CHIP_NOVAL, name = '% of fragments')
      sub <- sprintf('Share of each well\'s fragments, log scale; values outside %s-%s%% drawn at the ends. Wells: %d, NA: %d',
                     chip_labels(lp[1]), chip_labels(lp[2]), length(val), na_n)
    }else{
      lim <- chip_limits(limits, v)
      fin <- val[is.finite(val)]
      if(is.null(lim)) lim <- if(length(fin)) range(fin) else c(0, 1)
      if(diff(lim) <= 0) lim <- lim + c(-1, 1) * max(abs(lim[1]) * 0.05, 1e-6)
      d$fill <- chip_squish(as.numeric(val), lim)
      b <- pretty(lim, 5); b <- b[b >= lim[1] & b <= lim[2]]
      scale <- ggplot2::scale_fill_gradientn(colours = CHIP_BLUE, limits = lim, breaks = b, labels = chip_labels(b),
                                             na.value = CHIP_NOVAL, name = v)
      sub <- sprintf('Linear scale %s-%s (values outside drawn at the ends). Wells: %d, NA: %d',
                     chip_labels(signif(lim[1], 3)), chip_labels(signif(lim[2], 3)), length(val), na_n)
    }
  }else{
    if(is.logical(val)){
      lv <- c('TRUE', 'FALSE'); cols <- CHIP_LOGICAL
      val <- ifelse(is.na(val), NA_character_, ifelse(val, 'TRUE', 'FALSE'))
    }else if(identical(v, 'qc_class')){
      lv <- names(CHIP_CLASS); cols <- CHIP_CLASS
      val <- as.character(val)
    }else{
      val <- as.character(val)
      tab <- sort(table(val[!is.na(val)]), decreasing = TRUE)
      if(length(tab) > 12){
        val[!is.na(val) & !val %in% names(tab)[1:11]] <- 'other'
        tab <- sort(table(val[!is.na(val)]), decreasing = TRUE)
      }
      lv <- sort(names(tab))
      if(!length(lv)) lv <- 'none'
      cols <- stats::setNames(grDevices::hcl.colors(max(length(lv), 2), 'Dark 3')[seq_along(lv)], lv)
    }
    val[!is.na(val) & !val %in% lv] <- NA_character_
    d$fill <- factor(val, levels = lv)
    scale <- ggplot2::scale_fill_manual(values = cols, drop = FALSE, na.value = CHIP_NOVAL, name = v)
    sub <- sprintf('Wells: %d; %s; NA (grey): %d', length(val),
                   paste(sprintf('%s: %d', lv, vapply(lv, function(l) sum(val %in% l), integer(1))), collapse = ', '), na_n)
  }
  dd <- d[d$chip_row >= win$rows[1] & d$chip_row <= win$rows[2] &
            d$chip_column >= win$cols[1] & d$chip_column <= win$cols[2], c('chip_row', 'chip_column', 'fill')]
  ggplot2::ggplot() + base[[1]] +
    ggplot2::geom_tile(data = dd, ggplot2::aes(chip_column, chip_row, fill = fill), width = 0.9, height = 0.9) +
    scale + base[-1] + ggplot2::labs(subtitle = sub) + chip_blocks_layer(blocks)
}

# neighbour pairs (pairs_near of the contamination fit) as segments between well centres
chip_pair_page <- function(pairs, d, win, blocks, limits, caption){
  p <- as.data.frame(pairs, stringsAsFactors = FALSE)
  nm <- names(p)
  if(all(c('row_a', 'column_a', 'row_b', 'column_b') %in% nm)){
    q <- data.frame(r1 = p$row_a, c1 = p$column_a, r2 = p$row_b, c2 = p$column_b)
  }else if(all(c('r1', 'c1', 'r2', 'c2') %in% nm)){
    q <- data.frame(r1 = p$r1, c1 = p$c1, r2 = p$r2, c2 = p$c2)
  }else if(all(c('cell_a', 'cell_b') %in% nm)){
    ia <- match(p$cell_a, d$cell_id); ib <- match(p$cell_b, d$cell_id)
    q <- data.frame(r1 = d$chip_row[ia], c1 = d$chip_column[ia], r2 = d$chip_row[ib], c2 = d$chip_column[ib])
  }else{
    message('plot_chip_qc: fit$pairs_near has no well positions (row_a, column_a, row_b, column_b); page skipped')
    return(NULL)
  }
  # the value, and whether it is a share (by its name, not its size): the exchange share above the hopping floor
  # (exchange_share of fit_chip_contamination, or the same formula from E, hop, D, Ma, Mb, na, nb), or else the
  # excess twin count (E = T - chance, which still includes the hopping floor)
  scol <- intersect(c('exchange_share', 'exchange', 'rate'), nm)
  if(length(scol)){
    vname <- scol[1]; share <- TRUE
    q$value <- as.numeric(p[[vname]])
  }else if(all(c('E', 'hop', 'D', 'Ma', 'Mb', 'na', 'nb') %in% nm)){
    vname <- 'exchange_share'; share <- TRUE
    q$value <- (p$E - p$hop) / pmax(p$D, 1) * (p$Ma + p$Mb) / pmax(p$na + p$nb, 1)  # exchange above the floor
  }else if('excess' %in% nm){
    vname <- 'excess'; share <- FALSE
    q$value <- as.numeric(p$excess)
  }else{
    message('plot_chip_qc: fit$pairs_near has no value column (exchange_share, rate or excess); page skipped')
    return(NULL)
  }
  keep <- stats::complete.cases(q[, c('r1', 'c1', 'r2', 'c2')]) & abs(q$r1 - q$r2) + abs(q$c1 - q$c2) == 1
  if('kind' %in% nm) keep <- keep & p$kind %in% 'cell'
  q <- q[keep & pmin(q$r1, q$r2) >= win$rows[1] & pmax(q$r1, q$r2) <= win$rows[2] &
           pmin(q$c1, q$c2) >= win$cols[1] & pmax(q$c1, q$c2) <= win$cols[2], , drop = FALSE]
  lim <- chip_limits(limits, 'pairs', log = TRUE, all = FALSE)
  if(is.null(lim)){
    # shares: 0.05-10%; counts: 1 excess twin up to the largest value
    top <- suppressWarnings(max(q$value[is.finite(q$value)]))
    lim <- if(share) c(5e-4, 0.1) else c(1, if(is.finite(top) && top > 1) top else 10)
  }
  mult <- if(share) 100 else 1
  lp <- lim * mult
  x <- q$value * mult
  q$v <- NA_real_                                                         # below the lower limit (or <= 0): NA
  ok <- is.finite(x) & x >= lp[1]
  q$v[ok] <- log10(pmin(x[ok], lp[2]))
  q <- q[order(!is.na(q$v), q$v), , drop = FALSE]                         # NA first, high values on top
  b <- chip_log_breaks(lp)
  wells <- d[d$chip_row >= win$rows[1] & d$chip_row <= win$rows[2] &
               d$chip_column >= win$cols[1] & d$chip_column <= win$cols[2], c('chip_row', 'chip_column')]
  sub <- sprintf('Adjacent wells on a shared row (horizontal) or column (vertical): %d pairs; value: %s, log scale; grey: below %s%s',
                 nrow(q), vname, chip_labels(lp[1]), if(share) '%' else ' twin(s)')
  title <- if(share) 'Exchange per neighbour pair above the hopping floor' else
    'Excess twins per neighbour pair (above chance, hopping floor included)'
  base <- chip_base(win, title, sub, caption)
  ggplot2::ggplot() + base[[1]] +
    ggplot2::geom_tile(data = wells, ggplot2::aes(chip_column, chip_row), fill = CHIP_WELL, width = 0.9, height = 0.9) +
    ggplot2::geom_segment(data = q, ggplot2::aes(x = c1, y = r1, xend = c2, yend = r2, colour = v),
                          linewidth = 0.9, lineend = 'round') +
    ggplot2::scale_colour_gradientn(colours = CHIP_BLUE[-1], limits = log10(lp), breaks = log10(b),
                                    labels = chip_labels(b), na.value = CHIP_WELL,
                                    name = if(share) '% per neighbour' else 'excess twins') +
    base[-1] + chip_blocks_layer(blocks)
}

# local-exchange kernel (kernel of the contamination fit) against distance along the line
chip_kernel_page <- function(kernel){
  k <- as.data.frame(kernel, stringsAsFactors = FALSE)
  nm <- names(k)
  kcol <- intersect(c('kernel', 'kappa', 'k_new'), nm)                  # fit_chip_contamination: kernel
  dcol <- intersect(c('dbin', 'd', 'distance'), nm)
  if(!length(kcol) || !length(dcol)){
    message('plot_chip_qc: fit$kernel needs columns kernel (or kappa) and dbin; page skipped')
    return(NULL)
  }
  kp <- data.frame(dbin = as.character(k[[dcol[1]]]), kappa = as.numeric(k[[kcol[1]]]),
                   cls = if('cls' %in% nm) as.character(k$cls) else 'all',
                   region = if('region' %in% nm) as.character(k$region) else 'all', stringsAsFactors = FALSE)
  # bin order: lower edge d_lo (fit_chip_contamination), else the number before '-' / '+' of the label ("3-4", "20+")
  kp$lo <- if('d_lo' %in% nm) suppressWarnings(as.numeric(k$d_lo)) else rep(NA_real_, nrow(kp))
  parsed <- suppressWarnings(as.numeric(sub('[-+].*$', '', kp$dbin)))
  kp$lo[is.na(kp$lo)] <- parsed[is.na(kp$lo)]
  kp$cls_lab <- ifelse(kp$cls == 'row', 'same row', ifelse(kp$cls %in% c('col', 'column'), 'same column', kp$cls))
  kp <- kp[is.finite(kp$kappa) & kp$kappa > 0, , drop = FALSE]           # zero (and the hopping-floor bin) left out
  kp$dbin <- factor(kp$dbin, levels = unique(kp$dbin[order(kp$lo, kp$dbin)]))
  title <- 'Local exchange against distance along shared rows and columns'
  sub <- 'Twins per donor read pair above the hopping floor; zero values not shown'
  if(nrow(kp) == 0){
    return(ggplot2::ggplot() + ggplot2::annotate('text', x = 0, y = 0, label = 'no positive kernel values',
                                                  colour = CHIP_INK2, size = 4) +
             ggplot2::labs(title = title, subtitle = sub, x = NULL, y = NULL) + chip_theme() +
             ggplot2::theme(axis.text = ggplot2::element_blank()))
  }
  regs <- sort(unique(kp$region))
  cols <- stats::setNames(grDevices::hcl.colors(max(length(regs), 2), 'Dark 3')[seq_along(regs)], regs)
  grp_n <- stats::ave(seq_len(nrow(kp)), kp$cls_lab, kp$region, FUN = length)
  ggplot2::ggplot(kp, ggplot2::aes(dbin, kappa, colour = region, group = region)) +
    ggplot2::geom_line(data = kp[grp_n > 1, , drop = FALSE], linewidth = 0.7) + ggplot2::geom_point(size = 2.4) +
    ggplot2::facet_wrap(~cls_lab) +
    ggplot2::scale_y_log10(labels = function(b) format(b, scientific = TRUE, digits = 2)) +
    ggplot2::scale_colour_manual(values = cols, name = 'region') +
    ggplot2::labs(title = title, subtitle = sub, x = 'distance along the line (wells)',
                  y = 'kernel (twins per donor read pair)') +
    chip_theme() +
    ggplot2::theme(panel.grid.major.y = ggplot2::element_line(colour = CHIP_WELL, linewidth = 0.3))
}

#' plot_chip_qc
#'
#' Writes chip maps of per-cell values to one PDF, one page per value: the chip's wells as tiles on a
#' \code{nrow} x \code{ncol} grid, row 1 at the top. Grid positions without a cell in \code{x} are pale, cells
#' with NA are grey. Each experiment is outlined (the bounding box of its wells) and labelled. Fills:
#' \itemize{
#'   \item shares of the well's fragments (\code{contam_*} columns other than \code{contam_n},
#'     \code{contam_z_*}, \code{contam_mates} and \code{contam_scale}): percent on a log10 scale, values outside
#'     the limits drawn at the ends (default 0.0005-0.2, i.e. 0.05-20\%);
#'   \item other numbers: linear scale over the data range;
#'   \item logical values (e.g. \code{s_phase}): TRUE / FALSE; \code{qc_class}: pass / warn / fail in green, amber
#'     and red; other text: categories (the 11 most common, the rest as "other").
#' }
#' With \code{fit} (the result of \code{fit_chip_contamination}) two more pages follow:
#' \itemize{
#'   \item neighbour pairs: \code{fit$pairs_near}, one segment between the centres of two adjacent wells (same
#'     row or same column, 1 apart), coloured on a log scale by the pair's exchange above the hopping floor.
#'     Positions from columns \code{row_a, column_a, row_b, column_b} (or \code{r1, c1, r2, c2}, or
#'     \code{cell_a, cell_b} matched to \code{cell_id}). The value, chosen by column name: a share from
#'     \code{exchange_share} (as written by \code{fit_chip_contamination}), \code{exchange} or \code{rate}, or,
#'     from columns E, hop, D, Ma, Mb, na and nb, \code{(E - hop) / max(D, 1) * (Ma + Mb) / max(na + nb, 1)};
#'     shown in percent with default limits 0.0005-0.1. Only without any of these, the excess twin count
#'     \code{excess} (twins above chance, hopping floor included), with default limits 1 to its maximum and its
#'     own title. Values below the lower limit (zero and negative ones included) are drawn in the well colour.
#'     Rows with \code{kind} other than "cell" are left out.
#'   \item kernel: \code{fit$kernel}, the local-exchange kernel (column \code{kernel} as written by
#'     \code{fit_chip_contamination}, or \code{kappa} or \code{k_new}) against the distance bin (\code{dbin},
#'     ordered by \code{d_lo} where present, else by the label's lower edge), by class (\code{cls}: row / col)
#'     and \code{region}; zero values (and so the hopping-floor bin) are not shown.
#' }
#' A missing or unusable piece of \code{fit} skips its page with a message.
#'
#' @param x a data.frame from \code{chip_table} (or any data.frame with \code{chip_row} and
#'   \code{chip_column}, or \code{row} and \code{column}, or \code{cell_id}), or a songbird object or list of
#'   them (passed to \code{chip_table})
#' @param file path of the PDF to write
#' @param values columns to map; NULL = those present among \code{contam_line}, \code{contam_hop},
#'   \code{contam_local}, \code{contam_noindex}, \code{contam_total}, \code{s_phase}, \code{qc_class},
#'   \code{wc_K}, \code{flat_share} and \code{overlap_fragments}. Missing columns are skipped with a warning.
#' @param fit the result of \code{fit_chip_contamination} (a list with \code{pairs_near} and \code{kernel}), or
#'   NULL
#' @param experiment_col column of \code{x} with the experiment of each cell (boxes); NULL or absent = no boxes
#' @param nrow,ncol chip size (grid positions); enlarged if a well lies outside
#' @param crop TRUE trims the map to the occupied rows and columns plus a margin of 1; FALSE shows the whole
#'   chip; or \code{list(rows = c(from, to), cols = c(from, to))}
#' @param limits NULL (defaults above), a numeric pair used for every numeric map value, or a named list of
#'   pairs per value (in the value's own units, e.g. shares, not percent); the entry \code{pairs} sets the
#'   neighbour-pair page (a single numeric pair does not). Each pair must be two finite numbers, the lower one
#'   first, and the lower one > 0 on log scales (shares and the neighbour-pair page); otherwise an error.
#' @param width,height page size in inches
#'
#' @return \code{file}, invisibly
#'
#' @examples
#' \dontrun{
#' # one songbird object per sample of the chip, after add_contamination() and cell_qc_score()
#' tab <- chip_table(list(normal = sce_normal, tumour = sce_tumour))
#' plot_chip_qc(tab, "chip_qc.pdf", fit = fit)   # fit from fit_chip_contamination()
#' plot_chip_qc(tab, "chip_hop.pdf", values = "contam_hop", limits = list(contam_hop = c(1e-3, 0.05)))
#' }
#' @export
plot_chip_qc <- function(x, file, values = NULL, fit = NULL, experiment_col = 'experiment', nrow = 72L, ncol = 72L,
                         crop = TRUE, limits = NULL, width = 8.5, height = 7.6){
  d <- chip_positions(x)
  if(is.null(values)){
    values <- intersect(names(CHIP_VALUES), names(d))
  }else{
    miss <- setdiff(values, names(d))
    if(length(miss)) warning('plot_chip_qc: ', length(miss), ' value(s) not in x, skipped: ', paste(miss, collapse = ', '))
    values <- intersect(values, names(d))
  }
  bad <- values[!vapply(values, function(v) is.atomic(d[[v]]) && is.null(dim(d[[v]])), logical(1))]
  if(length(bad)) warning('plot_chip_qc: non-atomic value(s) skipped: ', paste(bad, collapse = ', '))
  values <- setdiff(values, bad)
  if(!length(values) && is.null(fit)) stop('plot_chip_qc: nothing to plot')

  nr <- max(as.integer(nrow), d$chip_row); nc <- max(as.integer(ncol), d$chip_column)
  if(isTRUE(crop)){
    rows <- c(max(1L, min(d$chip_row) - 1L), min(nr, max(d$chip_row) + 1L))
    cols <- c(max(1L, min(d$chip_column) - 1L), min(nc, max(d$chip_column) + 1L))
  }else if(is.list(crop)){
    rows <- as.integer(crop$rows); cols <- as.integer(crop$cols)
    if(length(rows) != 2 || length(cols) != 2) stop('crop must be TRUE, FALSE or list(rows = c(from, to), cols = c(from, to))')
  }else{
    rows <- c(1L, nr); cols <- c(1L, nc)
  }
  win <- list(rows = sort(rows), cols = sort(cols), nr = nr, nc = nc)
  blocks <- chip_blocks(d, experiment_col, win)
  cap <- paste0('Row 1 at the top. Pale: no cell in the table; grey: NA. Boxes: experiments.\n',
                'Twin shares are lower bounds: exchange before amplification and donors outside the table are not seen.')

  pages <- list()
  for(v in values) pages[[v]] <- chip_map_page(d, v, win, blocks, limits, cap)
  if(!is.null(fit)){
    if(!is.null(fit$pairs_near) && NROW(fit$pairs_near) > 0){
      pg <- chip_pair_page(fit$pairs_near, d, win, blocks, limits, cap)
      if(!is.null(pg)) pages[['neighbour_pairs']] <- pg
    }else{
      message('plot_chip_qc: fit has no pairs_near; neighbour-pair page skipped')
    }
    if(!is.null(fit$kernel) && NROW(fit$kernel) > 0){
      pg <- chip_kernel_page(fit$kernel)
      if(!is.null(pg)) pages[['kernel']] <- pg
    }else{
      message('plot_chip_qc: fit has no kernel; kernel page skipped')
    }
  }
  if(!length(pages)) stop('plot_chip_qc: nothing to plot')

  grDevices::pdf(file, width = width, height = height, onefile = TRUE)
  dev <- grDevices::dev.cur()
  on.exit(grDevices::dev.off(dev), add = TRUE)
  for(p in pages) print(p)
  invisible(file)
}
