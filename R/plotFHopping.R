# F against index hopping (1.9.0): per condition, each cell's offset F (cell_offset_F) against the
# offset that index hopping alone would cause, both in copies per cell. Asks whether F is explained by hopping.

# the columns of a songbird object, a list of them (via chip_table) or a data.frame, with cell_id
fh_table <- function(x, cols){
  if(methods::is(x, 'SummarizedExperiment')){
    cd <- SummarizedExperiment::colData(x)
    n <- ncol(x)
    ids <- colnames(x)
    if(is.null(ids)) ids <- if('cell_id' %in% names(cd)) as.character(cd$cell_id) else paste0('cell_', seq_len(n))
    d <- data.frame(cell_id = ids, stringsAsFactors = FALSE)
    for(v in intersect(cols, names(cd))){
      col <- cd[[v]]
      if(is.atomic(col) && is.null(dim(col)) && length(col) == n) d[[v]] <- col
    }
    return(d)
  }
  if(is.data.frame(x)){
    d <- as.data.frame(x, stringsAsFactors = FALSE)
  }else if(is.list(x)){
    d <- chip_table(x)
  }else{
    stop('plot_F_hopping: sbird_sce must be a songbird object, a list of them, or a data.frame')
  }
  if(!'cell_id' %in% names(d)){
    d$cell_id <- if(nrow(d) && !is.null(rownames(d))) rownames(d) else paste0('cell_', seq_len(nrow(d)))
  }
  d
}

# per-condition numbers: cells, cells without F (y) or without x, quartiles of F and of x (each over its finite
# values), Spearman rho over the drawn cells (both finite, at least 5), and median(x) / median(F) (median F > 0)
fh_stats <- function(x, y){
  q <- function(v){
    v <- v[is.finite(v)]
    if(length(v)) stats::quantile(v, c(0.25, 0.5, 0.75), names = FALSE) else rep(NA_real_, 3)
  }
  both <- is.finite(x) & is.finite(y)
  rho <- NA_real_
  if(sum(both) >= 5 && stats::sd(x[both]) > 0 && stats::sd(y[both]) > 0){
    rho <- stats::cor(x[both], y[both], method = 'spearman')
  }
  qF <- q(y); qx <- q(x)
  ratio <- if(is.finite(qF[2]) && qF[2] > 0 && is.finite(qx[2])) qx[2] / qF[2] else NA_real_
  list(n = length(y), no_F = sum(!is.finite(y)), no_x = sum(!is.finite(x)), drawn = sum(both),
       F_q = qF, x_q = qx, rho = rho, ratio = ratio)
}

# subtitle of a condition page (two lines)
fh_subtitle <- function(s, scale = character(0)){
  nn <- sprintf('n = %d', s$n)
  miss <- c(if(s$no_F > 0) sprintf('%d without F', s$no_F), if(s$no_x > 0) sprintf('%d without x', s$no_x))
  if(length(miss)) nn <- paste0(nn, ' (', paste(miss, collapse = ', '), ')')
  l1 <- c(nn,
          if(is.finite(s$F_q[2])) sprintf('median F %.3f (IQR %.3f to %.3f)', s$F_q[2], s$F_q[1], s$F_q[3]) else 'median F NA',
          if(is.finite(s$x_q[2])) sprintf('median x %.3f', s$x_q[2]) else 'median x NA')
  l2 <- c(if(is.finite(s$rho)) sprintf('Spearman rho %.2f', s$rho),
          if(is.finite(s$ratio)) sprintf('median(x)/median(F) %.2f', s$ratio),
          if(length(scale)) sprintf('contam_scale %s%s', paste(scale, collapse = ', '),
                                    if('twin_share' %in% scale) ' (x is a lower bound)' else ''))
  paste(c(paste(l1, collapse = '; '), if(length(l2)) paste(l2, collapse = '; ')), collapse = '\n')
}

# colour scale of the points: pass / warn / fail and ok / unreliable / no_estimate in the chip-map colours, other
# discrete values in hcl colours, numbers on a blue gradient; the same limits on every page
fh_colour_scale <- function(v, name){
  if(is.numeric(v)) return(ggplot2::scale_colour_gradient(name, low = '#9ec5f4', high = '#0d366b', na.value = 'grey70'))
  known <- c(pass = '#1baf7a', warn = '#fab219', fail = '#d03b3b', ok = '#1baf7a', unreliable = '#d03b3b',
             no_estimate = '#898781', all = 'grey30')
  lv <- unique(v[!is.na(v)])
  lv <- c(intersect(names(known), lv), sort(setdiff(lv, names(known))))
  if(!length(lv)) return(ggplot2::scale_colour_manual(name, values = c(none = 'grey70'), na.value = 'grey70'))
  cols <- known[lv]
  other <- is.na(cols)
  if(any(other)) cols[other] <- grDevices::hcl.colors(max(sum(other), 2), 'Dark 3')[seq_len(sum(other))]
  names(cols) <- lv
  ggplot2::scale_colour_manual(name, values = cols, limits = lv, na.value = 'grey70')
}

#' plot_F_hopping
#'
#' \strong{Deprecated} in Songbird 1.21.0. It still works and gives the same result; see \link{Songbird-deprecated}.
#' Writes a PDF that asks, per condition, whether the per-cell offset F of \code{cell_offset_F} is explained by
#' index hopping. Legacy: F belongs to the overlap HMM (\code{ploidy_correction(method = "overlap")}); the default
#' block model has no per-cell offset and takes index hopping from \code{add_contamination} directly. Each cell is
#' drawn at
#' \itemize{
#'   \item x = (k / (1 - f)^2 - k) / N, the hopping in copy-number units per cell: the rise in the well's overlap
#'     copies caused by a share f of foreign molecules (as \code{qc_contam_copies} of \code{cell_qc_score}),
#'     divided among the N cells of the well. k is the well's own copies in its modal bins
#'     (\code{F_modal_state}), f the line exchange share \code{contam_line} (hopping floor plus local exchange,
#'     from \code{add_contamination}) clipped at 0. x is NA when f is NA or >= 1 (or k or N is missing);
#'   \item y = \code{F_cell}, the per-cell offset in copies.
#' }
#' One page per condition (\code{group}; all cells as one condition when the column is missing or \code{group}
#' is NULL), with
#' \itemize{
#'   \item a dashed line y = x ("F all from hopping"): a cell on it has all its F explained by hopping, a cell
#'     above it has F that hopping does not explain;
#'   \item a dotted line y = \code{F_max}: cells above it are unreliable and are not used;
#'   \item a solid grey line at the condition's median F;
#'   \item points coloured by \code{colour_by} when that column exists (e.g. \code{qc_overall}: pass, warn,
#'     fail), else by \code{F_status}, else in one colour;
#'   \item a subtitle with n (cells without F or without x are counted there and not drawn, e.g.
#'     "n = 94 (6 without x)"), the median F with its interquartile range, the median x, Spearman's rho of x and
#'     F (at least 5 drawn cells), median(x) / median(F) (the share of F that hopping would explain; shown when
#'     the median F is > 0) and \code{contam_scale} where present (a twin share is a lower bound on foreign DNA,
#'     so x is one too).
#' }
#' Medians and quartiles are taken over each value's finite cells in the condition. A last page shows, per
#' condition, the median F and the median x with their interquartile ranges. An empty-string condition is shown
#' as "(empty)" (the returned \code{group} keeps the empty string).
#'
#' x uses k = \code{F_modal_state}. In wells of N >= 2 cells, a per-cell F at or above F_window[2] / N (0.45 for
#' N = 2 with the default window) is reported by \code{cell_offset_F} as a smaller F at one copy more, so k, and
#' with it x, is then too high (see \code{cell_offset_F}, Limits). y = F_cell = o / N uses the N of
#' \code{cell_offset_F} (colData \code{F_cells_per_well}); a warning is given when the N of x differs from it.
#'
#' @param sbird_sce songbird object after \code{cell_offset_F} and \code{add_contamination}; or a (named) list of
#'   them, combined by \code{chip_table} (its \code{experiment} column is then the list names), or a data.frame
#'   with one row per cell (e.g. from \code{chip_table}; \code{cell_id} or row names give the cell IDs)
#' @param file path of the PDF to write
#' @param group colData column with the condition of each cell; NULL or a missing column = all cells together
#' @param F_col column with the per-cell offset F (y)
#' @param f_col column with the contamination share f (clipped at 0)
#' @param k_col column with the well's own copies in its modal bins (k)
#' @param cells_per_well cells per well N: a column name, a number, one number per cell, or NULL (N = 1). When the
#'   named column is missing, \code{F_cells_per_well} (the N of F_cell, from \code{cell_offset_F}) is used when
#'   present, else 1 (with a message). N <= 0 or not finite gives NA
#' @param F_max cells with F above this are unreliable (dotted line)
#' @param colour_by column used to colour the points; when it is missing (or NULL), \code{F_status} is used
#'
#' @return the plotted data, invisibly: a data.frame with one row per cell, in input order, and columns
#'   \code{cell_id}, \code{group}, \code{x}, \code{y}, \code{N}, \code{k}, \code{f} (contamination share
#'   clipped at 0) and \code{colour} (the value the point is coloured by). Cells with NA \code{x} or \code{y}
#'   are included but not drawn.
#' @export
plot_F_hopping <- function(sbird_sce, file, group = 'experiment', F_col = 'F_cell', f_col = 'contam_line',
                           k_col = 'F_modal_state', cells_per_well = 'wc_cells_per_well', F_max = 0.6,
                           colour_by = 'qc_overall'){
  songbird_deprecated('plot_F_hopping')
  .plot_F_hopping(sbird_sce = sbird_sce, file = file, group = group, F_col = F_col, f_col = f_col, k_col = k_col,
                  cells_per_well = cells_per_well, F_max = F_max, colour_by = colour_by)
}

# Internal copy of plot_F_hopping() (1.21.0): the package's own code calls it, so it gives no deprecation warning.
.plot_F_hopping <- function(sbird_sce, file, group = 'experiment', F_col = 'F_cell', f_col = 'contam_line',
                           k_col = 'F_modal_state', cells_per_well = 'wc_cells_per_well', F_max = 0.6,
                           colour_by = 'qc_overall'){
  if(!is.numeric(F_max) || length(F_max) != 1 || !is.finite(F_max)) stop('plot_F_hopping: F_max must be one finite number')
  cpw_col <- if(is.character(cells_per_well) && length(cells_per_well) == 1) cells_per_well else NULL
  cols <- unique(c(group, F_col, f_col, k_col, cpw_col, colour_by, 'F_status', 'contam_scale', 'F_cells_per_well'))
  d <- fh_table(sbird_sce, cols)
  n <- nrow(d)
  if(n == 0) stop('plot_F_hopping: no cells')
  need <- c(F_col, f_col, k_col)
  miss <- need[!need %in% names(d)]
  if(length(miss)){
    stop('plot_F_hopping: column(s) missing: ', paste(miss, collapse = ', '),
         ' (F_cell and F_modal_state come from cell_offset_F, contam_line from add_contamination)')
  }
  num <- function(v) suppressWarnings(as.numeric(d[[v]]))

  # cells per well
  if(is.null(cells_per_well)){
    N <- rep(1, n); N_desc <- 'N = 1'
  }else if(!is.null(cpw_col)){
    if(cpw_col %in% names(d)){
      N <- num(cpw_col); N_desc <- sprintf('N = %s', cpw_col)
    }else if('F_cells_per_well' %in% names(d)){
      # the N of F_cell (cell_offset_F) before N = 1
      message('plot_F_hopping: no column "', cpw_col, '"; N = F_cells_per_well (the N of F_cell)')
      N <- num('F_cells_per_well'); N_desc <- 'N = F_cells_per_well'
    }else{
      message('plot_F_hopping: no column "', cpw_col, '"; N = 1 cell per well')
      N <- rep(1, n); N_desc <- 'N = 1'
    }
  }else if(is.numeric(cells_per_well) && length(cells_per_well) %in% c(1, n)){
    N <- rep_len(as.numeric(cells_per_well), n); N_desc <- 'N as given'
  }else{
    stop('plot_F_hopping: cells_per_well must be a column name, a number, or one number per cell')
  }
  N[!is.finite(N) | N <= 0] <- NA_real_
  # y = F_cell = o / N uses the N of cell_offset_F; x should use the same N
  if('F_cells_per_well' %in% names(d) && (n_diff <- cpw_mismatch(N, d$F_cells_per_well)) > 0){
    warning('plot_F_hopping: the cells per well of x (', N_desc, ') differ from F_cells_per_well (the N of F_cell) ',
            'in ', n_diff, ' cell(s); x and y are then in different units', call. = FALSE)
  }

  # conditions
  if(!is.null(group) && group %in% names(d)){
    raw <- d[[group]]
    grp <- as.character(raw)
    grp[is.na(grp)] <- 'NA'
    lv <- if(is.factor(raw)) intersect(levels(raw), grp) else sort(setdiff(unique(grp), 'NA'))
    lv <- unique(c(lv, setdiff(unique(grp), lv)))
  }else{
    if(!is.null(group)) message('plot_F_hopping: no column "', group, '"; all cells are one condition')
    grp <- rep('all', n); lv <- 'all'
  }

  # colours
  col_src <- if(!is.null(colour_by) && colour_by %in% names(d)) colour_by else if('F_status' %in% names(d)) 'F_status' else NULL
  if(!is.null(colour_by) && !identical(col_src, colour_by)){
    message('plot_F_hopping: no column "', colour_by, '"; ',
            if(is.null(col_src)) 'points in one colour' else 'points coloured by F_status')
  }
  colour <- if(is.null(col_src)) rep('all', n) else d[[col_src]]
  if(is.factor(colour) || is.logical(colour)) colour <- as.character(colour)

  # axes
  y <- num(F_col)
  y[!is.finite(y)] <- NA_real_
  f <- pmax(num(f_col), 0)
  k <- num(k_col)
  x <- ifelse(is.finite(f) & f < 1, (k / (1 - f)^2 - k) / N, NA_real_)
  x[!is.finite(x)] <- NA_real_
  out <- data.frame(cell_id = as.character(d$cell_id), group = grp, x = x, y = y, N = N, k = k, f = f,
                    colour = colour, stringsAsFactors = FALSE)
  sc_all <- if('contam_scale' %in% names(d)) as.character(d$contam_scale) else rep(NA_character_, n)

  cscale <- fh_colour_scale(colour, if(is.null(col_src)) 'cells' else col_src)
  caption <- paste0(sprintf('x = (k / (1 - f)^2 - k) / N with f = max(%s, 0), k = %s (the well\'s own copies in its modal bins), %s.\n',
                            f_col, k_col, N_desc),
                    'Dashed: F all from hopping (y = x); dotted: F_max (cells above are unreliable and not used); ',
                    'solid grey: the condition\'s median F.\n',
                    'Twin shares are lower bounds, so x is one too. Cells without F or without x are counted in n and not drawn.')
  # conditions by position, not by name (an empty-string condition cannot be a list name); the
  # empty string is shown as "(empty)" in titles and labels only
  disp <- ifelse(nzchar(lv), lv, '(empty)')
  stats_by <- vector('list', length(lv))
  pages <- list()
  for(j in seq_along(lv)){
    g <- lv[j]
    i <- which(grp == g)
    s <- fh_stats(x[i], y[i])
    stats_by[[j]] <- s
    sc <- sort(unique(sc_all[i][!is.na(sc_all[i])]))
    pts <- i[is.finite(x[i]) & is.finite(y[i])]
    pd <- data.frame(x = x[pts], y = y[pts], v = colour[pts], stringsAsFactors = FALSE)
    ln <-data.frame(slope = c(1, 0), intercept = c(0, F_max),
                     label = c('F all from hopping (y = x)', sprintf('F_max = %g', F_max)), stringsAsFactors = FALSE)
    if(is.finite(s$F_q[2])) ln <- rbind(ln, data.frame(slope = 0, intercept = s$F_q[2],
                                                       label = sprintf('median F = %.3f', s$F_q[2])))
    lt <- stats::setNames(c('dashed', 'dotted', 'solid')[seq_len(nrow(ln))], ln$label)
    p <- ggplot2::ggplot(pd, ggplot2::aes(x = x, y = y)) +
      ggplot2::geom_abline(data = ln, ggplot2::aes(slope = slope, intercept = intercept, linetype = label),
                           colour = 'grey50', linewidth = 0.5, key_glyph = 'path') +
      ggplot2::geom_point(ggplot2::aes(colour = v), size = 1.5, alpha = 0.8) +
      ggplot2::scale_linetype_manual(NULL, values = lt, breaks = ln$label) +
      cscale +
      ggplot2::expand_limits(x = 0, y = c(0, F_max)) +
      ggplot2::labs(x = 'x: index hopping per cell, in copies (k / (1 - f)^2 - k) / N',
                    y = sprintf('%s: per-cell offset F, in copies', F_col),
                    title = sprintf('%s: per-cell F against index hopping', disp[j]),
                    subtitle = fh_subtitle(s, sc), caption = caption) +
      ggplot2::theme_bw(base_size = 9) +
      ggplot2::theme(panel.grid.minor = ggplot2::element_blank(), legend.position = 'right',
                     plot.caption = ggplot2::element_text(hjust = 0, size = 7))
    if(is.null(col_src)) p <- p + ggplot2::guides(colour = 'none')
    pages[[length(pages) + 1]] <- p
  }

  # summary page: per condition, median and interquartile range of F and of x
  lab <- make.unique(vapply(seq_along(lv), function(j) sprintf('%s (n = %d)', disp[j], stats_by[[j]]$n),
                            character(1)), sep = ' ')
  sm <- do.call(rbind, lapply(seq_along(lv), function(j){
    s <- stats_by[[j]]
    data.frame(grp = lab[j], label = c(sprintf('F (%s)', F_col), 'x (hopping)'),
               y = c(s$F_q[2], s$x_q[2]), ymin = c(s$F_q[1], s$x_q[1]), ymax = c(s$F_q[3], s$x_q[3]),
               stringsAsFactors = FALSE)
  }))
  sm$grp <- factor(sm$grp, levels = rev(unname(lab)))
  sm <- sm[is.finite(sm$y), , drop = FALSE]
  pages[[length(pages) + 1]] <- ggplot2::ggplot(sm, ggplot2::aes(x = grp, y = y, ymin = ymin, ymax = ymax, colour = label)) +
    ggplot2::geom_hline(yintercept = 0, colour = 'grey80') +
    ggplot2::geom_hline(yintercept = F_max, colour = 'grey50', linetype = 'dotted') +
    ggplot2::geom_pointrange(position = ggplot2::position_dodge(width = 0.5), size = 0.3) +
    ggplot2::scale_x_discrete(limits = rev(unname(lab)), drop = FALSE) +
    ggplot2::scale_colour_manual(NULL, values = stats::setNames(c('#256abf', '#eb6834'), c(sprintf('F (%s)', F_col), 'x (hopping)'))) +
    ggplot2::coord_flip() +
    ggplot2::labs(x = NULL, y = 'copies per cell: median and interquartile range',
                  title = 'Per-cell F and index hopping x, per condition',
                  subtitle = sprintf('dotted: F_max = %g; x = (k / (1 - f)^2 - k) / N with f = max(%s, 0)', F_max, f_col)) +
    ggplot2::theme_bw(base_size = 9) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(), legend.position = 'bottom')

  grDevices::pdf(file, width = 8, height = 6.5, onefile = TRUE)
  dev <- grDevices::dev.cur()
  on.exit(grDevices::dev.off(dev), add = TRUE)
  for(p in pages) print(p)
  invisible(out)
}
