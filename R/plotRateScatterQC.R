# Adjacency vs overlaps per bin, as raw counts (plot_count_scatter) or as rates (plot_rate_scatter, the per-bin
# version of the X-Y line of adjacency_qc()).

# shared by the scatter QC plots: copy-number colours (2 copies darker grey than in the heatmaps, for white pages)
scatter_palette <- function(){
  pal <- c('#496bab', '#9fbdd7', '#8a8a8a', '#e9c47e', '#d6804f', '#b3402e', '#821010', '#6a0936', '#ab1964',
           '#b6519f', '#ad80b9', '#c2a9d1')
  stats::setNames(pal, c(0:10, '11+'))
}

# shared by the scatter QC plots: the cells to plot, ordered by cycle label and by the ploidy that made the calls
# (plot_ploidy: hmm_ploidy when the overlap HMM makes the calls, as in 1.14.0) as in plot_cn_qc
scatter_order <- function(sbird_sce, cells, order){
  cd <- SummarizedExperiment::colData(sbird_sce)
  pick <- which(cell_index(sbird_sce, cells))
  pp <- plot_ploidy(sbird_sce)
  if(order && pp$has){
    lab <- if(!is.null(cd$cycle_label)) factor(cd$cycle_label, levels = cycle_levels) else NA
    pick <- pick[base::order(lab[pick], pp$ploidy[pick], na.last = TRUE)]
  }
  pick
}

# shared by the scatter QC plots: the assay that gives the state of a bin (colours and pooling). The HMM states
# (hmm_cn) when the object has them; else the delivered copy number (copy), as on the default object of 1.15.0.
state_assay <- function(sbird_sce){
  if('hmm_cn' %in% SummarizedExperiment::assayNames(sbird_sce)) 'hmm_cn' else 'copy'
}

# shared by the scatter QC plots: the QC flags a cell failed, as text for the subtitle
qc_failed_text <- function(cd, j){
  qc_cols <- intersect(c('qc_top_state', 'qc_karyotype', 'qc_missing_chromosome', 'qc_depth_vs_hmm', 'qc_shallow',
                         'qc_adjacency'), names(cd))
  failed <- qc_cols[vapply(qc_cols, function(q) isTRUE(cd[[q]][j]), logical(1))]
  if(length(failed)) paste0('; QC: ', paste(sub('^qc_', '', failed), collapse = ', ')) else ''
}

# per-bin counts of one cell over the HMM bins: overlaps C and E, fragments N, N(N-1)/L, neighbours above background,
# state and reads per bin (the 'counts' assay; fragments N where it is missing). The state is the HMM state (assay
# hmm_cn), or the delivered copy number (assay copy) when the object has no hmm_cn (state_assay; 1.15.0)
pair_counts <- function(sbird_sce, j, expectation = 'panel'){
  idx <- hmm_rows(sbird_sce)
  an <- SummarizedExperiment::assayNames(sbird_sce)
  col <- function(a) if(a %in% an) SummarizedExperiment::assay(sbird_sce, a)[idx, j] else rep(NA_real_, length(idx))
  rd <- SummarizedExperiment::rowData(sbird_sce)
  L <- (rd$end - rd$start + 1)[idx]
  E <- col(paste0('overlap_E_', expectation)); C <- col('overlap_C'); N <- col('overlap_N')
  S2 <- N * (N - 1) / L
  Dex <- col('overlap_D_sig') - 3 / 26 * col('overlap_D_bg')
  reads <- col('counts')
  ok <- is.finite(E) & E > 0 & is.finite(C) & is.finite(S2) & S2 > 0 & is.finite(Dex)
  depth_source <- 'reads'
  if(!any(is.finite(reads[ok]))){ reads <- N; depth_source <- 'fragments' }
  list(d = data.frame(C = C[ok], E = E[ok], N = N[ok], S2 = S2[ok], Dex = Dex[ok], state = col(state_assay(sbird_sce))[ok],
                      reads = reads[ok]),
       depth_source = depth_source)
}

# pool rows of d by a grouping: summed (rates) or mean (counts) values, plus mean log10 reads
pair_pool <- function(d, f, type){
  if(!nrow(d) || !length(f)) return(data.frame(group = character(0), x = numeric(0), y = numeric(0),
                                               bins = integer(0), log10reads = numeric(0)))
  s <- split(d, f, drop = TRUE)
  px <- if(type == 'rates') function(z) sum(z$Dex) / sum(z$S2) else function(z) mean(z$Dex)
  py <- if(type == 'rates') function(z) sum(z$C) / sum(z$E) else function(z) mean(z$C)
  data.frame(group = names(s), x = vapply(s, px, 1), y = vapply(s, py, 1), bins = vapply(s, nrow, 1L),
             log10reads = vapply(s, function(z) mean(log10(pmax(z$reads, 1)), na.rm = TRUE), 1), row.names = NULL)
}

# x, y, pooled points and four fits for one cell; type 'rates' or 'counts'
pair_data <- function(sbird_sce, j, type, g = 1, expectation = 'panel'){
  pc <- pair_counts(sbird_sce, j, expectation)
  d <- pc$d
  if(type == 'rates'){ d$x <- d$Dex / d$S2; d$y <- d$C / d$E }else{ d$x <- d$Dex; d$y <- d$C }
  rq <- d$reads[is.finite(d$reads)]
  by_state <- pair_pool(d, d$state, type)
  by_depth <- if(length(rq) >= 20) pair_pool(d, cut(d$reads, unique(stats::quantile(rq, 0:10 / 10)),
                                                    include.lowest = TRUE, labels = FALSE), type) else pair_pool(d, NULL, type)
  by_depth <- by_depth[order(by_depth$log10reads), , drop = FALSE]
  point <- if(type == 'rates') c(x = sum(d$Dex) / sum(d$S2), y = sum(d$C) / sum(d$E)) else c(x = mean(d$Dex), y = mean(d$C))
  none <- c(NA_real_, NA_real_)
  out <- list(data = d, point = point, by_state = by_state, by_depth = by_depth, depth_source = pc$depth_source,
              rho = if(nrow(d)) sum(d$S2) / sum(d$E) else NA_real_,
              lm_fixed = none, lm_free = none, pois_fixed = none, pois_free = none)
  if(nrow(d) < 3) return(out)
  out$lm_free <- unname(stats::coef(stats::lm(y ~ x, data = d)))
  if(type == 'rates'){
    # fixed: the intercept is held at g, where the theory line meets the y-axis; Poisson on the counts C ~ Pois(E (a + b x))
    out$lm_fixed <- c(g, unname(stats::coef(stats::lm(I(y - g) ~ 0 + x, data = d))))
    out$pois_free <- pois_irls(cbind(d$E, d$E * d$x), d$C, start = out$lm_free)
    out$pois_fixed <- c(g, pois_irls(matrix(d$E * d$x, ncol = 1), d$C, offset = g * d$E, start = out$lm_fixed[2]))
  }else{
    # fixed: through (0, 0); Poisson on C ~ Pois(a + b x)
    out$lm_fixed <- c(0, unname(stats::coef(stats::lm(y ~ 0 + x, data = d))))
    out$pois_free <- pois_irls(cbind(1, d$x), d$C, start = out$lm_free)
    out$pois_fixed <- c(0, pois_irls(matrix(d$x, ncol = 1), d$C, start = out$lm_fixed[2]))
  }
  out
}

#' rate_data
#'
#' Per-bin adjacency and overlap rates of one cell for \code{plot_rate_scatter}, over the HMM bins (autosomal
#' \code{overlap_bin_set}), pooled points and four line fits of the overlap rate on the adjacency rate.
#' The state of a bin is read from the assay \code{hmm_cn} when the object has it. Without it (the default
#' object) the state is the delivered copy number, assay \code{copy}; "HMM state" below then means this
#' copy number. A cell without a call has NA states and no points pooled per state.
#'
#' @param sbird_sce songbird object after \code{ploidy_correction} (and \code{copyCall} for the states of the
#'   default estimate)
#' @param j cell (column index)
#' @param g calibration factor of the overlap counts (the theory line's intercept)
#' @param expectation 'panel' or 'mask' expected counts
#'
#' @return a list:
#'   \itemize{
#'     \item \code{data}: data.frame with x = the adjacency rate (D_sig - 3/26 D_bg) / (N(N-1)/L), y = the overlap
#'       rate C/E, the HMM state, the counts C, E, N, Dex and S2 = N(N-1)/L, and reads (raw reads per bin, the
#'       'counts' assay);
#'     \item \code{point}: the cell's pooled rates, x = sum(Dex) / sum(S2) and y = sum(C) / sum(E) (Y and X of
#'       \code{adjacency_qc});
#'     \item \code{by_state}, \code{by_depth}: the same pooled rates per HMM state and per decile of reads per bin
#'       (data.frames with group, x, y, bins and the mean log10 reads); pooling removes most of the per-bin noise;
#'     \item \code{depth_source}: 'reads', or 'fragments' when the object has no 'counts' assay (N is used instead);
#'     \item \code{rho}: sum(S2) / sum(E);
#'     \item \code{lm_fixed}, \code{lm_free}, \code{pois_fixed}, \code{pois_free}: intercept and slope of four fits.
#'       "fixed" holds the intercept at g, where the theory line meets the y-axis. The least-squares fits are on the
#'       rates; the Poisson fits model the counts, C ~ Pois(E (a + b x)), by IRLS.
#'   }
#' @noRd
rate_data <- function(sbird_sce, j, g = 1, expectation = 'panel') pair_data(sbird_sce, j, 'rates', g, expectation)

#' count_data
#'
#' Per-bin counts of one cell for \code{plot_count_scatter}: neighbours above background (x) and overlapping pairs
#' (y) over the HMM bins (autosomal \code{overlap_bin_set}), pooled points and four line fits.
#'
#' @inheritParams rate_data
#'
#' @return a list as \code{rate_data}, with x = D_sig - 3/26 D_bg and y = C per bin; pooled points are mean counts;
#'   \code{rho} = sum(N(N-1)/L) / sum(E) sets the theory lines, C = (k - 1) g / (mu' rho) Dex; "fixed" fits go through
#'   (0, 0), and the Poisson fits model C ~ Pois(a + b x).
#' @noRd
count_data <- function(sbird_sce, j, g = 1, expectation = 'panel') pair_data(sbird_sce, j, 'counts', g, expectation)

# one PDF page per cell, two panels (HMM state; reads per bin) on the same axes
pair_pages <- function(sbird_sce, file, type, cells, states, order, expectation, width, height){
  expectation <- match.arg(expectation, c('panel', 'mask'))
  cd <- as.data.frame(SummarizedExperiment::colData(sbird_sce))
  ids <- if(!is.null(colnames(sbird_sce))) colnames(sbird_sce) else paste0('cell_', seq_len(ncol(sbird_sce)))
  val <- function(v, j, default = NA) if(!is.null(cd[[v]])) cd[[v]][j] else default
  pal <- scatter_palette()
  # 1.15.0: the ploidy that made the calls, and what the states are (HMM state, or the delivered copy number)
  pp <- plot_ploidy(sbird_sce)
  state_lab <- if(state_assay(sbird_sce) == 'hmm_cn') 'HMM state' else 'copy call'
  fixed_lab <- if(type == 'rates') 'intercept g' else 'through (0, 0)'
  fit_names <- c(paste0('lm, ', fixed_lab), paste0('Poisson, ', fixed_lab), 'free lm', 'free Poisson')
  fit_lty <- stats::setNames(c('solid', 'solid', 'dotdash', 'dotdash'), fit_names)
  fit_col <- stats::setNames(c('black', '#1b9e77', 'black', '#1b9e77'), fit_names)
  q <- function(v, p) if(length(v)) unname(stats::quantile(v, p, na.rm = TRUE)) else NA_real_

  grDevices::pdf(file, width = width, height = height)
  on.exit(grDevices::dev.off(), add = TRUE)
  mu_all <- plot_adjacency_mu(sbird_sce)             # 1.18.0: the scale of overlap_adjacency_qc with the block model
  for(j in scatter_order(sbird_sce, cells, order)){
    g <- val('overlap_g', j, 1); if(!is.finite(g)) g <- 1
    mu <- mu_all[j]
    if(!is.finite(mu)){
      graphics::plot.new(); graphics::title(paste0(ids[j], ': no mu\' (run adjacency_qc or overlap_adjacency_qc first)'))
      next
    }
    pd <- pair_data(sbird_sce, j, type, g = g, expectation = expectation)
    d <- pd$data
    d$state <- factor(pmin(d$state, 11), levels = 0:11, labels = names(pal))
    fits <- data.frame(fit = factor(fit_names, levels = fit_names),
                       intercept = c(pd$lm_fixed[1], pd$pois_fixed[1], pd$lm_free[1], pd$pois_free[1]),
                       slope = c(pd$lm_fixed[2], pd$pois_fixed[2], pd$lm_free[2], pd$pois_free[2]))
    fits <- fits[is.finite(fits$intercept) & is.finite(fits$slope), ]
    ky_of <- function(y) if(is.finite(y) && y < g) 1 / (1 - y / g) else NA_real_   # copies from an overlap rate
    if(type == 'rates'){
      theory <- data.frame(k = states, tx = mu / states, ty = g * (states - 1) / states)
      xlim <- c(min(0, q(d$x, 0.005), na.rm = TRUE), max(mu * 1.08, q(d$x, 0.995), na.rm = TRUE))
      ylim <- c(min(0, q(d$y, 0.005), na.rm = TRUE), max(g * 1.05, q(d$y, 0.995), na.rm = TRUE))
      kx <- if(is.finite(pd$point['x']) && pd$point['x'] > 0) mu / pd$point['x'] else NA_real_
      sub <- sprintf(paste0('cell: overlap rate %.3f (%.2f copies), adjacency rate %.1f (%.2f copies); ',
                            'theory: intercept g = %.3f, slope -g/mu\' = %.2e\n',
                            'lm: intercept g, slope %.2e; free %.3f + %.2e x | Poisson: intercept g, slope %.2e; free %.3f + %.2e x\n'),
                     pd$point['y'], ky_of(pd$point['y']), pd$point['x'], kx, g, -g / mu,
                     pd$lm_fixed[2], pd$lm_free[1], pd$lm_free[2], pd$pois_fixed[2], pd$pois_free[1], pd$pois_free[2])
      xlab <- 'adjacency rate: (D_sig - 3/26 D_bg) / (N(N-1)/L)   [mu\' H]'
      ylab <- 'overlap rate: C / E   [g (1 - H)]'
      caption <- paste0('grey dashed: theory, y = g - (g/mu\') x, with k copies at (mu\'/k, g (k-1)/k); cross: the cell (pooled); ',
                        'diamonds: bins pooled per ', state_lab, ' (left) and per decile of reads per bin, joined by depth (right). ',
                        'Per bin, x is noisy, so fitted slopes are flatter than the theory (regression dilution).')
    }else{
      s1 <- g / (mu * pd$rho)                                   # slope per extra copy: C = (k - 1) s1 Dex
      slopes <- (states - 1) * s1
      xmax <- max(q(d$x, 0.995), 1, na.rm = TRUE); ymax <- max(1.1 * q(d$y, 0.995), 1, na.rm = TRUE)
      xlim <- c(min(0, q(d$x, 0.005), na.rm = TRUE), xmax * 1.1)
      ylim <- c(min(0, q(d$y, 0.005), na.rm = TRUE), ymax * 1.03)
      lx <- pmin(xmax, ifelse(slopes > 0, ymax / slopes, xmax))
      theory <- data.frame(k = states, slope = slopes, lx = lx, ly = slopes * lx)
      kb <- function(b) if(is.finite(b)) 1 + b / s1 else NA_real_
      sub <- sprintf(paste0('cell: mean C %.1f, mean D %.1f per bin; overlap rate %.3f (%.2f copies); ',
                            'theory: C = (k - 1) x %.3f D  (g = %.3f, mu\' = %.1f, rho = sum N(N-1)/L / sum E = %.4f)\n',
                            'through (0, 0): lm slope %.3f = %.2f copies, Poisson %.3f = %.2f copies | ',
                            'free: lm %.2f + %.3f x (%.2f copies), Poisson %.2f + %.3f x (%.2f copies)\n'),
                     pd$point['y'], pd$point['x'], sum(d$C) / sum(d$E), ky_of(sum(d$C) / sum(d$E)), s1, g, mu, pd$rho,
                     pd$lm_fixed[2], kb(pd$lm_fixed[2]), pd$pois_fixed[2], kb(pd$pois_fixed[2]),
                     pd$lm_free[1], pd$lm_free[2], kb(pd$lm_free[2]), pd$pois_free[1], pd$pois_free[2], kb(pd$pois_free[2]))
      xlab <- 'same-molecule neighbours per bin: D_sig - 3/26 D_bg'
      ylab <- 'overlapping pairs per bin: C'
      caption <- paste0('grey dashed: theory for k copies, C = (k - 1) g / (mu\' rho) D, rho = sum N(N-1)/L / sum E of the cell; ',
                        'depth moves a bin out along its line. Cross: the cell\'s mean bin; diamonds: mean counts per ',
                        state_lab, ' (left) and per decile of reads per bin, joined by depth (right).')
    }
    sub <- paste0(sub, sprintf('%s; cycle %s; %d bins%s', ploidy_text(sbird_sce, pp, j),
                               val('cycle_label', j), nrow(d), qc_failed_text(cd, j)))
    # log10 reads per bin, clamped to the cell's 1-99% range so a few extreme bins do not flatten the colour scale
    lR <- log10(pmax(d$reads, 1))
    nlim <- if(any(is.finite(lR))) c(q(lR, 0.01), q(lR, 0.99)) else c(0, 1)
    if(!(nlim[2] > nlim[1])) nlim <- nlim[1] + c(-0.5, 0.5)
    d$log10N <- pmin(pmax(lR, nlim[1]), nlim[2])
    depth_lab <- if(pd$depth_source == 'reads') 'log10 reads\nper bin' else 'log10 fragments\nper bin (no counts)'
    bs <- pd$by_state; bs$state <- factor(pmin(as.numeric(bs$group), 11), levels = 0:11, labels = names(pal))
    bn <- pd$by_depth; bn$log10N <- pmin(pmax(bn$log10reads, nlim[1]), nlim[2])

    panel <- function(colour_by){
      p <- ggplot2::ggplot(d, ggplot2::aes(x, y))
      p <- if(colour_by == 'state'){
        p + ggplot2::geom_point(ggplot2::aes(colour = state), size = 0.6, alpha = 0.5) +
          ggplot2::scale_colour_manual(state_lab, values = pal, drop = TRUE, na.value = 'grey70') +
          ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(size = 2, alpha = 1), order = 2))
      }else{
        p + ggplot2::geom_point(ggplot2::aes(colour = log10N), size = 0.6, alpha = 0.6) +
          ggplot2::scale_colour_viridis_c(depth_lab, option = 'D', limits = nlim)
      }
      p <- if(type == 'rates'){
        p + ggplot2::geom_abline(intercept = g, slope = -g / mu, linetype = 2, colour = 'grey35', linewidth = 0.45) +
          ggplot2::geom_point(data = theory, ggplot2::aes(tx, ty), shape = 21, fill = 'white', colour = 'grey20', size = 1.8) +
          ggplot2::geom_text(data = theory, ggplot2::aes(tx, ty, label = paste0('k=', k)), vjust = -0.9, size = 2.6,
                             colour = 'grey20')
      }else{
        p + ggplot2::geom_abline(data = theory, ggplot2::aes(intercept = 0, slope = slope), linetype = 2,
                                 colour = 'grey45', linewidth = 0.35) +
          ggplot2::geom_text(data = theory, ggplot2::aes(x = lx, y = ly, label = paste0('k=', k)), hjust = -0.1,
                             vjust = 0, size = 2.6, colour = 'grey30')
      }
      p <- p +
        ggplot2::annotate('point', x = pd$point['x'], y = pd$point['y'], shape = 4, size = 3.5, stroke = 1.2,
                          colour = 'black') +
        ggplot2::labs(x = xlab, y = ylab, title = if(colour_by == 'state') paste0('coloured by ', state_lab) else
          paste0('coloured by ', pd$depth_source, ' per bin')) +
        ggplot2::coord_cartesian(xlim = xlim, ylim = ylim) +
        ggplot2::theme_bw(base_size = 9)
      if(nrow(fits)){
        p <- p + ggplot2::geom_abline(data = fits, ggplot2::aes(intercept = intercept, slope = slope, linetype = fit),
                                      colour = unname(fit_col[as.character(fits$fit)]), linewidth = 0.8) +
          ggplot2::scale_linetype_manual('fit', values = fit_lty, drop = TRUE) +
          ggplot2::guides(linetype = if(colour_by == 'state') ggplot2::guide_legend(order = 1, override.aes = list(
            colour = unname(fit_col[as.character(fits$fit)]), linewidth = 0.8), keywidth = grid::unit(2.2, 'lines')) else 'none')
      }
      # pooled points on top: per HMM state (left), per decile of reads joined by depth (right)
      if(colour_by == 'state'){
        p + ggplot2::geom_point(data = bs, ggplot2::aes(x, y, fill = state), shape = 23, size = 3.4, colour = 'black',
                                stroke = 0.7, inherit.aes = FALSE) +
          ggplot2::scale_fill_manual(values = pal, guide = 'none')
      }else{
        p + (if(nrow(bn) >= 2) ggplot2::geom_path(data = bn, ggplot2::aes(x, y), colour = 'black', linewidth = 0.5,
                                                   inherit.aes = FALSE) else NULL) +
          ggplot2::geom_point(data = bn, ggplot2::aes(x, y, fill = log10N), shape = 23, size = 3.2, colour = 'black',
                              stroke = 0.7, inherit.aes = FALSE) +
          ggplot2::scale_fill_viridis_c(option = 'D', limits = nlim, guide = 'none')
      }
    }
    grid::grid.newpage()
    lay <- grid::grid.layout(3, 2, heights = grid::unit(c(0.95, 1, 0.3), c('inches', 'null', 'inches')))
    grid::pushViewport(grid::viewport(layout = lay))
    top <- grid::viewport(layout.pos.row = 1, layout.pos.col = 1:2)
    grid::grid.text(ids[j], x = 0.01, y = 0.92, just = c('left', 'top'), vp = top,
                    gp = grid::gpar(fontsize = 12, fontface = 'bold'))
    grid::grid.text(sub, x = 0.01, y = 0.68, just = c('left', 'top'), vp = top, gp = grid::gpar(fontsize = 8.5))
    print(panel('state'), vp = grid::viewport(layout.pos.row = 2, layout.pos.col = 1))
    print(panel('depth'), vp = grid::viewport(layout.pos.row = 2, layout.pos.col = 2))
    grid::grid.text(caption, x = 0.01, y = 0.5, just = c('left', 'centre'), gp = grid::gpar(fontsize = 7.5, col = 'grey25'),
                    vp = grid::viewport(layout.pos.row = 3, layout.pos.col = 1:2))
    grid::popViewport()
  }
  invisible(file)
}

#' plot_count_scatter
#'
#' Writes a PDF with one page per cell: each dot is a bin (autosomal \code{overlap_bin_set} bins used by the
#' overlap HMM), x = its same-molecule neighbours above background, D_sig - 3/26 D_bg (\code{count_adjacency}),
#' y = its overlapping pairs C (\code{count_fragment_pairs}), both raw counts. Pairs whose starts are 10 bp apart or
#' less are never counted as overlaps; that loss is a fixed geometric fraction and is not corrected.
#'
#' With H = the probability that two fragments of the bin come from the same copy, C = g (1 - H) E and
#' D = mu' H N(N-1)/L, so a bin with k copies has C = (k - 1) g / (mu' rho) D, with rho = sum N(N-1)/L / sum E over
#' the cell's bins: the grey dashed lines, a fan through the origin for \code{states}. Depth moves a bin outward along
#' its line; copy number changes the line. rho varies a little between bins (fragment lengths, density within the
#' bin), which scatters bins around their line.
#'
#' Each page has two panels on the same axes: dots coloured by HMM state (left) and by reads per bin, log10 of the
#' 'counts' assay (right). The cross is the cell's mean bin; the diamonds are mean counts per HMM state (left) and per
#' decile of reads (right, joined in order of depth). Four fits are drawn: least squares (black) and identity-link
#' Poisson on C (green), each through (0, 0) (solid) and free (dot-dash); the subtitle gives the copies each slope
#' implies, 1 + slope mu' rho / g.
#'
#' The default object (block model, no overlap HMM) has no HMM state (no assay \code{hmm_cn}). "HMM state" then
#' means the delivered copy number (assay \code{copy}): the left panel is coloured by it and pooled by it, and its
#' title says "copy call". A cell without a call has grey dots and no pooled points per state. The subtitle gives
#' the ploidy that made the calls with its source, for example "ploidy 2.04 (excess)". When \code{copyCall} did
#' not take the calls of the cell from that estimate, the subtitle names what it used (colData
#' \code{copy_anchor}), for example "ploidy 2.04 (excess; calls: peak)". The theory lines have no excess term A
#' and no foreign DNA f. When the overlap HMM makes the calls (\code{ploidy_correction(method = "overlap")}) the
#' dots are coloured by its states.
#'
#' g is the cell's \code{overlap_g} (1 where it is missing). mu' is colData \code{adjacency_scale} of
#' \code{overlap_adjacency_qc} with the block model, else \code{adj_mu} of \code{adjacency_qc}; a cell without
#' it gets a blank page that says so.
#'
#' @inheritParams plot_overlap_scatter
#' @param sbird_sce songbird object after \code{ploidy_correction}, \code{copyCall} and
#'   \code{overlap_adjacency_qc} (block model) or \code{adjacency_qc} (or \code{overlap_qc})
#'
#' @return \code{file}, invisibly
#'
#' @examples
#' \dontrun{
#' sbird_sce <- overlap_adjacency_qc(copyCall(ploidy_correction(sbird_sce, g = g)))
#' plot_count_scatter(sbird_sce, "count_scatter.pdf", cells = 1:10)
#' }
#' @export
plot_count_scatter <- function(sbird_sce, file, cells = NULL, states = 1:8, order = TRUE,
                               expectation = c('panel', 'mask'), width = 15, height = 7.5){
  pair_pages(sbird_sce, file, 'counts', cells, states, order, expectation, width, height)
}

#' plot_rate_scatter
#'
#' Writes a PDF with one page per cell: each dot is a bin (autosomal \code{overlap_bin_set} bins used by the
#' overlap HMM), x = its adjacency rate, the same-molecule neighbours above background per N(N-1)/L,
#' (D_sig - 3/26 D_bg) / (N(N-1)/L), and y = its overlap rate C/E. These are the per-bin versions of Y and X in
#' \code{adjacency_qc}: each count divided by what depth alone predicts, so all bins of one copy number should
#' collapse onto one point. With H = the probability that two fragments of the bin come from the same copy,
#' y = g (1 - H) and x = mu' H, so every bin should lie on the dashed theory line y = g - (g/mu') x. A bin with k copies
#' sits at (mu'/k, g (k - 1)/k); these points are marked for \code{states}. The cross is the cell's pooled point
#' (sum Dex / sum N(N-1)/L, sum C / sum E). \code{plot_count_scatter} shows the same counts without the division.
#'
#' Each page has two panels on the same axes: dots coloured by the bin's HMM state (left) and by its number of reads,
#' log10 of the 'counts' assay (right; fragments N if the object has no 'counts'), to show whether bins leave the line
#' with depth. The diamonds pool bins (sum Dex / sum N(N-1)/L, sum C / sum E) per HMM state (left; each should sit on
#' the line at its k) and per decile of reads (right, joined in order of depth; a uniform cell's deciles should stay at
#' one point of the line). Pooled points are free of most of the per-bin noise that flattens the fits.
#'
#' Four fits are drawn: least squares on the rates (black) and Poisson on the counts, C ~ Pois(E (a + b x)) (green),
#' each with the intercept held at g (solid) and free (dot-dash). x is noisy per bin (few neighbours per bin), so
#' every fitted slope is flattened towards 0 (regression dilution). g is the cell's \code{overlap_g} (1 where it is
#' missing). mu' is colData \code{adjacency_scale} of \code{overlap_adjacency_qc} with the block model, else
#' \code{adj_mu} of \code{adjacency_qc}; a cell without it gets a blank page that says so.
#'
#' The default object (block model, no overlap HMM) has no HMM state (no assay \code{hmm_cn}). "HMM state" then
#' means the delivered copy number (assay \code{copy}), as in \code{plot_count_scatter}, and the subtitle gives
#' the ploidy that made the calls with its source (and what \code{copyCall} used, when that differs). The theory
#' line has no excess term A and no foreign DNA f. When the overlap HMM makes the calls
#' (\code{ploidy_correction(method = "overlap")}) the dots are coloured by its states.
#'
#' @inheritParams plot_overlap_scatter
#' @param sbird_sce songbird object after \code{ploidy_correction}, \code{copyCall} and
#'   \code{overlap_adjacency_qc} (block model) or \code{adjacency_qc} (or \code{overlap_qc})
#'
#' @return \code{file}, invisibly
#'
#' @examples
#' \dontrun{
#' sbird_sce <- overlap_adjacency_qc(copyCall(ploidy_correction(sbird_sce, g = g)))
#' plot_rate_scatter(sbird_sce, "rate_scatter.pdf", cells = 1:10)
#' }
#' @export
plot_rate_scatter <- function(sbird_sce, file, cells = NULL, states = 1:8, order = TRUE,
                              expectation = c('panel', 'mask'), width = 15, height = 7.5){
  pair_pages(sbird_sce, file, 'rates', cells, states, order, expectation, width, height)
}
