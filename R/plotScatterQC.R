# Observed vs expected counts per bin: overlaps between fragments of different copies, and same-molecule
# neighbours, with the theoretical lines for 1-8 copies.

# Identity-link Poisson fit, y ~ (a +) b x, by iteratively reweighted least squares with variance = mean + v0.
# v0 = 0 gives the Poisson maximum likelihood fit (through the origin: b = sum(y) / sum(x)); v0 > 0 adds a known
# variance per point (the background of the adjacency counts), a quasi-Poisson fit. Variances are floored at 0.5
# so that a fitted mean at or below 0 (a negative free intercept) cannot give a point unbounded weight.
# Returns c(intercept, slope); the intercept is 0 when intercept = FALSE.
pois_fit <- function(x, y, v0 = 0, intercept = TRUE, max_iter = 100, tol = 1e-10){
  if(length(x) < 3) return(c(NA_real_, NA_real_))
  if(!intercept && all(v0 == 0)) return(c(0, sum(y) / sum(x)))
  X <- if(intercept) cbind(1, x) else matrix(x, ncol = 1)
  start <- if(intercept) unname(stats::coef(stats::lm(y ~ x))) else sum(y) / sum(x)
  b <- pois_irls(X, y, v0 = v0, start = start, max_iter = max_iter, tol = tol)
  if(intercept) b else c(0, b)
}

# General identity-link Poisson / quasi-Poisson fit: mean = offset + X b, variance = max(mean, 0) + v0 (floored at
# 0.5). Solved by iteratively reweighted least squares from `start`; returns b, or NAs if it fails.
pois_irls <- function(X, y, offset = 0, v0 = 0, start, max_iter = 100, tol = 1e-10){
  b <- start
  if(any(!is.finite(b))) return(rep(NA_real_, ncol(X)))
  z <- y - offset
  for(i in seq_len(max_iter)){
    w <- 1 / pmax(pmax(offset + drop(X %*% b), 0) + v0, 0.5)
    b_new <- tryCatch(drop(solve(crossprod(X, w * X), crossprod(X, w * z))), error = function(e) NA_real_)
    if(any(!is.finite(b_new))) return(rep(NA_real_, ncol(X)))
    done <- max(abs(b_new - b)) <= tol * max(1, abs(b))
    b <- b_new
    if(done) break
  }
  unname(b)
}

#' scatter_data
#'
#' Per-bin observed and expected counts of one cell for \code{plot_overlap_scatter} and
#' \code{plot_adjacency_scatter}, over the HMM bins (autosomal \code{overlap_bin_set}), and four line fits.
#' The state of a bin is read from the assay \code{hmm_cn} when the object has it. Without it (the default
#' object) the state is the delivered copy number, assay \code{copy}; it is NA for a cell without a
#' call. The state only colours the dots; the fits do not use it.
#'
#' @param sbird_sce songbird object after \code{ploidy_correction} (and \code{copyCall} for the colours of the
#'   default estimate)
#' @param j cell (column index)
#' @param type "overlap" (x = E, y = C) or "adjacency" (x = mu' N(N-1)/L, y = D_sig - 3/26 D_bg)
#' @param mu adjacency constant mu' (needed for "adjacency")
#' @param expectation 'panel' or 'mask' expected counts
#'
#' @return a list:
#'   \itemize{
#'     \item \code{data}: data.frame with x, y, the state of each bin (see above) and v0, the variance of y beyond the
#'       Poisson variance of its mean (adjacency: the background, 3/26 D_bg (1 + 3/26); overlaps: 0);
#'     \item \code{slope}: slope of \code{lm(y ~ 0 + x)}, least squares through the origin, sum(xy) / sum(x^2);
#'     \item \code{ratio}: sum(y) / sum(x) (for overlaps, the cell's pooled ratio over these bins);
#'     \item \code{free}: intercept and slope of the free fit \code{lm(y ~ x)};
#'     \item \code{pois0}: slope of the identity-link Poisson fit through the origin (variance = mean + v0;
#'       for overlaps equal to \code{ratio});
#'     \item \code{pois_free}: intercept and slope of the free identity-link Poisson fit.
#'   }
#' @noRd
scatter_data <- function(sbird_sce, j, type = c('overlap', 'adjacency'), mu = NA_real_, expectation = 'panel'){
  type <- match.arg(type)
  idx <- hmm_rows(sbird_sce)
  an <- SummarizedExperiment::assayNames(sbird_sce)
  col <- function(a) if(a %in% an) SummarizedExperiment::assay(sbird_sce, a)[idx, j] else rep(NA_real_, length(idx))
  E <- col(paste0('overlap_E_', expectation))
  state <- col(state_assay(sbird_sce))
  ok <- is.finite(E) & E > 0
  if(type == 'overlap'){
    x <- E; y <- col('overlap_C'); v0 <- rep(0, length(x))
  }else{
    rd <- SummarizedExperiment::rowData(sbird_sce)
    L <- (rd$end - rd$start + 1)[idx]
    N <- col('overlap_N')
    x <- mu * N * (N - 1) / L
    bg <- 3 / 26 * col('overlap_D_bg')
    y <- col('overlap_D_sig') - bg
    v0 <- bg * (1 + 3 / 26)
  }
  ok <- ok & is.finite(x) & is.finite(y) & is.finite(v0)
  d <- data.frame(x = x[ok], y = y[ok], state = state[ok], v0 = v0[ok])
  enough <- nrow(d) >= 3
  slope <- if(enough) unname(stats::coef(stats::lm(y ~ 0 + x, data = d))) else NA_real_
  ratio <- if(enough) sum(d$y) / sum(d$x) else NA_real_
  free <- if(enough) unname(stats::coef(stats::lm(y ~ x, data = d))) else c(NA_real_, NA_real_)
  pois0 <- if(enough) pois_fit(d$x, d$y, d$v0, intercept = FALSE)[2] else NA_real_
  pois_free <- if(enough) pois_fit(d$x, d$y, d$v0, intercept = TRUE) else c(NA_real_, NA_real_)
  list(data = d, slope = slope, ratio = ratio, free = free, pois0 = pois0, pois_free = pois_free)
}

scatter_pages <- function(sbird_sce, file, type, cells, states, order, expectation, width, height){
  expectation <- match.arg(expectation, c('panel', 'mask'))
  cd <- as.data.frame(SummarizedExperiment::colData(sbird_sce))
  ids <- if(!is.null(colnames(sbird_sce))) colnames(sbird_sce) else paste0('cell_', seq_len(ncol(sbird_sce)))
  pick <- scatter_order(sbird_sce, cells, order)
  val <- function(v, j, default = NA) if(!is.null(cd[[v]])) cd[[v]][j] else default
  pal <- scatter_palette()
  # 1.15.0: the ploidy that made the calls, and what the colours show (HMM state, or the delivered copy number)
  pp <- plot_ploidy(sbird_sce)
  state_lab <- if(state_assay(sbird_sce) == 'hmm_cn') 'HMM state' else 'copy number\n(call)'
  # the four fits: least squares (black) and Poisson (green), through the origin (solid) and free (dot-dash)
  fit_names <- c('lm through (0, 0)', 'Poisson through (0, 0)', 'free lm', 'free Poisson')
  fit_lty <- stats::setNames(c('solid', 'solid', 'dotdash', 'dotdash'), fit_names)
  fit_col <- stats::setNames(c('black', '#1b9e77', 'black', '#1b9e77'), fit_names)

  grDevices::pdf(file, width = width, height = height)
  on.exit(grDevices::dev.off(), add = TRUE)
  mu_all <- plot_adjacency_mu(sbird_sce)             # 1.18.0: the scale of overlap_adjacency_qc with the block model
  for(j in pick){
    g <- val('overlap_g', j, 1); if(!is.finite(g)) g <- 1
    mu <- mu_all[j]
    title <- ids[j]
    if(type == 'adjacency' && !is.finite(mu)){
      graphics::plot.new(); graphics::title(paste0(title, ': no mu\' (run adjacency_qc or overlap_adjacency_qc first)'))
      next
    }
    sd <- scatter_data(sbird_sce, j, type = type, mu = mu, expectation = expectation)
    d <- sd$data
    d$state <- factor(pmin(d$state, 11), levels = 0:11, labels = names(pal))
    slopes <- if(type == 'overlap') g * (states - 1) / states else 1 / states
    # axes follow the data; a line steeper than the data leaves through the top, labelled where it leaves
    xmax <- if(nrow(d)) unname(stats::quantile(d$x, 0.995, na.rm = TRUE)) else 1
    ymax <- if(nrow(d)) 1.15 * unname(stats::quantile(d$y, 0.995, na.rm = TRUE)) else 1
    if(!is.finite(xmax) || xmax <= 0) xmax <- 1
    if(!is.finite(ymax) || ymax <= 0) ymax <- max(slopes) * xmax
    lx <- pmin(xmax, ymax / slopes)
    lines <- data.frame(k = states, slope = slopes, lx = lx, ly = slopes * lx)
    copies <- function(s){
      if(type == 'overlap'){
        r <- s / g; if(is.finite(r) && r < 1) 1 / (1 - r) else NA_real_
      }else{
        if(is.finite(s) && s > 0) 1 / s else NA_real_
      }
    }
    fits <- data.frame(fit = factor(fit_names, levels = fit_names), intercept = c(0, 0, sd$free[1], sd$pois_free[1]),
                       slope = c(sd$slope, sd$pois0, sd$free[2], sd$pois_free[2]))
    fits <- fits[is.finite(fits$intercept) & is.finite(fits$slope), ]
    sub <- sprintf(paste0('through (0, 0): lm slope %.4f = %.2f copies; Poisson slope %.4f = %.2f copies\n',
                          'free: lm y = %.3g + %.4f x (%.2f copies); Poisson y = %.3g + %.4f x (%.2f copies)\n',
                          '%s; cycle %s; %s; %d bins%s'),
                   sd$slope, copies(sd$slope), sd$pois0, copies(sd$pois0),
                   sd$free[1], sd$free[2], copies(sd$free[2]), sd$pois_free[1], sd$pois_free[2], copies(sd$pois_free[2]),
                   ploidy_text(sbird_sce, pp, j), val('cycle_label', j),
                   if(type == 'overlap') sprintf('g = %.3f', g) else sprintf('mu\' = %.1f', mu),
                   nrow(d), qc_failed_text(cd, j))
    xlab <- if(type == 'overlap') 'expected overlapping pairs E (all other fragments on other copies)' else
      'expected same-molecule neighbours if the bin had 1 copy: mu\' N(N-1)/L'
    ylab <- if(type == 'overlap') 'observed overlapping pairs C' else 'observed neighbours: D_sig - 3/26 D_bg'
    theory <- if(type == 'overlap') 'grey dashed: theory, g (k - 1)/k x for k copies' else 'grey dashed: theory, x / k for k copies'
    p <- ggplot2::ggplot(d, ggplot2::aes(x, y)) +
      ggplot2::geom_abline(data = lines, ggplot2::aes(intercept = 0, slope = slope), linetype = 2,
                           colour = 'grey45', linewidth = 0.35) +
      ggplot2::geom_text(data = lines, ggplot2::aes(x = lx, y = ly, label = paste0('k=', k)), hjust = -0.1,
                         vjust = 0, size = 2.6, colour = 'grey30') +
      ggplot2::geom_point(ggplot2::aes(colour = state), size = 0.6, alpha = 0.65) +
      ggplot2::scale_colour_manual(state_lab, values = pal, drop = TRUE, na.value = 'grey70') +
      ggplot2::labs(x = xlab, y = ylab, title = title, subtitle = sub, caption = theory) +
      ggplot2::coord_cartesian(xlim = c(0, xmax * 1.1), ylim = c(if(nrow(d)) min(0, stats::quantile(d$y, 0.005, na.rm = TRUE)) else 0, ymax * 1.03)) +
      ggplot2::theme_bw(base_size = 9) +
      ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(size = 2, alpha = 1), order = 2))
    if(nrow(fits)){
      p <- p + ggplot2::geom_abline(data = fits, ggplot2::aes(intercept = intercept, slope = slope, linetype = fit),
                                    colour = unname(fit_col[as.character(fits$fit)]), linewidth = 0.8) +
        ggplot2::scale_linetype_manual('fit', values = fit_lty, drop = TRUE) +
        ggplot2::guides(linetype = ggplot2::guide_legend(order = 1, override.aes = list(
          colour = unname(fit_col[as.character(fits$fit)]), linewidth = 0.8), keywidth = grid::unit(2.2, 'lines')))
    }
    print(p)
  }
  invisible(file)
}

#' plot_overlap_scatter
#'
#' Writes a PDF with one page per cell: each dot is a bin (autosomal \code{overlap_bin_set} bins used by the
#' overlap HMM), x = the expected count of overlapping fragment pairs E (as if all other fragments were on other
#' copies), y = the observed count C. Dots are coloured by the bin's HMM state, so each colour should follow the
#' line of its copy number; the grey dashed lines are the theoretical relations for 1-8 copies, y = g (k - 1)/k x,
#' with the cell's calibration factor \code{overlap_g}.
#'
#' The default object (block model, no overlap HMM) has no HMM state (no assay \code{hmm_cn}). The dots are then
#' coloured by the delivered copy number (assay \code{copy}; grey for a cell without a call), and the subtitle
#' gives the ploidy that made the calls with its source, for example "ploidy 2.04 (excess)". When \code{copyCall}
#' did not take the calls of the cell from that estimate, the subtitle names what it used (colData
#' \code{copy_anchor}), for example "ploidy 2.04 (excess; calls: peak)". The theory lines have no excess term A
#' and no foreign DNA f: with the block model the bins of k copies follow y = g [1 - (1 - A) k / (k + f)^2] x, a
#' little above the line of k. When the overlap HMM makes the calls (\code{ploidy_correction(method =
#' "overlap")}) the subtitle says "HMM ploidy" and the dots show the HMM states. When \code{overlap_hmm} was run
#' after the default estimate, the dots show its HMM states, and the subtitle still gives the ploidy of the
#' default estimate.
#'
#' Four fits are drawn, and the subtitle gives the copies each slope s implies, 1/(1 - s/g):
#' \itemize{
#'   \item black solid: \code{lm(C ~ 0 + E)}, least squares through the origin. It weights bins by E^2, so it
#'     leans towards the deepest bins;
#'   \item green solid: the Poisson fit through the origin, slope sum C / sum E (the cell's pooled ratio over
#'     these bins, consistent with the HMM's Poisson emissions);
#'   \item black dot-dash: the free least-squares fit \code{lm(C ~ E)}, with intercept;
#'   \item green dot-dash: the free identity-link Poisson fit, C ~ Pois(a + b E), which weights bins by 1/mean
#'     instead of equally.
#' }
#' In tests on diploid G1 cells the free least-squares fit had large negative intercepts (median -34\% of mean
#' C). Most of it came from a handful of extreme high-E bins outside the cell's modal state (least squares
#' weights bins by E^2): within the modal state the intercept was about -3\% of mean C at every copy number, and
#' the free Poisson fit, which weights bins by 1/mean, read about -5\% on all bins. The least-squares line
#' through the origin read 0.15-0.25 copies above sum C / sum E in every group. In a cell with several
#' copy-number states every fit leans towards the high-copy bins, because E grows with the square of the copy
#' number; the fits are a check for uniform cells. Lines steeper than the data leave the panel through the top and
#' are labelled where they leave. The (k - 1)/k lines crowd together above 5 copies: that is where overlaps lose
#' resolution.
#'
#' @param sbird_sce songbird object after \code{ploidy_correction} (and \code{copyCall} for the colours of the
#'   default estimate)
#' @param file path of the PDF to write
#' @param cells cells to plot (logical, indices or column names); NULL = all
#' @param states copy numbers of the theoretical lines
#' @param order TRUE orders cells by cycle label and by the ploidy that made the calls
#' @param expectation 'panel' (default) or 'mask' expected counts (assay \code{overlap_E_panel} or
#'   \code{overlap_E_mask})
#' @param width,height page size in inches
#'
#' @return \code{file}, invisibly
#'
#' @examples
#' \dontrun{
#' sbird_sce <- copyCall(ploidy_correction(sbird_sce, g = g))
#' plot_overlap_scatter(sbird_sce, "overlap_scatter.pdf", cells = 1:10)
#' }
#' @export
plot_overlap_scatter <- function(sbird_sce, file, cells = NULL, states = 1:8, order = TRUE,
                                 expectation = c('panel', 'mask'), width = 9, height = 7){
  scatter_pages(sbird_sce, file, 'overlap', cells, states, order, expectation, width, height)
}

#' plot_adjacency_scatter
#'
#' Writes a PDF with one page per cell: each dot is a bin (autosomal \code{overlap_bin_set} bins), x = the
#' expected count of same-molecule neighbours if the bin had one copy, mu' N(N-1)/L, and y = the observed
#' neighbours above background, D_sig - 3/26 D_bg (\code{count_adjacency}). mu' is colData
#' \code{adjacency_scale} of \code{overlap_adjacency_qc} with the block model, else \code{adj_mu} of
#' \code{adjacency_qc}; a cell without it gets a blank page that says so.
#' Neighbours come from the same copy, so the expected count falls as 1/k: the grey dashed lines are y = x/k for
#' 1-8 copies. Dots are coloured by the bin's HMM state, or by the delivered copy number (assay \code{copy}) when
#' the object has no assay \code{hmm_cn} (see \code{plot_overlap_scatter}).
#'
#' The same four fits as in \code{plot_overlap_scatter} are drawn (black: least squares; green: identity-link
#' Poisson; solid: through the origin; dot-dash: free), and the subtitle gives the copies each slope implies
#' (1/slope). y is background-subtracted and can be negative, so the Poisson fits are quasi-Poisson: the variance
#' of each bin is its fitted mean plus the variance of the background, 3/26 D_bg (1 + 3/26). All fits lean towards
#' high-copy bins in cells with several states. The mu' of the X-Y line of \code{adjacency_qc} can be off: in
#' tests that line's intercept was 1.00-1.04 against g = 0.977 from G2 controls, so mu', and with it every k line,
#' may be off by a few percent.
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
#' plot_adjacency_scatter(sbird_sce, "adjacency_scatter.pdf", cells = 1:10)
#' }
#' @export
plot_adjacency_scatter <- function(sbird_sce, file, cells = NULL, states = 1:8, order = TRUE,
                                   expectation = c('panel', 'mask'), width = 9, height = 7){
  scatter_pages(sbird_sce, file, 'adjacency', cells, states, order, expectation, width, height)
}
