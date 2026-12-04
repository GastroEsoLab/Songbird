# songbird_chip.R: run the default Songbird pipeline on one DLP+ chip, from per-cell fragment files to copy numbers,
# QC verdicts and clones.
#
# Usage:
#   Rscript songbird_chip.R <config.R> all              # every stage in order (stages pre and call run the samples in parallel)
#   Rscript songbird_chip.R <config.R> pre  <sample>    # one stage of one sample
#   Rscript songbird_chip.R <config.R> twins            # one chip-level stage
#   Rscript songbird_chip.R <config.R> figures [sample|chip]  # redraw figures from the saved objects (nothing recomputed)
#
# The config file is an R file that defines a list `cfg`; start from config_template.R next to this script.
# Find the installed copy with system.file("scripts", package = "Songbird").
#
# Stages (each reads the outputs of the stages before it from <out_dir>/rds):
#   pre   (per sample)  process.batch(), well metadata, dispense_blocks(), fit_overlap_g_pairs(), count_crossings(),
#                       sphase_score() when a replication-timing track is given
#   twins (per chip)    chip_wells() over the wells of ALL samples of the chip, count_twins(), fit_chip_contamination()
#   call  (per sample)  add_contamination(), hop_donor_profile() (needs stage pre of every sample), ploidy_correction(),
#                       copyCall(), identify_subclones(), cell_cycle_label(), overlap_qc(), overlap_adjacency_qc(),
#                       ploidy_mode_qc(), depth_dispersion(), cell_qc_score(), qc_overall(), figures
#   final (per chip)    clones matched across the samples of the chip, chip table, plate maps (24 values and the fit)
#   figures (optional)  the figures of stages call and final again, from rds/ (cfg$figures: "summary" or "all")
#
# Outputs in <out_dir>: rds/ (objects; they carry cell IDs), results/ (tables), figures/, logs/ (one log per stage
# and sample; steps_<stage>_<sample>.tsv lists every step with its time and a one-line summary).
# Every step is required: a missing input or a failed step stops the run with an error.

suppressPackageStartupMessages({
  library(data.table)
  library(SummarizedExperiment)
  library(SingleCellExperiment)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("usage: Rscript songbird_chip.R <config.R> <all|pre|twins|call|final|figures> [sample|chip]")
config_file <- normalizePath(args[1], mustWork = TRUE)
STAGE <- args[2]
SAMPLE <- if (length(args) >= 3) args[3] else NA_character_
if (!STAGE %in% c("all", "pre", "twins", "call", "final", "figures")) stop("unknown stage: ", STAGE)

# ---------- configuration ----------
cfg_env <- new.env()
sys.source(config_file, envir = cfg_env)
if (!exists("cfg", envir = cfg_env, inherits = FALSE)) stop("the config file must define a list `cfg`")
defaults <- list(genome = "hg38", bedpe_pattern = "\\.bedpe(\\.gz)?$", lib = NULL, pkg_path = NULL,
                 cpu = list(pre = 8L, twins = 8L, call = 8L), parallel_samples = 2L,
                 g_pairs = 40L, dispense = list(), control_wells = NULL, twins_chr_cores = 2L,
                 rt_track = NULL, rt_cell_type = "mean", cells_per_well = 1,
                 figures = "summary", chip_clones = TRUE, reuse_batch = TRUE, quiet = FALSE)
cfg <- utils::modifyList(defaults, get("cfg", envir = cfg_env))
for (nm in c("out_dir", "chip", "samples")) if (is.null(cfg[[nm]])) stop("cfg$", nm, " is required")
if (!cfg$figures %in% c("none", "summary", "all")) stop("cfg$figures must be 'none', 'summary' or 'all'")
SAMPLES <- names(cfg$samples)
if (is.null(SAMPLES) || anyDuplicated(SAMPLES) || any(!nzchar(SAMPLES))) stop("cfg$samples must be a list named by sample")

# ---------- the package ----------
if (!is.null(cfg$lib)) .libPaths(c(cfg$lib, .libPaths()))
if (!is.null(cfg$pkg_path)) {
  suppressMessages(pkgload::load_all(cfg$pkg_path, quiet = TRUE, helpers = FALSE))
} else {
  suppressPackageStartupMessages(library(Songbird))
}

# ---------- helpers ----------
dir_of <- function(...) { d <- file.path(cfg$out_dir, ...); dir.create(d, showWarnings = FALSE, recursive = TRUE); d }
rdsf <- function(n) file.path(dir_of("rds"), n)
resf <- function(n) file.path(dir_of("results"), n)
say <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")), sprintf(...), "\n", sep = "")
tab <- function(x) { t <- table(x, useNA = "ifany"); paste(sprintf("%s %d", names(t), as.integer(t)), collapse = ", ") }
q3 <- function(x, d = 2) {
  x <- as.numeric(x); x <- x[is.finite(x)]
  if (!length(x)) return("-")
  sprintf(paste0("%.", d, "f [%.", d, "f, %.", d, "f]"), stats::median(x), stats::quantile(x, 0.1), stats::quantile(x, 0.9))
}
must_exist <- function(path, what) {
  if (is.null(path)) return(invisible(NULL))
  miss <- path[!file.exists(path)]
  if (length(miss)) stop(what, " not found: ", paste(miss, collapse = ", "))
}
bedpe_files <- function(s) {
  d <- cfg$samples[[s]]$bedpe_dir
  if (is.null(d) || !dir.exists(d)) stop("sample ", s, ": bedpe_dir not found: ", d)
  f <- sort(list.files(d, pattern = cfg$bedpe_pattern, full.names = TRUE))
  if (!length(f)) stop("sample ", s, ": no files matching ", cfg$bedpe_pattern, " in ", d)
  f
}
STEPS <- list()
# one analysis step: runs it, records its time and a one-line summary; any error stops the run
step <- function(tag, name, expr, result = function(x) "") {
  t0 <- Sys.time(); n_warn <- 0L
  # cfg$quiet = TRUE keeps package warnings and messages (which can name cells) out of the log; only the number of
  # warnings is recorded
  out <- withCallingHandlers(expr,
    warning = function(w) {
      n_warn <<- n_warn + 1L
      if (!isTRUE(cfg$quiet)) say("  warning in %s: %s", name, substr(conditionMessage(w), 1, 300))
      invokeRestart("muffleWarning") },
    message = function(m) if (isTRUE(cfg$quiet)) invokeRestart("muffleMessage"))
  r <- tryCatch(result(out), error = function(e) paste("summary failed:", conditionMessage(e)))
  STEPS[[length(STEPS) + 1L]] <<- data.table(sample = tag, stage = STAGE, step = length(STEPS) + 1L, name = name,
    minutes = round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), warnings = n_warn, result = r)
  fwrite(rbindlist(STEPS), file.path(dir_of("logs"), sprintf("steps_%s_%s.tsv", STAGE, tag)), sep = "\t")
  say("%s: %s (%.1f min) %s", tag, name, STEPS[[length(STEPS)]]$minutes, r)
  out
}

# ---------- figures ----------
# Figures of one sample, drawn from its full object (stage call, and stage figures, which recomputes nothing).
# cfg$figures = "summary": 01 summary pages, 02 heatmap by clone and 02a-02d the clone heatmap with QC and cell-state
# annotation (plot_clone_heatmap: all cells / qc_overall pass only / G1 only / both); "all" adds 03-09. Files
# figures/<sample>/<nn>_<name>_<sample>.pdf; the list with time, warnings and size in results/figures_<sample>.tsv.
# The figures are drawn in parallel (up to cfg$cpu$call at once); a figure that fails leaves the others and stops
# the run afterwards with its name.
fig_summary <- function(S, tag, file) {
  okabe <- c(pass = "#009E73", warn = "#E69F00", fail = "#D55E00")
  cyc_col <- c(G1 = "#1b9e77", S = "#d95f02", between = "#e6ab02", G2 = "#7570b3", ">G2" = "#e7298a")
  cyc_lv <- Songbird:::cycle_levels
  th <- theme_bw(base_size = 11) + theme(panel.grid.minor = element_blank(), legend.position = "bottom")
  BM <- S4Vectors::metadata(S)$block_model
  lo <- if (is.numeric(BM$settings$min_fragments)) BM$settings$min_fragments else 1e5
  hi <- if (is.numeric(BM$settings$deep_fragments)) BM$settings$deep_fragments else 3e5
  fmt <- function(x) format(x, big.mark = ",", scientific = FALSE)
  d <- as.data.table(as.data.frame(colData(S)))
  d[, called := colSums(is.finite(as.matrix(assay(S, "copy")))) > 0]
  d[, verdict := factor(ifelse(is.na(qc_overall), "fail", as.character(qc_overall)), names(okabe))]
  has <- function(...) all(c(...) %in% names(d))
  dc <- d[called == TRUE]
  grDevices::pdf(file, width = 11, height = 7); on.exit(grDevices::dev.off())
  print(ggplot(d, aes(overlap_fragments)) + geom_histogram(bins = 60, fill = "#0072B2") + geom_vline(xintercept = c(lo, hi), linetype = 2) +
    scale_x_log10() + th + labs(title = paste(tag, "- fragments per cell"),
    subtitle = sprintf("Dashed lines: %s fragments (below: no call) and %s (below: called with the block constants of the deeper cells, flagged low_depth).", fmt(lo), fmt(hi)),
    x = "fragments in the bins of the fit", y = "cells"))
  print(ggplot(dc, aes(corr.ploidy, fill = verdict)) + geom_histogram(binwidth = 0.05) + scale_fill_manual(values = okabe, drop = FALSE) + th +
    labs(title = paste(tag, "- ploidy of the cells with a call"), x = "ploidy (mean copy number, corr.ploidy)", y = "cells"))
  print(ggplot(dc, aes(overlap_fragments, corr.ploidy, colour = verdict)) + geom_point(size = 0.9, alpha = 0.7) + geom_vline(xintercept = hi, linetype = 2) +
    scale_x_log10() + scale_colour_manual(values = okabe, drop = FALSE) + th + labs(title = paste(tag, "- ploidy against depth"), x = "fragments", y = "ploidy"))
  cs <- as.data.table(BM$constants)
  if (nrow(cs)) {
    cs[, block := factor(block, levels = unique(block))]
    print(ggplot(cs, aes(block, phi_b)) + geom_col(fill = "#0072B2", width = 0.6) + geom_errorbar(aes(ymin = phi_boot_lo, ymax = phi_boot_hi), width = 0.2) + th +
      labs(title = paste(tag, "- ambient DNA per dispense block (phi_b)"),
           subtitle = "Copies of free DNA in the well, with the profile of the block's average cell. Bars: fitted by profile likelihood; whiskers: bootstrap over the block's cells (95%).",
           x = "dispense block (rows)", y = "phi_b (copies)"))
    print(ggplot(cs, aes(block, A_b)) + geom_col(fill = "#0072B2", width = 0.6) + geom_text(aes(label = sprintf("%d cells", cells_ok)), vjust = -0.4, size = 3) + th +
      labs(title = paste(tag, "- one-molecule overlaps per dispense block (A_b)"),
           subtitle = "Share of same-molecule fragment pairs that overlap anyway (half-site Tn5 insertions), measured from crossings. Labels: deep cells with status ok, not S phase.",
           x = "dispense block (rows)", y = "A_b"))
  }
  pr <- as.data.table(BM$profile)
  if (nrow(pr) && all(c("phi", "rel", "block") %in% names(pr))) print(ggplot(pr[block != "(pooled)"], aes(phi, rel, colour = block)) + geom_line() + geom_point(size = 0.8) +
    scale_y_continuous(trans = scales::pseudo_log_trans(sigma = 1, base = 10)) + th +
    labs(title = paste(tag, "- profile likelihood of the ambient amount"),
         subtitle = "Summed log-likelihood of the block's deep cells, each called anew at every value, minus its maximum (signed log scale). The top of each curve is phi_b.",
         x = "ambient amount tried (copies)", y = "log-likelihood below the best"))
  if (has("f_ambient", "f_hopping", "block_id")) print(ggplot(dc, aes(corr.ploidy, f_ambient + f_hopping, colour = factor(block_id))) + geom_point(size = 0.8, alpha = 0.7) + th +
    labs(title = paste(tag, "- foreign DNA per cell (f = ambient + hopping)"),
         subtitle = "In copies, as used in the expected overlap rate. Hopping grows with the cell's own ploidy by construction.", x = "ploidy", y = "f (copies)", colour = "block"))
  if (has("A_status", "scale_lead", "qc_low_depth")) print(ggplot(dc, aes(A_status, pmin(scale_lead, 1000), fill = A_status)) + geom_boxplot(outlier.size = 0.4) +
    scale_y_continuous(trans = scales::pseudo_log_trans(sigma = 1, base = 10), breaks = c(0, 1, 5, 10, 100, 1000)) + scale_fill_brewer(palette = "Dark2") +
    facet_wrap(~ifelse(qc_low_depth %in% TRUE, paste("below", fmt(hi), "fragments"), paste(fmt(hi), "fragments and more"))) + th +
    labs(title = paste(tag, "- lead of the chosen scale over the next best"),
         subtitle = "Log-likelihood units (capped at 1,000). A small lead means the scale was decided with little support.", x = "status", y = "scale_lead"))
  if (has("overlap_agreement", "adjacency_agreement", "qc_overlap_adjacency")) print(ggplot(dc[is.finite(overlap_agreement)],
      aes(overlap_agreement, adjacency_agreement, colour = qc_overlap_adjacency %in% TRUE)) + geom_point(size = 0.8, alpha = 0.7) +
    scale_colour_manual(values = c(`FALSE` = "#0072B2", `TRUE` = "#D55E00")) + th +
    labs(title = paste(tag, "- do the segments' overlaps and neighbours support the calls?"),
         subtitle = "Share of a cell's fitted bins whose segment reads within 0.5 copies of its call, by overlaps (x) and by same-molecule neighbours (y).",
         x = "overlap agreement", y = "adjacency agreement", colour = "flag overlap_adjacency"))
  print(ggplot(d, aes(verdict, fill = verdict)) + geom_bar() + scale_fill_manual(values = okabe, drop = FALSE) +
    facet_wrap(~ifelse(called, "cells with a call", "cells without a call")) + th + labs(title = paste(tag, "- QC verdict (qc_overall)"), x = NULL, y = "cells"))
  fl <- data.table(flag = unlist(strsplit(as.character(d$qc_overall_flags), ";", fixed = TRUE)))[!is.na(flag) & nzchar(flag), .N, by = flag]
  if (nrow(fl)) print(ggplot(fl, aes(reorder(flag, N), N)) + geom_col(fill = "#0072B2") + coord_flip() + th +
    labs(title = paste(tag, "- QC flags"), subtitle = "A cell can carry several flags.", x = NULL, y = "cells"))
  if (has("subclone", "cycle_label")) {
    dk <- d[!is.na(subclone)]
    print(ggplot(dk, aes(factor(subclone), corr.ploidy, colour = factor(cycle_label, levels = cyc_lv))) + geom_jitter(width = 0.25, height = 0, size = 0.7, alpha = 0.7) +
      scale_colour_manual(values = cyc_col, na.value = "grey60", drop = FALSE) + th +
      labs(title = paste(tag, "- ploidy per clone, coloured by cell-cycle label"),
           subtitle = "Clone 0 holds cells that fit no clone. S from the replication-timing scorer only; G1/between/G2/>G2 from the ploidy relative to the G1 peak of the clone.",
           x = "clone", y = "ploidy", colour = "cycle label"))
    print(ggplot(dc, aes(corr.ploidy, fill = factor(cycle_label, levels = cyc_lv))) + geom_histogram(binwidth = 0.05) +
      scale_fill_manual(values = cyc_col, na.value = "grey60", drop = FALSE) + th +
      labs(title = paste(tag, "- cell cycle label (label only, changes no call)"), x = "ploidy", y = "cells", fill = "cycle label"))
    core_col <- scale_colour_manual(values = c(`TRUE` = "#0072B2", `FALSE` = "#E69F00"))
    if (has("subclone_mismatch", "subclone_core")) print(ggplot(dk, aes(factor(subclone), subclone_mismatch, colour = subclone_core)) +
      geom_jitter(width = 0.25, height = 0, size = 0.7, alpha = 0.7) + core_col + th +
      labs(title = paste(tag, "- fit of each cell to its nearest clone"),
           subtitle = "Median absolute residual in copies after the compression fit. Clone 0: above max(0.5, 4 x the cell's window noise x the clone's level).",
           x = "clone", y = "residual (copies)", colour = "core cell"))
    if (has("subclone_compression", "subclone_core")) print(ggplot(dk, aes(factor(subclone), subclone_compression, colour = subclone_core)) +
      geom_jitter(width = 0.25, height = 0, size = 0.7, alpha = 0.7) + core_col + th +
      labs(title = paste(tag, "- compression of each cell's profile towards its nearest clone"),
           subtitle = "1 = the clone's shape; below 1 = flattened (ambient DNA, a doublet with a normal cell); limits 0.4-1.25; a flat (normal) clone gets 1.",
           x = "clone", y = "compression s", colour = "core cell"))
  }
  invisible(NULL)
}

draw_sample_figures <- function(S, tag) {
  fd <- dir_of("figures", tag); pf <- function(n) file.path(fd, paste0(n, "_", tag, ".pdf"))
  called <- colSums(is.finite(as.matrix(assay(S, "copy")))) > 0
  pdf_of <- function(n, w, h, draw) function() { grDevices::pdf(pf(n), width = w, height = h); on.exit(grDevices::dev.off()); draw() }
  figs <- list(
    "01_summary" = function() fig_summary(S, tag, pf("01_summary")),
    "02_heatmap_copy_by_subclone" = pdf_of("02_heatmap_copy_by_subclone", 16, 11, function()
      plot_heatmap(S[, called], assay_name = "copy", row_split = S$subclone[called],
                   plot_title = paste(tag, "- copy number, cells with a call, split by clone (0 = fits no clone)"))))
  # the clone heatmap with QC and cell-state annotation, in the four combinations of the two selections
  sel4 <- list("02a_clone_heatmap_all_cells" = c(FALSE, FALSE), "02b_clone_heatmap_high_quality" = c(TRUE, FALSE),
               "02c_clone_heatmap_G1" = c(FALSE, TRUE), "02d_clone_heatmap_high_quality_G1" = c(TRUE, TRUE))
  for (n in names(sel4)) figs[[n]] <- local({ n <- n; s <- sel4[[n]]; function() {
    hq <- s[1]; g1 <- s[2]
    plot_clone_heatmap(S, pf(n), high_quality = hq, g1_only = g1, plot_title = paste(tag, "- copy number by clone"))
  } })
  if (cfg$figures == "all") figs <- c(figs, list(
    "03_heatmaps_six_estimates" = function() plot_cn_heatmaps(S, pf("03_heatmaps_six_estimates")),
    "04_profiles_per_cell" = function() plot_cn_qc(S, pf("04_profiles_per_cell")),
    "05_overlap_scatter" = function() plot_overlap_scatter(S, pf("05_overlap_scatter")),
    "06_adjacency_scatter" = function() plot_adjacency_scatter(S, pf("06_adjacency_scatter")),
    "07_count_scatter" = function() plot_count_scatter(S, pf("07_count_scatter")),
    "08_rate_scatter" = function() plot_rate_scatter(S, pf("08_rate_scatter")),
    "09_plot_cell" = pdf_of("09_plot_cell", 12, 4.5, function() {
      SC <- S[, called]
      for (cl in colnames(SC)) { p <- plot_cell(SC, cl, return_plot = TRUE); if (inherits(p, "ggplot")) print(p) } })))
  res <- parallel::mclapply(names(figs), function(n) {
    t1 <- Sys.time(); nw <- 0L
    st <- tryCatch({
      withCallingHandlers(figs[[n]](), warning = function(w) { nw <<- nw + 1L; invokeRestart("muffleWarning") },
                          message = function(m) invokeRestart("muffleMessage"))
      "ok" }, error = function(e) paste("FAILED:", substr(conditionMessage(e), 1, 300)))
    data.table(sample = tag, figure = n, minutes = round(as.numeric(difftime(Sys.time(), t1, units = "mins")), 1), warnings = nw,
               status = st, MB = if (file.exists(pf(n))) round(file.size(pf(n)) / 1e6, 1) else NA_real_)
  }, mc.cores = max(1L, min(length(figs), as.integer(cfg$cpu$call))), mc.preschedule = FALSE)
  bad <- !vapply(res, is.data.table, TRUE)
  FG <- rbindlist(c(res[!bad], lapply(names(figs)[bad], function(n) data.table(sample = tag, figure = n, minutes = NA_real_, warnings = NA_integer_,
                                                                             status = "FAILED: the worker process died", MB = NA_real_))))
  fwrite(FG, resf(paste0("figures_", tag, ".tsv")), sep = "\t")
  if (any(FG$status != "ok")) stop("figure(s) failed: ", paste(FG[status != "ok", paste(figure, status)], collapse = "; "))
  FG
}

# Plate maps of the chip, one page per value (as in the analyses before 1.20.1), then the two pages of the contamination
# fit. 0/1 pages: called (copy_anchor "excess"), qc_pass_overall, flag_s_phase, flag_low_depth, flag_overlap_adjacency,
# status_ok (A_status "ok"). The clone page is categorical: the clones matched across the samples (clone_cells: cell_id,
# subclone_chip) when given, else the clone of each sample with the sample name (clone numbers are per sample).
draw_plate_maps <- function(FULL, FIT, clone_cells = NULL) {
  OBJ <- lapply(FULL, function(S) {
    for (a in assayNames(S)) assay(S, a) <- NULL
    S$called <- as.numeric(S$copy_anchor %in% "excess"); S$qc_pass_overall <- as.numeric(S$qc_overall %in% "pass")
    S$flag_s_phase <- as.numeric(S$s_phase %in% TRUE); S$flag_low_depth <- as.numeric(S$qc_low_depth %in% TRUE)
    S$flag_overlap_adjacency <- as.numeric(S$qc_overlap_adjacency %in% TRUE); S$status_ok <- as.numeric(S$A_status %in% "ok")
    S })
  CT <- chip_table(OBJ, experiment = names(OBJ)); rm(OBJ)
  vals <- intersect(c("overlap_fragments", "called", "corr.ploidy", "status_ok", "scale_lead", "block_A", "block_phi", "block_h",
                      "f_ambient", "f_hopping", "cross_rho", "overlap_misfit", "qc_pass_overall", "flag_s_phase", "flag_low_depth",
                      "flag_overlap_adjacency", "overlap_agreement", "adjacency_agreement", "depth_cv2", "dup_rate", "contam_hop",
                      "contam_line", "contam_local"), names(CT))
  vals <- vals[vapply(vals, function(v) is.numeric(CT[[v]]), TRUE)]
  if (!is.null(clone_cells)) {
    x <- clone_cells$subclone_chip[match(CT$cell_id, clone_cells$cell_id)]
    CT$clone <- ifelse(is.na(x), NA_character_, ifelse(x == 0, "0 (fits no clone)", paste("chip clone", x)))
  } else if ("subclone" %in% names(CT)) {
    CT$clone <- ifelse(is.na(CT$subclone), NA_character_, ifelse(CT$subclone == 0, "0 (fits no clone)", paste(CT$experiment, "clone", CT$subclone)))
  }
  if ("clone" %in% names(CT)) vals <- c(vals, "clone")
  f <- file.path(dir_of("figures", "chip"), paste0("10_plate_maps_", cfg$chip, ".pdf"))
  plot_chip_qc(CT, f, values = vals, fit = FIT)
  f
}
# the clones matched across samples, as written by stage final (NULL when it did not match them)
chip_clone_cells <- function() {
  f <- resf("chip_clone_cells.tsv.gz")
  if (isTRUE(cfg$chip_clones) && length(SAMPLES) > 1 && file.exists(f)) fread(f, select = c("cell_id", "subclone_chip")) else NULL
}
fig_result <- function(FG) sprintf("%d figure(s), %.1f MB", nrow(FG), sum(FG$MB, na.rm = TRUE))

# ---------- stage all: run the stages in order, samples in parallel ----------
if (STAGE == "all") {
  script <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))
  run_child <- function(stage, sample = NULL) {
    log <- file.path(dir_of("logs"), paste0(stage, if (!is.null(sample)) paste0("_", sample), ".log"))
    st <- system2(file.path(R.home("bin"), "Rscript"), c(shQuote(script), shQuote(config_file), stage, if (!is.null(sample)) shQuote(sample)),
                  stdout = log, stderr = log)
    if (st != 0) stop("stage ", stage, if (!is.null(sample)) paste0(" of ", sample), " failed (exit ", st, "); see ", log)
    say("stage %s%s done", stage, if (!is.null(sample)) paste0(" of ", sample) else "")
  }
  per_sample <- function(stage) {
    st <- parallel::mclapply(SAMPLES, function(s) tryCatch({ run_child(stage, s); "ok" }, error = function(e) conditionMessage(e)),
                             mc.cores = min(length(SAMPLES), cfg$parallel_samples), mc.preschedule = FALSE)
    bad <- unlist(st)[unlist(st) != "ok"]
    if (length(bad)) stop(paste(bad, collapse = "\n"))
  }
  say("chip %s: %d sample(s) (%s); output %s", cfg$chip, length(SAMPLES), paste(SAMPLES, collapse = ", "), cfg$out_dir)
  per_sample("pre"); run_child("twins"); per_sample("call"); run_child("final")
  say("all stages finished")
  quit(save = "no", status = 0)
}

say("Songbird %s, chip %s, stage %s%s", as.character(utils::packageVersion("Songbird")), cfg$chip, STAGE,
    if (!is.na(SAMPLE)) paste0(", sample ", SAMPLE) else "")
if (STAGE %in% c("pre", "call") && !(SAMPLE %in% SAMPLES)) stop("stage ", STAGE, " needs a sample of cfg$samples")
if (STAGE == "figures" && !is.na(SAMPLE) && !(SAMPLE %in% c(SAMPLES, "chip"))) stop("stage figures: ", SAMPLE, " is neither a sample of cfg$samples nor 'chip'")
if (cfg$figures != "none") suppressPackageStartupMessages(library(ggplot2))

# ================= stage pre (per sample) =================
if (STAGE == "pre") {
  sc <- cfg$samples[[SAMPLE]]; n_cpu <- as.integer(cfg$cpu$pre)
  files <- bedpe_files(SAMPLE)
  must_exist(sc$alignment_metrics, "alignment metrics"); must_exist(sc$hmmcopy_metrics, "hmmcopy metrics")
  must_exist(cfg$rt_track, "replication-timing track")

  # 1. fragments to counts. The cached object is reused only when it was made from the same files with the same
  #    package version and settings.
  key <- list(files = files, sizes = unname(file.size(files)), version = as.character(utils::packageVersion("Songbird")),
              genome = cfg$genome)
  bf <- rdsf(paste0("batch_", SAMPLE, ".rds"))
  S <- step(SAMPLE, "process.batch", {
    cached <- if (isTRUE(cfg$reuse_batch) && file.exists(bf)) readRDS(bf) else NULL
    if (!is.null(cached) && identical(attr(cached, "songbird_run_key"), key)) { say("  reusing %s", bf); cached } else {
      x <- process.batch(bedpes = files, genome = cfg$genome, n_cpu = n_cpu)
      attr(x, "songbird_run_key") <- key; saveRDS(x, bf); x }
  }, function(S) sprintf("%d fragment files (%.1f GB) -> %d cells x %d bins", length(files), sum(file.size(files)) / 1e9, ncol(S), nrow(S)))
  attr(S, "songbird_run_key") <- NULL

  # 2. well metadata (DLP metrics): chip positions and read totals
  if (!is.null(sc$alignment_metrics) || !is.null(sc$hmmcopy_metrics)) {
    S <- step(SAMPLE, "well metadata", add_well_metadata(S, read_well_metadata(sc$alignment_metrics, sc$hmmcopy_metrics, cell_ids = colnames(S))),
              function(S) sprintf("well columns: %s", paste(grep("^well_", names(colData(S)), value = TRUE), collapse = ", ")))
  }

  # 3. dispense blocks, calibration factor g, crossings, S phase
  S <- step(SAMPLE, "dispense blocks", do.call(dispense_blocks, c(list(S), cfg$dispense)), function(S) sprintf("blocks: %s", tab(S$dispense_block)))
  G <- step(SAMPLE, "calibration factor g", fit_overlap_g_pairs(S, n_pairs = as.integer(cfg$g_pairs), n_cpu = n_cpu),
            function(G) sprintf("g = %.4f [%.4f, %.4f] from %d pairs of %d cells", G$g, G$lo, G$hi, G$n_pairs, G$n_cells))
  S$overlap_g <- G$g
  saveRDS(G[c("g", "lo", "hi", "se", "n_pairs", "n_cells", "params")], rdsf(paste0("g_", SAMPLE, ".rds")))
  S <- step(SAMPLE, "crossings", count_crossings(S, n_cpu = n_cpu),
            function(S) sprintf("cells counted %d; crossings per 1,000 fragments %s", sum(is.finite(S$cross_pairs)), q3(1000 * S$cross_rho)))
  if (!is.null(cfg$rt_track)) {
    S <- step(SAMPLE, "S phase", sphase_score(S, bin_rt_track(S, cfg$rt_track, cell_type = cfg$rt_cell_type),
                                              cells_per_well = cfg$cells_per_well, n_cpu = n_cpu),
              function(S) sprintf("scored %d; S-phase cells %d", sum(!is.na(S$s_phase)), sum(S$s_phase %in% TRUE)))
  } else say("%s: no replication-timing track: no S-phase flag (cells in S phase stay in the block constants and the clone cores)", SAMPLE)
  saveRDS(S, rdsf(paste0("pre_", SAMPLE, ".rds")))
  say("stage pre finished")
  quit(save = "no", status = 0)
}

# ================= stage twins (per chip) =================
if (STAGE == "twins") {
  files <- lapply(setNames(SAMPLES, SAMPLES), bedpe_files)
  hmm <- unlist(lapply(cfg$samples, `[[`, "hmmcopy_metrics"))
  if (length(hmm) < length(SAMPLES)) stop("stage twins needs hmmcopy_metrics for every sample (read totals per well)")
  must_exist(hmm, "hmmcopy metrics")
  W <- step("chip", "wells of the chip", {
    ex <- well_exposure(read_well_metadata(hmmcopy_metrics = hmm))
    chip_wells(unlist(files, use.names = FALSE), experiment = rep(SAMPLES, lengths(files)), M = ex, control = cfg$control_wells)
  }, function(W) sprintf("wells %d; read totals missing %d; sequenced share missing %d", nrow(W), sum(!is.finite(W$M)), sum(!is.finite(W$s))))
  TW <- step("chip", "twins", count_twins(W, n_cpu = as.integer(cfg$cpu$twins), chr_cores = as.integer(cfg$twins_chr_cores)),
             function(tw) sprintf("%.0f fragment keys, %.0f shared; autosomes only: %s", tw$params$n_keys, tw$params$shared_keys, tw$params$autosomes_only))
  saveRDS(TW, rdsf("chip_twins.rds"))
  FIT <- step("chip", "contamination fit", fit_chip_contamination(TW),
              function(f) sprintf("converged %s; scale %s; wells in the fit %d", f$converged, f$scale, sum(f$wells$in_fit)))
  saveRDS(FIT, rdsf("chip_contamination.rds"))
  say("stage twins finished")
  quit(save = "no", status = 0)
}

# ================= stage call (per sample) =================
if (STAGE == "call") {
  n_cpu <- as.integer(cfg$cpu$call)
  S <- readRDS(rdsf(paste0("pre_", SAMPLE, ".rds")))
  g <- unique(S$overlap_g); if (length(g) != 1 || !is.finite(g)) stop("no calibration factor g in the pre object")
  FIT <- readRDS(rdsf("chip_contamination.rds"))
  S <- step(SAMPLE, "index hopping", add_contamination(S, FIT), function(S) sprintf("hopped share h %s", q3(S$contam_hop, 4)))
  DP <- step(SAMPLE, "donor profile", {
    prof <- lapply(setNames(SAMPLES, SAMPLES), function(s) average_profile(if (s == SAMPLE) S else readRDS(rdsf(paste0("pre_", s, ".rds")))))
    hop_donor_profile(S, FIT, prof) })
  S <- step(SAMPLE, "scale and copy numbers (block model)", ploidy_correction(S, g = g, n_cpu = n_cpu, block_args = list(donor_profile = DP)),
            function(S) sprintf("ploidy_source: %s; ploidy %s; A_status: %s", tab(S$ploidy_source), q3(S$corr.ploidy), tab(S$A_status)))
  rm(DP); invisible(gc())
  S <- step(SAMPLE, "copy calls", copyCall(S, n_cpu = n_cpu), function(S) sprintf("copy_anchor: %s", tab(S$copy_anchor)))
  S <- step(SAMPLE, "clones", identify_subclones(S), function(S) sprintf("clones: %s", tab(S$subclone)))
  S <- step(SAMPLE, "cell-cycle label", cell_cycle_label(S), function(S) sprintf("cycle_label: %s", tab(S$cycle_label)))
  S <- step(SAMPLE, "overlap QC", overlap_qc(S))
  S <- step(SAMPLE, "overlaps against adjacency", overlap_adjacency_qc(S), function(S) sprintf("flagged %d", sum(S$qc_overlap_adjacency %in% TRUE)))
  S <- step(SAMPLE, "ploidy modes", ploidy_mode_qc(S), function(S) sprintf("off-mode cells %d", sum(S$qc_off_mode %in% TRUE)))
  # descriptive only (no verdict or call uses it): read-depth noise per cell, depth_cv2, depth_index, depth_cv2_bins
  S <- step(SAMPLE, "depth dispersion", depth_dispersion(S), function(S) sprintf("depth_cv2 %s", q3(S$depth_cv2, 3)))
  S <- step(SAMPLE, "well QC score", cell_qc_score(S), function(S) sprintf("qc_class: %s", tab(S$qc_class)))
  S <- step(SAMPLE, "overall verdict", qc_overall(S), function(S) sprintf("qc_overall: %s", tab(S$qc_overall)))
  saveRDS(S, rdsf(paste0("full_", SAMPLE, ".rds")))

  # tables
  BM <- S4Vectors::metadata(S)$block_model
  fwrite(data.table(sample = SAMPLE, as.data.table(BM$constants)), resf(paste0("block_constants_", SAMPLE, ".tsv")), sep = "\t")
  cd <- as.data.frame(colData(S))
  keep <- names(cd)[vapply(cd, function(v) is.atomic(v), TRUE)]
  fwrite(data.table(sample = SAMPLE, cell_id = colnames(S), cd[, keep, drop = FALSE]), resf(paste0("cells_", SAMPLE, ".tsv.gz")), sep = "\t")
  sm <- S4Vectors::metadata(S)$clones$subclone$samples[[1]]
  if (!is.null(sm$clones)) fwrite(data.table(sample = SAMPLE, sm$clones), resf(paste0("clones_", SAMPLE, ".tsv")), sep = "\t")

  # figures (redraw later without recomputing: stage figures)
  if (cfg$figures != "none") step(SAMPLE, paste0("figures (", cfg$figures, ")"), draw_sample_figures(S, SAMPLE), fig_result)
  say("stage call finished")
  quit(save = "no", status = 0)
}

# ================= stage final (per chip) =================
if (STAGE == "final") {
  FULL <- lapply(setNames(SAMPLES, SAMPLES), function(s) readRDS(rdsf(paste0("full_", s, ".rds"))))
  FIT <- readRDS(rdsf("chip_contamination.rds"))
  if (isTRUE(cfg$chip_clones) && length(FULL) > 1) {
    rd <- lapply(FULL, rowData)
    same <- all(vapply(rd[-1], function(r) nrow(r) == nrow(rd[[1]]) && identical(as.character(r$chr), as.character(rd[[1]]$chr)) &&
                                         identical(r$start, rd[[1]]$start) && identical(r$overlap_bin_set, rd[[1]]$overlap_bin_set), TRUE))
    if (!same) stop("stage final: the samples do not share one bin layout; clones cannot be matched")
    cn <- Reduce(intersect, lapply(FULL, function(S) names(colData(S))))
    M <- SingleCellExperiment(assays = list(copy = do.call(cbind, lapply(FULL, function(S) as.matrix(assay(S, "copy")))),
                                            segmented = do.call(cbind, lapply(FULL, function(S) as.matrix(assay(S, "segmented"))))),
                              colData = do.call(rbind, lapply(FULL, function(S) colData(S)[, cn])), rowData = rd[[1]])
    S4Vectors::metadata(M)[c("songbird", "arms")] <- S4Vectors::metadata(FULL[[1]])[c("songbird", "arms")]
    M$sample <- rep(SAMPLES, vapply(FULL, ncol, 1L))
    M <- step("chip", "clones matched across samples", identify_subclones(M),
              function(M) { cm <- S4Vectors::metadata(M)$clones$subclone; sprintf("%d clone(s) over the chip", nrow(cm$clones)) })
    cm <- S4Vectors::metadata(M)$clones$subclone
    fwrite(as.data.table(cm$clones), resf("chip_clones.tsv"), sep = "\t")
    fwrite(as.data.table(cm$matching), resf("chip_clone_matching.tsv"), sep = "\t")
    fwrite(data.table(sample = M$sample, cell_id = colnames(M), subclone_local = M$subclone_local, subclone_chip = M$subclone),
           resf("chip_clone_cells.tsv.gz"), sep = "\t")
    rm(M); invisible(gc())
  }
  CT <- step("chip", "chip table", chip_table(FULL, experiment = SAMPLES), function(ct) sprintf("%d wells", nrow(ct)))
  CTd <- as.data.table(CT)
  fwrite(CTd[, names(CTd)[vapply(CTd, is.atomic, TRUE)], with = FALSE], resf("chip_table.tsv.gz"), sep = "\t")
  if (cfg$figures != "none") step("chip", "plate maps", draw_plate_maps(FULL, FIT, chip_clone_cells()), function(f) sprintf("%.1f MB", file.size(f) / 1e6))
  say("stage final finished")
  quit(save = "no", status = 0)
}

# ================= stage figures (redraw from the saved objects; nothing is recomputed) =================
# Rscript songbird_chip.R <config.R> figures [sample|chip]: the figures of one sample, only the plate maps ("chip"), or
# (no argument) of every sample and the plate maps. Draws what cfg$figures asks for; needs the full objects of stage
# call, and for the plate maps the contamination fit of stage twins (and the matched clones of stage final, if any).
if (STAGE == "figures") {
  if (cfg$figures == "none") stop("stage figures: cfg$figures is 'none'; set it to 'summary' or 'all'")
  todo <- if (is.na(SAMPLE)) SAMPLES else if (SAMPLE == "chip") character(0) else SAMPLE
  for (s in todo) {
    f <- rdsf(paste0("full_", s, ".rds")); if (!file.exists(f)) stop("stage figures: no ", f, " (run stage call first)")
    S <- readRDS(f)
    step(s, paste0("figures (", cfg$figures, ")"), draw_sample_figures(S, s), fig_result)
    rm(S); invisible(gc())
  }
  if (is.na(SAMPLE) || SAMPLE == "chip") {
    FULL <- lapply(setNames(SAMPLES, SAMPLES), function(s) readRDS(rdsf(paste0("full_", s, ".rds"))))
    step("chip", "plate maps", draw_plate_maps(FULL, readRDS(rdsf("chip_contamination.rds")), chip_clone_cells()),
         function(f) sprintf("%.1f MB", file.size(f) / 1e6))
    rm(FULL); invisible(gc())
  }
  say("stage figures finished")
  quit(save = "no", status = 0)
}
