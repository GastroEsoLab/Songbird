# songbird_chip.R: run the default Songbird pipeline on one DLP+ chip, from per-cell fragment files to copy numbers,
# QC verdicts and clones.
#
# Usage:
#   Rscript songbird_chip.R <config.R> all              # every stage in order (stages pre and call run the samples in parallel)
#   Rscript songbird_chip.R <config.R> pre  <sample>    # one stage of one sample
#   Rscript songbird_chip.R <config.R> twins            # one chip-level stage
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
#                       ploidy_mode_qc(), cell_qc_score(), qc_overall(), figures
#   final (per chip)    clones matched across the samples of the chip, chip table, plate maps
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
if (length(args) < 2) stop("usage: Rscript songbird_chip.R <config.R> <all|pre|twins|call|final> [sample]")
config_file <- normalizePath(args[1], mustWork = TRUE)
STAGE <- args[2]
SAMPLE <- if (length(args) >= 3) args[3] else NA_character_
if (!STAGE %in% c("all", "pre", "twins", "call", "final")) stop("unknown stage: ", STAGE)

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

  # figures
  if (cfg$figures != "none") {
    fd <- dir_of("figures", SAMPLE); pf <- function(n) file.path(fd, paste0(n, "_", SAMPLE, ".pdf"))
    has <- colSums(is.finite(assay(S, "copy"))) > 0
    figs <- list(heatmap_by_clone = function() {
      grDevices::pdf(pf("heatmap_by_clone"), width = 16, height = 11); on.exit(grDevices::dev.off())
      plot_heatmap(S[, has], assay_name = "copy", row_split = S$subclone[has],
                   plot_title = paste(SAMPLE, "- copy number of the called cells by clone (0 = fits no clone)")) })
    if (cfg$figures == "all") figs <- c(figs, list(
      heatmaps_six_estimates = function() plot_cn_heatmaps(S, pf("heatmaps_six_estimates")),
      profiles_per_cell = function() plot_cn_qc(S, pf("profiles_per_cell")),
      overlap_scatter = function() plot_overlap_scatter(S, pf("overlap_scatter")),
      adjacency_scatter = function() plot_adjacency_scatter(S, pf("adjacency_scatter")),
      rate_scatter = function() plot_rate_scatter(S, pf("rate_scatter"))))
    for (n in names(figs)) step(SAMPLE, paste("figure", n), figs[[n]](), function(x) sprintf("%.1f MB", file.size(pf(n)) / 1e6))
  }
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
  if (cfg$figures != "none") {
    vals <- intersect(c("overlap_fragments", "corr.ploidy", "scale_lead", "block_A", "block_phi", "contam_hop", "subclone"), names(CT))
    vals <- vals[vapply(vals, function(v) is.numeric(CT[[v]]), TRUE)]
    step("chip", "plate maps", plot_chip_qc(CT, file.path(dir_of("figures", "chip"), paste0("plate_maps_", cfg$chip, ".pdf")), values = vals, fit = FIT))
  }
  say("stage final finished")
  quit(save = "no", status = 0)
}
