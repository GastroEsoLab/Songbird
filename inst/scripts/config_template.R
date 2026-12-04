# Config of songbird_chip.R for one DLP+ chip. Copy this file, fill it in, and run
#   Rscript songbird_chip.R my_chip.R all
# Every sample (experiment) on the chip must be listed: index hopping is estimated over all wells of the chip, and the
# donor profile of each sample needs the other samples.

cfg <- list(
  chip = "CHIP_ID",                          # used in file names only
  out_dir = "/path/to/work/folder",          # rds/, results/, figures/ and logs/ are created here

  # one entry per sample (experiment) on the chip; the names are the sample names used everywhere
  samples = list(
    normal = list(
      bedpe_dir = "/path/to/normal/individualBams",   # the per-cell <cell>.bam.bedpe.gz files (split_merged_bam())
      alignment_metrics = NULL,                       # optional: DLP alignment_metrics.csv(.gz)
      hmmcopy_metrics = "/path/to/normal/hmmcopy_metrics.csv.gz"   # required: read totals per well (stage twins)
    ),
    tumour = list(
      bedpe_dir = "/path/to/tumour/individualBams",
      alignment_metrics = NULL,
      hmmcopy_metrics = "/path/to/tumour/hmmcopy_metrics.csv.gz"
    )
  ),

  genome = "hg38",                           # the pipeline is validated on hg38 with 500-kb bins only
  bedpe_pattern = "\\.bedpe(\\.gz)?$",       # one pattern for every stage

  # replication-timing track for the S-phase flag (?bin_rt_track); NULL = no S-phase flag
  rt_track = NULL,                           # e.g. an .rds of 4DN Repli-seq tracks
  rt_cell_type = "mean",                     # cell-type column(s) of the track ("X" or "rt.X"); several are averaged
  cells_per_well = 1,

  # dispense layout (?dispense_blocks): arguments passed on, e.g. list(direction = "row", block = 8L)
  dispense = list(),
  control_wells = NULL,                      # control/NTC wells for chip_wells(control = ): NULL, one logical per fragment
                                             # file of the chip (samples in the order above), or a data.frame with
                                             # cell_id and control

  g_pairs = 40L,                             # pairs of cells for the calibration factor g
  cpu = list(pre = 24L, twins = 16L, call = 24L),
  parallel_samples = 2L,                     # samples run at the same time in stages pre and call
  twins_chr_cores = 2L,

  figures = "summary",                       # "none"; "summary": 01 summary pages, 02 heatmap by clone, 02a-02d
                                             # clone heatmaps with QC/cell-state annotation (all cells,
                                             # qc_overall pass, G1, both), chip/10 plate maps; "all" adds 03-09
                                             # (six estimates, profiles per cell, scatters, plot_cell per cell:
                                             # about 2 GB per sample of 1,200 wells; the per-cell
                                             # pages carry cell IDs). Redraw later: stage figures [sample|chip]
  chip_clones = TRUE,                        # stage final: clones matched across the samples of the chip
  reuse_batch = TRUE,                        # reuse rds/batch_<sample>.rds when made from the same files and version
  quiet = FALSE,                             # TRUE: package warnings and messages are not written to the logs (warnings
                                             # are counted)

  lib = NULL,                                # a library folder to search first for Songbird (e.g. a test install)
  pkg_path = NULL                            # or a source folder to load with pkgload::load_all() (development)
)
