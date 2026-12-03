# Songbird NEWS

Changelog of the Songbird R package, newest version first.

There was no changelog before 2026-11-11. The entries up to that date were reconstructed from the git history: commit messages, the tags `release`, `1.1.0`, `1.2.0` and `1.3.0`, and the code differences between tags.

**Version numbers.** The `Version` field in `DESCRIPTION` stayed at 1.0.0 throughout; the versions below are git tags. From now on, every change set bumps `DESCRIPTION` and adds an entry here.

**Branches:**
- `master` carries 1.2.0 and 1.3.0.
- `overlap_hmm` (this branch, from 2026-11-11) was started from 1.3.0. It is where the fix plan from the 2026-11 code review is implemented; planned work is tracked in a local `TODO.md`, which is not in the repository.
- `hmm_experimental` was started from 1.1.0 and does **not** contain the 1.2.0 or 1.3.0 changes. Its entry (1.1.0.9000) is the last one below; its HMM code is not carried into `overlap_hmm`.
- `symmetrical_upstream` (2026-03-26) is a separate experimental branch.

# Songbird 1.20.0 (branch `overlap_hmm`, 2026-12-02)

Clones are called by Leiden clustering of the profiles with pairwise merging (`TODO.md` items D1 to D6; closes C9). The user:
"the size of normal cells should not affect the detection abnormal clones with CNA"; after the comparison of six designs, "check
the weaknesses first, then build 1.20.0". **Results change** for `identify_subclones()` with its defaults, and so for
`cell_cycle_label()`, which reads the clones. No copy number, ploidy, S-phase flag or QC verdict changes.

## Why
- In 1.19.0, one clustering over a normal and a tumour sample (`consensus_clones(by = FALSE)`) gave tumour clones that changed
  with the number of normal cells: with all of N1 added to T1 of chip 139512A, 2 of the 6 tumour clones were found (tumour ARI
  0.71). The valley rule of the divisive splits counts cells of a third population (normal, garbled, another lineage) as cells
  between two clones, so a small subclone is split off only in a node without such cells (`stage3_report.md` 15.1–15.3).
- Of six designs compared with pass marks written before the runs (`stage3_report.md` 15.6), only the prototype c1c passed every
  mark: N1 one clone (0.985 of its called cells); all six agreed structures of T1; the T1 tumour clones the same with 0 to 100% of
  N1 added (tumour ARI 0.996–1.000) and with the stroma removed; all 8 criteria of the combined object.

## New
- **`leiden_clones()`** (`R/leidenClones.R`), the default of `identify_subclones()`. A port of the prototype c1c
  (`2026-12-02_sphase_subclones/scripts/c1c.R`, as run in the comparison with the core of 1.19.0):
  - Features: continuous copies (segmented / reads per copy) in 5-Mb windows (10 bins) inside chromosome arms, divided by a
    robust level of the cell (windows capped at 3 × its median), clipped to [0, 3]: the shape of the profile.
  - Core cells as in 1.19.0 (called, not low depth, `A_status` "ok", `s_phase` FALSE). Option `s_phase_core = "flat"`: the
    prototype's rule for S-flagged cells (those as flat as the other eligible cells of the sample join the core). Unlike in
    the prototype, cells that were not scored (`s_phase` NA) stay out of the core. On N1 and T1 it gives the prototype's core.
  - Principal components (20), a graph of the 15 nearest neighbours with Jaccard weights, Leiden clustering (modularity,
    resolution 1).
  - Pairwise merging, closest pair first: two groups stay apart only if, after the less flat consensus profile is compressed
    towards 1 by the factor (0.4–1.25) that fits it best to the flatter one (in effect the flatter one is stretched to the
    other's amplitude: ambient DNA and doublets with a normal cell do not make a clone), a whole arm (≥ 3 windows) or a run of
    ≥ 6 windows (30 Mb) inside one arm differs by ≥ 0.6 copies. **No valley rule.**
  - A divisive check of every clone with ≥ 20 core cells (Leiden on its own cells), refinement, a final merge, dissolving of
    clusters with < 10 core cells.
  - The other called cells go to the nearest clone (compression-aware distance), or to clone 0 when their median residual
    exceeds max(0.5 copies, 4 × the cell's own window noise × the clone's level).
  - Several samples as in 1.19.0: per sample, then matched with the merge rule (complete linkage, at most one clone per sample);
    `by = FALSE` clusters all cells together, and the tumour clones then do not depend on the number of normal cells.
  - Outputs: colData `subclone`, `subclone_local`, `subclone_core`, `subclone_nearest`, `subclone_mismatch` (now the median
    absolute residual in copies to the nearest clone) and the new `subclone_compression` (the factor by which the clone's
    consensus is compressed to fit the cell: for a cell that fits its clone, below 1 = the cell is flatter than its clone);
    `metadata()$clones$subclone` (method
    "leiden", parameters, windows, clones, matching, per-sample consensus profiles in copies, arm consensus, step counts and the
    splits of the divisive check).
  - Not in the prototype: a cell without a noise estimate gets the lowest clone-0 threshold. From the review of 1.20.0: `k`
    must be at least 2; a graph without edges (a sample of 2 core cells) no longer stops the call (every cell is its own group,
    the merge rule decides); at resolution 1 or below, warnings when a sample has `min_size` (at least 3) to `k` + 2 core cells
    (10 to 17 at the defaults; the graph is nearly complete and Leiden finds one group) and when 2 × `min_size` ≤ `k` + 2 (the
    divisive check cannot split clones of that size).

## Changed defaults and behaviour
- `identify_subclones(sce)` runs `leiden_clones()`. `method = "consensus"` gives the 1.19.0 result unchanged (checked on chip
  139512A); `method = "changepoint"` the 1.18.0 result.
  - For the leiden method `k` (nearest neighbours) and `res` (resolution, a number) are passed on, with the defaults 15 and 1
    when not given; the resolution may also be given as `resolution` (its name in `leiden_clones()`), but not both; `assay` and
    `min_readCount` are ignored with a warning; other arguments of `leiden_clones()` go in `...`.
  - An unknown method is an error naming "leiden", "consensus" and "changepoint"; `"inv_manhattan"` still runs "changepoint".
  - The changepoint method also removes a `_compression` column, and `consensus_clones()` removes a `_compression` column left
    by an earlier `leiden_clones()` run under the same name.
- `cell_cycle_label()` is unchanged; it reads the leiden clones like the consensus clones (per sample and clone with `by`).

## Known limits
- No doublet model: in T1 of chip 139512A, 36 cells with the tumour signature (ploidy about 4) sit in the normal clone.
- A small clone that holds two groups near the minimum size can stay one clone: T1's chr7-gain clone (31 cells) holds cells of
  both chr18 lineages; it also holds a few very noisy cells, and between its cells chr18 is a small part of the distance. Two
  changes were tried and rejected: a per-arm split (it split N1 into 3 clones) and a sparser graph for small groups (it did not
  split the clone).
- Chaining: two populations that differ by the merge rule can end up in one clone when a third population lies between them
  (the closest pair is merged first). A complete-linkage merge was tried and rejected (it split N1 into 7 clones and did not
  prevent the chaining).
- Clone 0 holds few cells (the threshold grows with the cell's noise).
- The parameters were set on chip 139512A.
- Details and the numbers of the chip: `reviews/package.description.v.1.20.0.md`; the weaknesses check and the port check:
  work folder `2026-12-02_v1200/`.

# Songbird 1.19.0 (branch `overlap_hmm`, 2026-12-02)

Clones are called from the consensus profiles of the cells, and the cell-cycle label takes "S" from the S-phase scorer only
(`TODO.md` items C1 to C9; the user: "Check how s-phase cells are called. in T1, clones with triploid chr1-2 are called as S,
but i think they are G1 and a subclone. they are also completely off on the clonal analysis"; "build 1.19.0 and test on N1+T1
first"). **Results change** for `identify_subclones()` and `cell_cycle_label()` with their defaults. No copy number, ploidy,
S-phase flag or QC verdict changes.

**Decided by the user (2026-12-02):** clones of several samples in one object are called per sample and then matched ("Per
sample + matching"); S-flagged cells never shape a clone by default (`s_phase_core = "exclude"`); two fixes tried on the
combined N1+T1 object (re-splitting the final clones; refinement only to a clone the cell fits) are not kept. Open, at the
user's request: why one clustering over N1 and T1 together does not give the clones of T1 alone (C9).

## Why
- `cell_cycle_label()` cut the ratio of each cell's ploidy to the lowest ploidy peak of the whole sample. In a tumour with
  stroma that peak is the stroma, so tumour G1 cells were labelled "S": in T1 of chip 139512A 115 of the 373 cells of the
  main clone at its G1 copy level (372 of them G1 by the replication-timing scorer) and all 31 G1 cells of a subclone with a
  gain of chr1. These 31 are G1 by the replication-timing scorer and by their flat replication-timing signature; DLP calls 2
  of them S.
- `identify_subclones()` kept the changepoints seen in 10–90% of the cells, measured Euclidean distances of raw copy differences
  and cut the cell graph at the modularity-maximising resolution: it split the all-normal N1 into 11 clusters and the T1 main
  clone into five, grouped S-phase cells by their phase and lost the chr1-gain subclone (`stage3_report.md` section 13).

## New
- **`consensus_clones()`** (`R/clones.R`), the default of `identify_subclones()`:
  - Features: continuous copies (segmented / reads per copy) in 3-Mb windows inside chromosome arms, divided by the cell's
    mean copy (the shape of the profile: G2, doubled and mis-scaled cells stay with their clone).
  - The core cells (called, not low depth, `A_status` "ok", `s_phase` FALSE) are split divisively. A split is accepted only
    when: both halves have ≥ 10 core cells; their consensus profiles differ by ≥ 0.6 copies over ≥ 15 Mb (runs of ≥ 3 windows
    inside one arm); few cells lie between the two profiles (valley rule); and the smaller half is tight.
  - Clean-up: refinement, merging, dissolving of small or loose clones.
  - The other called cells go to the nearest clone, or to clone 0 when their arms do not fit it (per-clone limit).
  - **Several samples** (`by`, default: a colData column `sample` with two or more values): the clones of each sample come
    from its own cells (identical to a run on the sample alone) and are then matched across samples with the same rule
    (complete linkage, at most one clone per sample).
  - Outputs: colData `subclone` (numbers over the object, by size; 0 = fits no clone; NA = no call), `subclone_local`,
    `subclone_core`, `subclone_nearest`, `subclone_mismatch`; `metadata()$clones$subclone` (windows, per-sample consensus
    profiles, clone tables and split logs, the matching table).
  - A port of the prototype c2c (`2026-12-02_sphase_subclones/scripts/c2c.R`), chosen by a judge from three independently
    built designs (c1, c2, c3). Grafts: the option `s_phase_core = "flat"` (not the default) and explicit `matrixStats::`
    calls. New import: `matrixStats`.
- **`cell_cycle_label(method = "replication")`**, the new default:
  - "S" only from colData `s_phase` (`sphase_score()`).
  - Every other cell gets "G1", "between", "G2" or ">G2" from the ratio of its ploidy to the G1 ploidy of its own clone (from
    the clone's cells outside S phase; breaks 1.25, 1.75, 2.3). Clone 0 gets no ratio.
  - With several samples the G1 ploidy is taken per sample and clone.
  - New label "between": a cell between G1 and G2 of its clone that the scorer did not call S.
  - `metadata()$cycle_label` records method, group, sample column and breaks.
- The QC plots (`plot_cn_qc()`, the scatter plots, `plot_cn_heatmaps()`) order and colour the new label.

## Changed defaults and behaviour (1.18.0 calls that now behave differently)
- `identify_subclones(sce)` runs `consensus_clones()`. The old method is `method = "changepoint"` and gives the 1.18.0 result
  unchanged. Its defaults stay: min_size 5, seed 1234. An explicit `min_size = NULL` or `seed = NULL` now means these
  defaults (1.18.0: no size filter, a random seed).
  - With the consensus method, `assay`, `k`, `res` and `min_readCount` are ignored with a warning, and the arguments of
    `consensus_clones()` can be passed in `...`.
  - `method` was not used before 1.19.0. Now `"inv_manhattan"` (its old default) runs `"changepoint"` with a warning, and any
    other value except "consensus" and "changepoint" is an error.
  - The consensus method needs `copy` and rowData `overlap_bin_set`. Objects from BAM files only need `method = "changepoint"`.
  - The random state of the session is restored after the consensus method; the changepoint method calls `set.seed()` as
    before.
  - When the changepoint method overwrites a column written by `consensus_clones()`, the companion columns and metadata of that
    run are removed.
- `ploidy_correction(method = "window")` asks for the changepoint method explicitly; its result is unchanged.
- `cell_cycle_label(sce)` uses the method "replication".
  - It groups by `subclone` when that column exists (1.18.0: all cells together).
  - "S" comes from `s_phase` only, and ratio labels between G1 and G2 are "between". `cell_cycle_label(sce, 'grp')` and calls
    with the 1.18.0 breaks given by position therefore change their labels.
  - `method = "ploidy"` gives the 1.18.0 label unchanged.
  - `breaks` defaults to NULL (the breaks of the method). Unsorted breaks, and a group that is not a colData column, are now
    errors; 1.18.0 sorted the breaks and gave NA labels.

## Not changed
- Everything that makes a copy number: `process.batch()`, the block model, `copyCall()`; also `sphase_score()`,
  `overlap_adjacency_qc()`, `qc_overall()` (no check reads `cycle_label` or `subclone`). On chip 139512A the copy calls,
  ploidies, S-phase flags and QC verdicts of the 1.19.0 run are identical to those of the 1.18.0 run (see "Real data").

## Real data (chip 139512A; aggregates)
- **Port check** (`2026-12-02_v1190/results/v5_checks.tsv`, 25 checks, all pass; run again after the fixes of the review):
  - on the objects of the 1.18.0 run the package gives the prototype's clones and core cells exactly (N1 820, T1 1,025 called
    cells), and the prototype's cycle labels exactly (ratios and G1 bases equal by `all.equal()`; largest difference 5.3e-15
    in the earlier port check, `logs/v1r_port.log`);
  - `method = "changepoint"` and `method = "ploidy"` give the 1.18.0 columns exactly.
  - The first port check failed: rowData `arm_unit` holds whole chromosomes when the segmentation does not run per arm (the
    default since 1.17.0). The method now takes the arms from the genome's arm table.
- **Clones:**
  - N1 is one clone (767 cells; 53 in clone 0).
  - T1 has 7 clones: 351 main clone with chr18 lost; 221 stroma; 215 main clone with chr18 kept; 80 with a chr9 gain and a
    20q amplification; 76 with 13q at 6.6 instead of 4.8 copies; 29 and 26 (chr6 at 2 and 3 copies) for the chr1-gain
    lineage, including its doubled and S-phase cells. These two clones hold 25 of the 31 G1 cells of the chr1-gain subclone;
    the other 6 are in clones 1, 3 and 5 (numbered by size).
  - Cycle labels in T1:
    - main-clone G1 cells: 372 G1 and 1 S (1.18.0: 115 S);
    - the 31 G1 cells of the chr1-gain subclone: 31 G1 (1.18.0: 31 S);
    - the 31 cells with chr1–5 at 3 copies: 21 S, 9 between and 1 without a label (clone 0).
- **Combined N1+T1 object** (criteria written before the first run, `logs/c5_criteria.md`): with clones per sample all 8
  criteria pass. N1's clone and T1's stroma clone differ over 0 Mb and are matched; every tumour clone differs from N1 over
  152–514 Mb; T1's clones are those of T1 alone (ARI 1).
  - One clustering over all cells (`by = FALSE`) failed 1 to 4 criteria in every version tried (T1 ARI 0.75–0.98). About 5%
    of N1's good cells have garbled profiles that block real tumour splits, and the tumour clones depended on the number of
    normal cells (`stage3_report.md` section 14).
- **Full run** from the fragment files (`2026-12-02_n1_t1_full_run_v.1.19.0`, 2 h 03 min):
  - against the 1.18.0 run the copy calls (0 bins differ), ploidies, S-phase flags, QC verdicts and flags and the truth scores
    (343/345, 29/39, 390/394, 58/87) are identical;
  - clones as in the port check (N1 1 clone; T1 7), and the chip-level matching joins N1's clone with T1's stroma clone;
  - cycle labels: N1 G1 571, S 42, between 59, G2 65, >G2 30; T1 G1 635, S 121, between 39, G2 110, >G2 93.
  - "S" now equals the scorer (1.18.0: 89 and 248). Of the 248 T1 cells labelled "S" in 1.18.0, 195 are G1.
  - Of the 59 "between" cells of N1, 52 were scored (7 have fewer than 200,000 fragments). Their median replication-timing
    slope (-0.0076) is that of the G1 cells (-0.0069; S 0.0283), so as a group they are not missed S phase. They are called
    near ploidy 3 (median 3.24; 18 below 300,000 fragments). Doublets or a wrong scale could explain them; neither was checked.
  - ">G2" mostly marks suspect calls: cells at ploidy 10, status not "ok", or doubled cells called one level too high.

## Tests
- New, synthetic data only:
  - `helper-clones.R` (500-kb bins on chromosomes 1–6 of hg38 with real centromeres; clones, G2, S-phase, garbled, low-depth
    and uncalled cells);
  - `test-consensus-clones.R` (43 tests): splits that must and must not happen (subclones under 10 cells, focal events, 14-Mb
    and 15-Mb boundaries, continua, garbled populations, merging, dissolving); outputs, metadata, seeds and random state;
    missing columns and data; argument checks; the `identify_subclones()` dispatch;
  - `test-clones-samples.R` (20 tests): per-sample calling equals single-sample runs; matching (complete linkage, one clone per
    sample, tie-break, the 15-Mb boundary); numbering; NA and empty sample names; cycle labels per sample and clone;
  - `test-cycle-label-v1190.R` (23 tests): S from the scorer only, per-clone base from non-S cells, the breaks at their
    boundaries, clone 0, groups, the 1.18.0 method, the readers of "between".
  - Together 86 tests, 956 expectations.
- Mutation check: every new test file was checked by planting single errors in a copy of the code. After a second round of
  tests, 43 of 43 planted errors are caught.
- Existing tests: the tests of the old clone method and of the old label name their method (`method = "changepoint"`,
  `method = "ploidy"`). The window-method test now checks that the changepoint method is asked for.
- Review: three independent reviewers (logic; fidelity to the prototypes and to 1.18.0; wiring and documentation), each
  finding checked by two skeptics. 23 findings (17 distinct), all confirmed and all worked in:
  - seeds above about 2.1 million overflowed;
  - objects without `arm_excluded` stopped;
  - empty sample names lost their clone numbers;
  - with several samples, `cell_cycle_label()` pooled the G1 ploidy of a matched clone across samples;
  - arms without data counted as agreeing in the fit check;
  - unclear messages when every clone was dissolved and for BAM-only objects;
  - documentation, and the list of changed behaviour above.

# Songbird 1.18.0 (branch `overlap_hmm`, 2026-12-01)

The block model becomes the default estimate of the scale and the copy numbers, and `qc_overall` gets flags for S phase, for calls below the depth of the block constants and for a discrepancy between overlaps and same-molecule neighbours (`TODO.md` items B1 to B8; the user: "prepare version 1.18.0 of the package. It should include the new way of estimating the ploidy following best results of testing in stage 3 [and] QC flags of S-phase and the discrepancy between adjacency and overlaps"). **Results change** for every object: `ploidy_correction()` runs another model, calls cells from 100,000 fragments, and `qc_overall()` has three more sources of warnings.

**Decided by the user (2026-12-01 and 2026-12-02):** the block model is the default; cells with at least 100,000 fragments are called, with a warning below 300,000; depth SD 0.15 for the cells with at least 300,000 fragments and 0.25 below (first choice: 0.25 for all cells; changed after the bin-level check under "Real data"); the S-phase flag uses the existing scorer.

## Why
- The estimate of 1.15.0 to 1.17.0 (`cell_excess_A`) fits one excess A per cell under a prior and has no term for DNA that is not the cell's own. In tumour T1 of chip 139512A the wells hold 0.09 to 0.24 copies of ambient DNA, rising along the dispense order. Read as extra overlaps of the cell, it pushed calls one level too high (14 of 394 main-clone truth cells wrong; 4 with the block model).
- A prior of A cannot be justified per cell: A (half-site Tn5 insertions) and the ambient DNA are properties of the reagents and of the dispense, shared by the cells of a block. The user's design (2026-11-25): A is measured, the foreign DNA is index hopping (measured) plus ambient DNA (shape measured, amount fitted per block), no priors, nothing carried between samples, no sex chromosome in any estimate.
- With few overlaps (100,000 fragments) the depth term with SD 0.15 decided the scale: 92% of normal cells then had a depth term that backed the next scale up. SD 0.25 leaves the decision to the overlaps. With many overlaps 0.25 is too weak: the overlaps then move single segments away from their depth.

## New
- **`cell_block_model()`**: expected overlaps of a segment with k copies μ = g·E·[1 − (1 − A)·k/(k + f)²], f = φ_b·q_avg + P·h/(1 − h)·q_donor.
  - Pass 1, on the cells with at least `deep_fragments` (3e5) fragments: crossings per fragment ρ_b of each dispense block; the ambient amount φ_b by profile likelihood over `phi_grid` (0 to 0.6), every cell called anew at each value; A_b = the block median of ρ_b·Σ(k·N)/Σ(g·E) over the cells with status "ok" outside S phase. A block with fewer than `min_block_cells` (8) deep cells outside S phase takes the pooled φ_b; with fewer than 8 such cells with status "ok" it takes the pooled A_b.
  - Pass 2: every cell with at least `min_fragments` (1e5) fragments is called with the fixed A_b, φ_b, its h and g. The scale search, the statuses and the rule for bins outside the fit are those of `cell_excess_A()`.
  - Depth SD: `depth_sd_deep` = 0.15 for the cells with at least `deep_fragments` (pass 1 and their calls), `depth_sd` = 0.25 for the cells below. This is the combination tested in Stage 3 (arm S2 at full depth, arm S3 at 100,000 fragments).
  - Outputs under the names of `cell_excess_A()` (`scale_ploidy`, `scale_k`, `scale_rpcn`, `scale_posterior`, `A_states`, `A_min_state`, `A_status`, `A_cell`, assay `copy_A`), so `copyCall()` and the QC and plot functions read them unchanged. `A_status` is "ok", "ambiguous", "no_low_state" or "no_estimate"; `A_cell_se`, `A_prior`, `A_prior_sd` are NA. New colData: `block_id`, `block_A`, `block_phi`, `block_h`, `block_pooled`, `block_deep`, `block_fragments`, `f_ambient`, `f_hopping`, `scale_lead` (log-likelihood lead over the next scale; with `scale_lead_depth`, `scale_lead_overlap`), `overlap_misfit`, `qc_low_depth`. `metadata()$block_model`: the constants per block with bootstrap ranges, the likelihood profiles, one row per fitted segment, the settings.
  - `A` and `phi_b` can be given as numbers (or vectors named by block); pass 1 is then skipped for that term.
- **`count_crossings()`**: the measured part of A. Per cell, the overlapping pairs of one molecule (ends crossing by 13 to 250 nt), from the fragment files, against the same offsets between 60 pairs of different cells. colData `cross_pairs`, `cross_fragments`, `cross_share`, `cross_rho`; `metadata()$crossings`. `cell_block_model()` runs it when it has not run and the fragment files are on disk.
- **`dispense_blocks()`**: blocks of wells in dispense order (8 rows or columns per block; blocks under 30 cells merged; `by` for several dispenses on one chip).
- **`average_profile()`** and **`hop_donor_profile()`**: the depth profile of a sample's average cell, and the shape of the hopped DNA of each well on a chip with several samples (the samples' profiles mixed by the donors of the well's row and column).
- **`overlap_adjacency_qc()`**: per fitted segment, the copies by overlaps (A, f and g applied), by same-molecule neighbours (scale = the sample median over deep cells with status "ok") and by depth. A segment is flagged when its call is at least 1.5 copies above its depth while the neighbours agree with the depth (within 0.5); a cell when more than 5% of its fitted bins lie in such segments. colData `qc_overlap_adjacency`, `overlap_adjacency_share`, `overlap_agreement`, `adjacency_agreement`, `adjacency_scale`.
- `count_twins(autosomes_only = )`; `fit_chip_contamination()$params$autosomes_only`.
- `plot_cn_qc()` on an object of the block model: the overlap lines are converted to copies with the A and the foreign DNA f of the cell (new arguments `A`, `f` of `cn_profile_data()`), and a subtitle line gives the block, A, the ambient amount, the hopped share, f and the lead of the chosen scale.
- On an object of the block model, `plot_cn_qc()`, `plot_cn_heatmaps()`, `plot_adjacency_scatter()`, `plot_count_scatter()` and `plot_rate_scatter()` take the adjacency constant μ′ from `overlap_adjacency_qc()` (colData `adjacency_scale`), and `adj_mu` of `adjacency_qc()` only where that is missing. Other objects are drawn as before.

## Changed defaults
- `ploidy_correction(method = NULL)` is `"block"` (was `"excess"`). It needs g: `ploidy_correction(sce)` without `g` and without colData `overlap_g` is an error (the old default g = 1 is not used by the block model). `min_fragments = NULL` means 1e5 for `"block"` and 3e5 for the other methods. New argument `block_args`.
- `metadata()$ploidy_method` is "excess" for both models (the family: the scale from the excess of the overlap rate); the new `metadata()$ploidy_model` is "block" or "cell". `ploidy_source` and `copy_anchor` keep their values.
- `count_twins(autosomes_only = TRUE)`: read pairs on chrX and chrY give no twin key, so the hopped share `contam_hop` uses no sex chromosome. `FALSE` gives the counts of 1.17.0.
- `qc_overall()`: two more checks in the default `warn` set, `low_depth` and `overlap_adjacency` (with the marker `overlap_adjacency_not_assessed`).

## Changed results
- `qc_overall()` check `S_phase` also reads colData `s_phase` (`sphase_score()`) directly. Before, it was assessed only through `cell_qc_score()`; an object with `s_phase` and without `qc_flags` now gets the warning. With `cell_qc_score(use_s_phase = FALSE)` it is still not assessed.
- `cell_excess_A()` and `ploidy_correction(method = "excess", "overlap" or "window")` remove what only a block-model fit wrote (its colData, the columns of `overlap_adjacency_qc()`, `metadata()$block_model`), so that the QC checks and the plots do not read a fit that no longer makes the calls.

## Bug fixes
- `split_half(estimates = "hmm_F")` gave NA for every cell on an object of the default pipeline (since 1.15.0): the halves read `ploidy_source`, which there is the source of the default estimate, not of the HMM run of the half. They now read the source of the HMM run (`hmm_source`).

## Not changed
- The models of `cell_excess_A()` and `overlap_hmm()`; `sphase_score()`, `process.batch()`, `copyCall()`. `split_half()` still tests `cell_excess_A()`, not the block model.
- No doubling logic: nothing clusters cells, tests for a doubled genome or prefers even ploidies.

## Real data (chip 139512A; aggregates)
- **Port check.** On the Stage 3 objects, with the Stage 3 inputs, depth SD 0.15 and a 300,000 gate, `cell_block_model()` gives the Stage 3 constants (A_b, φ_b and ρ_b within 1e-15) and truth scores (N1 2-copy cells 343 of 345 right, N1 4-copy 29 of 39; T1 main clone 390 of 394, doubled clone 58 of 87). `count_crossings()` reproduces the Stage 3 crossing counts (N1: all 587 cells within 1e-11).
- **`hop_donor_profile()`** gives the Stage 3 donor shares for all 2,432 wells (within 1e-15).
- **Depth SD for deep cells (why 0.15 stays).** With 0.25 also for the deep cells the number of truth cells with the right main copy level is the same in every group (the four numbers above), φ_b is 0.003 to 0.008 lower (N1 block b6 stays at 0) and A_b moves by less than 0.001. But single bins change: bins called right, 0.15 against 0.25: T1 main clone 96.9% and 95.2%; T1 doubled clone 61.7% and 58.9%; N1 4-copy 64.1% and 62.7%; N1 2-copy 94.3% and 94.9%. Bins called 1.5 or more copies above their depth: 0.14% and 0.91% (N1), 0.41% and 1.39% (T1).
- **Full run from the fragment files** (N1 and T1, 1,216 wells each; `2026-12-02_n1_t1_full_run_v.1.18.0`):
  - g 0.9670 (N1) and 0.9701 (T1); hopped share, median 0.024 and 0.020 (scale "foreign"); ambient amount φ_b 0.00 to 0.04 copies in N1 and 0.09 → 0.24 along the dispense order in T1; A_b 0.033 to 0.055 (N1) and 0.018 to 0.039 (T1). No block needed the pooled constants.
  - Cells with a call: 820 (N1) and 1,025 (T1), of which 233 and 93 have 100,000 to 300,000 fragments (`low_depth`). Against the 1.15.0 run of 2026-11-21 no call is lost.
  - Truth set v2b (scoring only): main copy level right in 343 of 345 (N1, 2 copies), 29 of 39 (N1, 4 copies), 390 of 394 (T1 main clone) and 58 of 87 (T1 doubled clone), as in Stage 3; the estimate of 1.17.0 had 3, 9, 14 and 31 wrong.
  - The cells at 100,000 to 300,000 fragments are weak calls: 47% of them in the normal sample N1 read near 2 or 4 copies (ploidy within 1.8–2.2 or 3.6–4.4, cells outside S phase; 15% in T1, where most are "ambiguous").
  - `qc_overall`: pass / warn / fail 421 / 332 / 463 (N1) and 621 / 386 / 209 (T1). `S_phase` 42 and 121 cells, `low_depth` 233 and 93, `overlap_adjacency` 1 and 11 (T1 column 305 among them).
  - The X-Y line of `adjacency_qc()` is not valid on this chip (T1: R² 0.03, no flags; N1: R² 0.42 with an intercept of 0.75 instead of g and a μ′ of 770 against 423, 336 cells warned). The plots of 1.18.0 therefore use the adjacency scale of `overlap_adjacency_qc()` on objects of the block model.

## Tests
- New, synthetic data only: `tests/testthat/test-block-model.R` with the generator `helper-block.R` (cells drawn from the model in dispense blocks with known A, φ_b, h and g: constants and calls recovered; pooled constants for small blocks and cells without a block; fixed A and φ_b; the two depth SDs; the outputs shared with `cell_excess_A()`; `dispense_blocks()`, `average_profile()`, `hop_donor_profile()`; the wiring of `ploidy_correction()`), `test-crossings.R` (fragment files with planted crossings: pair counting against brute force, the reference, the estimate, sex chromosomes left out, a worker that dies), `test-overlap-adjacency-qc.R` (hand-made segment tables at the limits of the rule; a cell with overlaps inflated in a 1-copy region is flagged) and `test-qc-overall-1180.R` (the three new sources of warnings; objects without them unchanged). 1,658 expectations in the four files.
- Existing tests: the fixtures that mean the estimate of 1.15.0 to 1.17.0 name it (`method = "excess"`); the twin tests that count chrX ask for `autosomes_only = FALSE`.
- Whole suite: 39 files, 4,503 expectations, 0 failures, 1 skip (a documented limit: an object without column names must keep the cell order of the fit for `overlap_adjacency_qc()`). `R CMD check`: 0 errors, 0 warnings, 4 notes (the four of earlier versions).
- Review: three independent reviewers (port fidelity against the Stage 3 scripts, edge cases, wiring), each finding checked by a second reader; 29 confirmed findings, all worked in or listed in `TODO.md` (N7 to N9). The port review found no difference that changes a number.

# Songbird 1.17.0 (branch `overlap_hmm`, 2026-11-23)

The short arms of the acrocentric chromosomes are not analysed by default, and chromosome arms can be made the units of the segmentation and of the excess fit on request (`TODO.md` items P2 and P3; the user: "We should not be analysing single arm chromosomes at all and I think we should also run optimiser per arm not per chromosome"; "short arm of chr21 does the same thing"). **Results change** for every object made with `process.batch`: bins of 13p, 14p, 15p, 21p and 22p get no call.

**Default decided by the user (2026-11-23): per-arm segmentation is off.** On N1 and T1 (real-data regression with both switches on, against 1.16.0) the exclusion worked (21p no longer called; nothing else lost), but per-arm segmentation gave no gain: 4 fewer right main levels net (N-G1 345 → 345, N-G2 40 → 39, T-lo 402 → 401, T-factor2 70 → 68) and more p/q disagreements in normal G1 cells (4.8% → 5.7%), because a forced break at each centromere lets two arms at the same level take different calls by noise. The default combination (exclusion on, per-arm segmentation off) was tested on synthetic data only.

## Why
- The segmentation ran once over the whole genome. Nothing forced a break at a chromosome end or a centromere, so one segment could run from the end of one chromosome into the next, or from 18p across the centromere into 18q, and carry one copy number across.
- The bins of 21p (and 13p, 14p, 15p, 22p) were outside the overlap fit but still got a call from their depth; the 21p bin at 10.5 Mb (70% ENCODE blacklist) was called 3 or more in most cells.

## New
- Arm tables as package data: `inst/extdata/arms_hg38.tsv` and `arms_hg19.tsv` (centromere = the acen bands of the UCSC cytobands). A bin belongs to the p arm when its midpoint lies before the middle of the centromere.
- `annotate_arms(sbird_sce, genome, exclude_acro_p, by_arm)`: rowData `arm_unit` ("1p", "1q", ...) and `arm_excluded` (the short arms of 13, 14, 15, 21 and 22); excluded bins leave `overlap_bin_set` (and `overlap_bin_set_base`); the set before the exclusion is kept as `overlap_bin_set_arms0`, so `exclude_acro_p = FALSE` puts them back. The per-cell overlap ratios are recomputed. Genomes without a table use whole chromosomes and exclude nothing.
- `segment_by_arm(sbird_sce)`: recomputes `segmented` from `reads` per arm, for objects of earlier versions (then fit g again and run `ploidy_correction()` and `copyCall()`). It needs the bins that QDNAseq filtered: `process.batch` now stores them (rowData `reads_filtered`, or an assay when cells differ); for an older object the bins with 0 reads and 0 segmented depth are taken as filtered.
- `segment_reads(reads, filtered, unit)`: with `unit`, each unit is segmented on its own with the noise level and the threshold of the whole cell (sigma · sqrt(2 log n), n = the cell's bins that are not filtered or excluded): a break inside an arm needs the same evidence as before, and each arm border is a break of its own. Gaps are bridged only inside a unit. Without `unit` the result is that of 1.16.0.

## Changed defaults
- `process.batch(segment_by_arm = FALSE, exclude_acro_p = TRUE)` (also passed to `process.cell`, whose own defaults are both FALSE). By default the whole genome is segmented at once, without the excluded short arms, and the units of `cell_excess_A()` are whole chromosomes. `segment_by_arm = TRUE` turns on per-arm segmentation. With both FALSE the result is that of 1.16.0 (and with `mask_hotspots = FALSE` also its bin set). The settings are recorded in `metadata(sbird_sce)$songbird`.
- For an object of an earlier version, the default of 1.17.0 is `annotate_arms(sbird_sce, by_arm = FALSE)`, then `segment_by_arm()` (which then segments the whole genome without the excluded bins), g again, `ploidy_correction()` and `copyCall()`. `annotate_arms()` alone with its default `by_arm = TRUE` gives the per-arm units.

## Changed results
- `cell_excess_A()`: segments, and the rule that gives non-fitted bins the call of their run (1.16.0), are split at the borders of rowData `arm_unit` when it exists (arms with `segment_by_arm = TRUE`; whole chromosomes by default, as before). A, the scale and g stay one per cell: one arm has too few overlaps to set them, and an arm with one copy state cannot fix a scale.
- `cell_excess_A()` (`copy_A`) and `copyCall()` (`copy`, every anchor): bins with `arm_excluded` get NA.
- Single-bin clean-up with units: a one-bin segment is judged inside its unit only. At the first (last) bin of an arm it is a single bin when it differs from the next (previous) bin of the arm and that bin belongs to a segment of 2 or more bins; a low one then takes that neighbour's value, a high one keeps its raw value (as for every high single bin, so a one-bin amplicon stays).

## Not changed
- The overlap HMM (`overlap_hmm`), the cell summaries and the QC groupings still group by chromosome; they are not on the default calling path.

# Songbird 1.16.0 (branch `overlap_hmm`, 2026-11-23)

Overlap hotspot bins leave the overlap fit (`TODO.md` item P4; the user's review of N1 and T1: "on the short arm of chr18 you continuously call CN=3 even if there are no changes"). **Results change** for GRCh38 objects made with `process.batch`.

## Why
One bin, chr18:0-0.5 Mb, has about 50 times the normal overlaps per fragment in all five normal samples tested, while its expectation is only 25 times higher. About a quarter of it is segmental duplication. Inside the overlap fit it lifted the whole 18p segment by one copy in 67% of normal G1 cells (N1) at normal depth. Removing it brings 18p back to 2 copies (cells with 18p off: 67% → 8%) and changes the scale of 22 of 124 doubled tumour cells (T1; right main level 64 → 70). Normal cells elsewhere are unchanged.

## New
- `overlap_hotspots()`: the list of GRCh38 500-kb bins whose overlap rate is wrong in normal cells for a reason of the genome. It ships as `inst/extdata/overlap_hotspots_hg38.tsv` (123 bins; 4 of them were in the fitted bin set). It was built from normal G1 cells of five samples (N1; hTERT-1 to -4), never from the cells under analysis, so a focal amplification or ecDNA cannot enter it. A bin is listed when its overlap rate departs by more than 30% from the rate expected at its segment's copy level in 3 or more panels and in 2/3 or more of the panels where it was tested. Every listed bin is covered by a prior track (column `prior`: ENCODE blacklist share ≥ 10%, segmental duplications on ≥ 10% of the bin, or centromere / acrocentric short arm); for a few bins the cover is small (12-20%). Amplified bins of a tumour (T1) and an aneuploid line (HEK-1) have the expected rate and are not listed.
- `mask_overlap_hotspots(sbird_sce, hotspots, mask)`: marks the listed bins (rowData `overlap_hotspot`), removes them from `overlap_bin_set` and keeps the earlier set in `overlap_bin_set_base`; `mask = FALSE` undoes it. It recomputes `overlap_r_panel`, `overlap_r_mask` and `overlap_ploidy` over the new set and keeps `metadata(sbird_sce)$songbird$mask_hotspots` in step. For objects of earlier versions; then fit g again and run `ploidy_correction()` and `copyCall()` again. Matches on chromosome, start, and end when both have one; refuses the default list for an object whose recorded genome is not hg38.

## Changed defaults
- `process.batch(mask_hotspots = TRUE)`: GRCh38 500-kb overlap runs get the mask. `mask_hotspots = FALSE` reproduces the bin set of 1.15.0. Whether the mask was applied is recorded in `metadata(sbird_sce)$songbird$mask_hotspots`.

## Changed results
- `cell_excess_A()`: a bin outside the fit (a masked hotspot, a near-empty bin, a bin outside `overlap_bin_set`) that lies inside a run of equal segmented depth with fitted bins now takes that run's fitted copy number. Before, it took round(depth / scale), which can differ from the segment's call by one copy when the segment's depth is off the integer lattice. A bin with a depth level of its own (a focal amplification) is still called from its depth.
- `overlap_r_panel`, `overlap_r_mask` and `overlap_ploidy` are computed over the smaller bin set; g, the scale and A of a cell no longer see the listed bins; all overlap-based QC uses the same set.

## Combining objects
- `cbind()` of a masked object with an unmasked one (1.15.0 or `mask_hotspots = FALSE`) stops, because `overlap_bin_set` differs. Mask (or unmask) both first.

## Not changed (open, `TODO.md` P2, P3, P5)
- 21p, 13p, 14p, 15p and 22p: their bins are outside the fit already but still get depth calls; the 21p bin at 10.5 Mb (70% blacklisted) is called 3 or more by its depth. Excluding acrocentric p arms is P2.
- Segmentation and the fit are still per chromosome, not per arm (P3).

# Songbird 1.15.0 (branch `overlap_hmm`, 2026-11-20)

The new estimate (`cell_excess_A`, excess A) makes the copy calls by default (`TODO.md` item R14; decisions of the user of 2026-11-20). The model of `cell_excess_A` is not changed. **Results change for every object**: the default calls now come from another estimate, cells below the fragment limit get no call, and `identify_subclones` attaches its labels to the right cells.

## Changed defaults

- **`ploidy_correction(method = NULL)` is `"excess"`.** It runs `cell_excess_A` and writes `corr.ploidy` (= `scale_ploidy`), `ploidy_source` ("excess"; "too_shallow" below `min_fragments`; "no_estimate" for a cell without a fit for another reason), `overlap_g`, `overlap_fragments`, `wgd` = NA. New arguments `group` (prior of A per group) and `excess_args` (further arguments of `cell_excess_A`).
  - An object without overlap counts is now an error that names `method = "window"`. Before, the window method (clustering and the test for a doubled ploidy, `detect_wgd`) was chosen without a word.
  - `method = "overlap"` (overlap HMM with offset F, the default of 1.5.0 to 1.14.0) and `method = "window"` are unchanged and run on request. `method = "window"` now writes `ploidy_source` = "window".
  - The method that ran last is recorded in `metadata(sce)$ploidy_method`.
- **`copyCall(anchor = NULL)` follows that method.** New anchor `"excess"`: the assay `copy` is `copy_A` as it is, for every cell with an estimate. `copy_anchor` has the values "excess", "hmm", "peak", "none".
- **A cell without an anchor gets no call** (NA copy numbers, `copy_anchor` "none"), under every anchor. New argument `fallback = c("none", "peak")`; `"peak"` gives the behaviour of 1.14.0. Up to 1.14.0 these cells went into the search over modal states (`fitMeans` / `sanitize_ploidy`, which leaves out half and twice the expected ploidy): pooled-ratio and shallow cells, and HMM cells with fewer than 10 bins to set the scale (these under the label "hmm").
  - With `anchor = NULL` an object without an estimate, or with the ploidy of `method = "window"`, is an error that names `anchor = "peak"`. An anchor given by name that no cell can serve gives a warning.
- **`overlap_hmm` writes `hmm_source`** (the source of that run) and changes `ploidy_source` and `corr.ploidy` only when the overlap HMM is the estimate that makes the calls. Run after the default estimate it is a second opinion.
- **`cell_excess_A` without a g** on an object without `overlap_g` is an error. Before, every cell got "no_estimate" without a message.
- **`ploidy_mode_qc(ploidy = NULL)`** reads the ploidy that made the calls. Before, the default was `"hmm_ploidy"`.

## No doubling logic in the default pipeline

Audit by three independent readers (2026-11-20): logic that changes a call by a rule about a doubled or halved genome exists in three places, all in the older paths: `detect_wgd` (`method = "window"`), `sanitize_ploidy` and the search of `fitMeans`. None of them runs unless it is asked for (`method = "window"`, `anchor = "peak"`, `fallback = "peak"`); a test and a trace on real cells confirm 0 entries in the default pipeline. `cell_cycle_label`, `km_label`, `ploidy_mode_qc(doubled = TRUE)` and `ploidy_call` write labels and flags; no call depends on them. A limit that is not a rule: a cell with one copy state gets its scale from the excess of its group (see `cell_excess_A`).

## Readers follow the estimate that made the calls

- `cell_cycle_label`, `ploidy_summary` (new columns `ploidy_cells`, `ploidy_median`, `ploidy_q10`, `ploidy_q90`; the `hmm_ploidy_*` columns only when the HMM ran), `ploidy_mode_qc`, `cell_qc_score`, `sphase_score`, `adjacency_qc`, `overlap_qc` and all QC plots run on an object without the HMM columns and read `corr.ploidy` and the assay `copy`.
- `overlap_qc`: the flags that describe the HMM (`qc_top_state`, `qc_depth_vs_hmm`, `qc_above_range`) are NA when it did not run, and count for `qc_pass` only when the HMM makes the calls. `qc_pass` is FALSE for a cell without a call (`copy_anchor` "none"). `qc_shallow` after `method = "window"` means "no `corr.ploidy`".
- `qc_overall`: new checks **`no_call`** (fail: the cell has no copy call; read from `copy_anchor` "none" under any estimate, so the cells of the old path that lost their call in this version fail too) and **`scale_status`** (warn: `A_status` is ambiguous, no_low_state, at_limit or off_prior).
  - The checks of the overlap HMM (`above_range`, `hmm_top_state`, `F_unreliable`, `depth_vs_hmm`) judge a cell only when the HMM makes the calls. When another estimate makes them and the HMM also ran, a fired one is listed as a marker `<check>_hmm_only` and changes neither the verdict nor the score. `scale_disagreement` (the two estimates differ) stays a warning.
  - On an object without the HMM the marker `scale_not_assessed` is no longer written.
- Plots: titles say "ploidy" with its source; the depth scale of a cell is `scale_rpcn`; a cell without a call is drawn without copy numbers; panels coloured by HMM state use the delivered copy number when the HMM did not run.

## Bug fixes

- **`clustering()` returned the membership in the vertex order of the graph, not in cell order** (the edge table is sorted by a text key, so the order was 1, 10, 11, ..., 2, 20, ...). With 10 cells or more `identify_subclones` attached the subclone labels to the wrong cells, and a cell without an edge was missing from the result. This also affected the clusters of `ploidy_correction(method = "window")`. Every `subclone` column and every heatmap split by subclone made before 1.15.0 is affected.
- `identify_subclones`: cells without a value in the assay (no call) are left out with a message and get NA. Before, they were clustered as cells without any change of copy number.
- `plot_cell`: an assay other than exactly "copy" (for example "copy_A") used an undefined colour object; the argument `chr` had no effect.
- `copyCall(n_cpu = NULL)` on a machine with one core asked for 0 cores.

## Tests

New file `test-default-pipeline.R` (the default pipeline end to end; the search functions are never entered; runs in another order; the old paths on request) and `test-clustering.R`; additions in the test files of every reader. The tests of the old estimate now ask for it by name (`method = "overlap"`).

# Songbird 1.14.0 (branch `overlap_hmm`, 2026-11-19)

Split-half validation of the two ploidy estimates (`TODO.md` item R12; idea of the user, 2026-11-15). No estimate, call or QC verdict changes.

## New

- **`split_half()`.** The usable autosomal bins of each chromosome go alternately (in blocks of `block` bins, default 1) into two halves. Each half is fitted on its own: `cell_excess_A()` (new estimate) and `overlap_hmm(F = "cell")` (old estimate), with the fragment limits, `min_segment_bins` and `min_modal_bins` halved.
  - New colData: `split_scale_1`, `split_scale_2`, `split_scale_diff`, `split_A_1`, `split_A_2`, `split_A_diff`, `qc_split_scale` (new estimate); `split_hmm_1`, `split_hmm_2`, `split_hmm_diff`, `split_F_1`, `split_F_2`, `split_F_diff`, `qc_split_hmm` (old estimate). A flag is TRUE when the ploidies of the two halves differ by more than `max_diff` (0.5 copies), and NA when a half has no estimate.
  - Also written: the fragments of each half (`split_fragments_1`, `_2`) and the status of each half (`split_A_status_*`, `split_F_status_*`, `split_hmm_source_*`). The ploidy and F of a half of the old estimate are NA when the HMM was not taken there. Columns of an earlier run are removed first.
  - What the difference is: the part of the error that is independent from bin to bin (count noise). It is a lower limit of the error and needs no ground truth. For count noise the SD of a `*_diff` column is about twice the standard error of the estimate from all bins. A flag means that count noise alone moves the estimate of the cell by a step between the halves.
  - What it is not: a cell without a flag is not shown to be right. The halves share g, the expected counts, the depth segmentation and its levels and, for the new estimate, the candidate scales and the prior of A from the group. A cell with one copy state gets its new scale from that prior in both halves alike. Thus the flag rates of the two estimates must not be compared as "which one is more stable"; compare them only in cells with two or more copy states, within strata of ploidy and depth.
  - A cell with fewer than twice the fragment limit of a fit is fitted in each half below the depth for which the fit was made. With `block` above 1 the two halves can have different true copy numbers.
  - `qc_overall()` does not read the new columns.

## Tests

- New `tests/testthat/test-split-half.R` (73 expectations): the alternation of the bins, cells with known copy numbers (the halves agree for both estimates), a cell whose two halves were given different overlaps (flagged for both estimates; each half uses its own bins), the status and fragments of each half, a second run (no stale columns), a cell without an estimate in a half, the object's own columns unchanged, the halved default limits, wells with two cells, blocks, arguments.
- The synthetic generator `excess_sce()` moved from `test-excess-A.R` to the new `tests/testthat/helper-excess.R`.

# Songbird 1.13.0 (branch `overlap_hmm`, 2026-11-19)

A QC warning for a cell whose ploidy lies between the main ploidies of its group (`TODO.md` item R11). No copy number call changes.

## New

- **`ploidy_mode_qc()`.** For each group it finds the modes of the ploidy (default `hmm_ploidy`). A mode needs `min_share` (0.1) of the cells of the group, and `min_cells` (10), within the relative distance `tol` (0.12). With `doubled = TRUE` (default) twice a mode is an expected ploidy too: the cells of that population after replication. New colData: `ploidy_mode` (nearest expected ploidy), `ploidy_mode_dev` (relative distance to it), `qc_off_mode` (distance above `tol`; NA for a cell without a ploidy and for a group that is too small or has no mode). The modes are in `metadata(sbird_sce)$ploidy_mode_qc`.
  - Why: in a normal sample 13 cells with a ploidy near 3 passed every check. They are not a scale error; the wells hold DNA that reads about 3 copies, from more than one cause.
  - Why the doubling: the cells at 4 copies of that sample are about 10% of the cells. Without the doubling they are flagged; with a lower `min_share` the cells near 3 copies become a mode.
  - A double within `tol` of a found mode is not added: the found mode stands for it. The metadata also holds the number of cells of each mode and the share of the range of the expected ploidies in which no cell can be flagged (`covered`); a message names the groups above 0.8.
  - Limits:
    - The flag says that a ploidy is rare in its group, not that it is wrong. An error of the estimate that 10% of the cells share is a mode (a control with wells planned at 4, 6 and 8 copies got a mode at 5.1).
    - Cells between two modes are a mode themselves when they are `min_share` of the cells with a ploidy; then none is flagged. In the normal sample `tol = 0.16` or `min_share = 0.05` does this.
    - With three or more modes the check can have no power (control: covered share 0.96).
    - A real subclone with fewer cells than `min_share` of its group is flagged. In the tumour sample it is not known what the flagged cells are.
    - In a diploid sample the flag is close to the label "S" or ">G2" of `cell_cycle_label`.
    - The defaults were chosen on the five samples of the comparison and are not tested on other data.
- **`qc_overall()`: check `off_mode`** (reads `qc_off_mode`; class warn) and marker `off_mode_not_assessed` (only when `ploidy_mode_qc` has run on the object).

## Changed results

- Only for objects on which `ploidy_mode_qc()` has run. In the comparison on five samples (one group per sample) it flagged 4, 6, 13, 99 and 102 cells (diploid line, control with planned wells, HEK line, normal sample, tumour sample); the verdict moved from "pass" to "warn" in 0, 3, 3, 22 and 30 cells; no verdict moved to "fail". Of the 13 cells of the normal sample, 10 are flagged. In the normal sample, by the main level of `cell_excess_A` (independent of the ploidy that the check reads): 14 of 433 cells at 2 copies, 34 of 44 at 3 and 23 of 72 at 4 are flagged.

## Tests

- New `tests/testthat/test-ploidy-mode-qc.R` (71 expectations): modes of a normal sample, the tolerance, a subclone above and below `min_share`, the doubling, groups, cells without a ploidy, the share of the cells with a ploidy, small groups, `ploidy_source`, the covered share and its message, arguments, a second run. `tests/testthat/test-qc-overall.R`: one more test for `off_mode`.

# Songbird 1.12.0 (branch `overlap_hmm`, 2026-11-19)

Agreement of the two ploidy estimates as a QC check (`TODO.md` item R10). No copy number call changes: `ploidy_correction`, `copyCall` and `cell_excess_A` are as in 1.11.1. This replaces the planned connection of `cell_excess_A()` to the calling (R7).

## New

- **`qc_overall()`: check `scale_disagreement`, new argument `max_scale_diff` (default 0.75), new colData `scale_agreement`.**
  - The check compares `scale_ploidy` (`cell_excess_A`: overlap counts and depth levels, excess A / k) with `hmm_ploidy` (overlap HMM of `ploidy_correction`; with the offset F per cell only when it ran with `F = "cell"`). `scale_agreement` is their difference (new minus old, in copies; NA where the check is not assessed); the check fires when its absolute value is above `max_scale_diff`.
  - It is meant for objects from `ploidy_correction(F = "cell")`. With `F = 0` the excess is not in `hmm_ploidy`, and the check can fire for that reason alone.
  - It warns by default: it says that the scale of the cell is not settled, not which estimate is right. It does not read `A_status`. `fail = c(..., "scale_disagreement")` makes it fail the cell.
  - A cell is compared only where `hmm_ploidy` is its ploidy (`ploidy_source` "hmm" or absent). A cell that is not compared gets the marker `scale_not_assessed`, only when `cell_excess_A` has run on the object. The column `scale_agreement` is removed when one of the two estimates is no longer on the object.
  - `metadata(sbird_sce)$qc_overall` records `max_scale_diff`.

## Changed results

- An object on which `cell_excess_A()` has run can get "warn" where it had "pass", and its `qc_overall_flags` can hold `scale_disagreement` or `scale_not_assessed`. An object without `scale_ploidy` keeps its verdicts, flags and scores exactly; only the metadata entry has one more element.
- In the comparison on five samples the check fired in 2, 18, 18, 32 and 84 cells (diploid line, control with planned wells, HEK line, normal sample, tumour sample). The verdict moved from "pass" to "warn" in 0, 18, 2, 4 and 28 cells; no verdict moved to "fail".
  - In the diploid line, the HEK line and the normal sample most fired cells already carried `F_unreliable` (2 of 2, 14 of 18, 26 of 32); in the tumour sample 47 of 84; in the control none.
  - In 129 of the 154 fired cells `cell_excess_A` does not give its own estimate the status "ok".
  - Control with planned wells (4, 6 or 8 copies): of the 18 cells, 14 have the new estimate at a planned copy number and the old one not (5 → 6 in 12 cells, 7 → 8 in 2), and 4 the other way round (8 → 9 in 3, 4 → 5 in 1).
  - Every cell marked `scale_not_assessed` already failed or warned.

## Tests

- `tests/testthat/test-qc-overall.R` (now 133 expectations), four more tests: the check, its limit, both directions, the marker, the class on request and precedence with another check; second runs, column types, non-finite values and `ploidy_source`; the rule "NA when nothing is assessed"; an object without `cell_excess_A` keeps its output. `R CMD check`: 0 errors, 0 warnings, 4 notes.

# Songbird 1.11.1 (branch `overlap_hmm`, 2026-11-19)

Fix of `cell_excess_A()` (`TODO.md` item R9). No other function changes. `DESCRIPTION`: the `Maintainer` field has the form `Name <address>` again (with the address in round brackets the package did not build).

## Changed

- **No negative excess.** The default `A_bounds` is `c(0, 0.9)`; it was `c(-0.05, 0.9)`. With room below 0, a cell could be put one copy above the call of `overlap_hmm`, with a negative excess that explained the overlap rate. The first pass keeps a limit that is 0.05 lower, so that the prior of the second pass is not built from values cut at the limit.
  - Effect in the comparison on five samples: cells more than 0.75 copies above | below the call of `overlap_hmm`: tumour sample 81 | 38 → 44 | 46, normal sample 39 | 1 → 31 | 1.
  - What this does not show: the call of `overlap_hmm` is not a truth. On the independent truths nothing changed measurably (male chrX at half the copies of the main level: 454 → 453 of 587 cells; cells of the control at a planned copy number: 72 → 70 of 98; diploid line identical).
  - Known limits: the repair holds in a narrow range of the excess; an error of g can now go into the copy number of single high-copy segments.
- **New status "at_limit".** A cell whose A ends within 0.005 of the lower limit: the fit had no room below. This happens when the excess really is near the limit and when the scale is too high; the flag cannot tell the two apart. In the male normal sample chrX had the right copy number in 46 of the 91 flagged cells and in 407 of the 496 others. `A_cell_se` is NA for a cell at a limit. Order of precedence of the status: "no_estimate", "ambiguous", "no_low_state", "at_limit", "off_prior", "ok".
- `A_bounds` is checked (two finite increasing numbers, the centre of `prior` inside).

## Tests

- `tests/testthat/test-excess-A.R` (now 73 expectations), three more tests: cells with A = 0 (no negative estimate, flag at the limit, hand-set limit, input checks); a flat cell with an excess far above its group (the old limit puts it at 3 copies, the new one keeps it at 2; with a larger excess it stays at 3 and is flagged); the prior of the second pass with a group excess near 0.
- `tests/testthat/test-overlap-calibration.R`: two calls used 3 cores, which `R CMD check` does not allow; now 2.
- `R CMD check`: 0 errors, 0 warnings, 4 notes.

# Songbird 1.11.0 (branch `overlap_hmm`, 2026-11-19)

Change set B of the reduced model (`TODO.md` items R3 to R6 and R8; evidence in `reviews/gap_checks_2026-11-19.md`, outside the repository). All of it is new: no existing function, default or result changes. The only exception is that `process.batch` adds four colData columns (below).

## New

- **`cell_excess_A()` (R3–R6; replaces the plans N3–N6, N13, N14).** Fits the model `C = g · E · (k − 1 + A) / k` per cell: one excess A per cell in units of 1/k, and the depth scale that the overlaps choose.
  - Depth segments on the autosomes are the unit. Segments on chrX and chrY are in no fit; they get their copy number afterwards. No bin is selected by a copy call of the cell.
  - Each candidate scale (the reference depth level is 1 to 9 copies) gets its A by quasi-likelihood on the overlap counts of the segments. The variance has a count part and a relative part that the bins of a segment share (`sigma`, default 0.02), so low-copy segments carry the weight.
  - The copy number of a segment is chosen jointly from its depth (`depth_sd`, default 0.15) and its overlaps, within 2 copies of the depth guess and at least 1. So a noise segment of the depth is not read as a copy number change, and every segment is scored at every scale.
  - Cells below `min_fragments` (default 3e5) get no estimate ("no_estimate").
  - Two passes: a wide prior of A first, then a prior per group from the cells of the first pass (median, or a linear fit on `prior_covariates`).
  - Output: colData `A_cell`, `A_cell_se`, `A_prior`, `A_prior_sd`, `scale_k`, `scale_ploidy`, `scale_rpcn`, `scale_posterior`, `A_states`, `A_min_state`, `A_status` ("ok", "ambiguous", "no_low_state", "off_prior", "no_estimate") and the assay `copy_A`.
  - Switches, off by default: `tau = "cell"` (divides the expectation by `1 + (depth_index − 1) / N`), `rate`.
  - Known limits: a cell with one copy state cannot fix its scale from the overlaps; the prior of its group decides. A flat cell at 6 copies or more is flagged ("ambiguous" or "no_low_state"); on real cells 8 against 9 copies is not decided. The `tau` switch made the scale worse on real cells and should stay off.
  - `cell_offset_F()`, `ploidy_correction()` and `copyCall()` are not changed. Their connection to the new fit (R7) waits for the comparison on real data.
- **Artefactual duplicates (R8).** `process.batch` now counts, before `filter.bed`, the fragments that share a start or an end with a fragment of the same orientation (`dup_same`), the positions that fragments of the two orientations share (`dup_opp`, the chance level) and the fragments (`dup_fragments`); `dup_rate = (dup_same − dup_opp) / dup_fragments`. New internal `count_sisters()`.
- **`tn5_loading()` (R8).** Descriptive estimate of the proportion of poorly loaded Tn5: `tn5_halfsite_rate = dup_rate / (p · e²)` half-sites per full insertion, with the capture fraction p from the same-molecule neighbours and a capture penalty e (default 0.6), and `tn5_poorly_loaded = rate / (1 + rate)`. Not calibrated; no function uses it. Its limits are in the help page.

## Tests

- `tests/testthat/test-excess-A.R` (synthetic, 51 expectations): flat diploid cells; diploid cells with noise segments in the depth; aneuploid cells with three states; flat cells at 4 and 6 copies among diploid cells; chrX in no fit; an outlier of the excess; the two switches; covariates of the prior; `count_sisters`; `tn5_loading` against a hand calculation.

# Songbird 1.10.0 (branch `overlap_hmm`, 2026-11-19)

Change set A of the reduced model (`TODO.md` items R1 and R2; evidence in `reviews/gap_checks_2026-11-19.md` and in the report section "1.9.0 diagnostics", 10.1, both outside the repository). The overlap model does not change.

## Changed results

- **Segmentation (R1, closes N1 / D1).** `process.cell` gave the bins that QDNAseq filtered to `ubh_segment` as 0 reads, and the segmentation made breakpoints around them. The new `segment_reads()` leaves these bins out of the segmentation. They keep the value 0 in `segmented`, as before. The `segmented` assay of the other bins changes, and with it everything that reads it: `copyCall`, `hmm_rpcn` and `hmm_ploidy` of cells with bins above the HMM ceiling, `flat_share`, the S-phase mask and the QC flags from depth. Objects must be made again with `process.batch` to get the new segmentation.
- `create_sce_from_res` is not changed (it has no record of the filtered bins).

## New

- **`depth_dispersion()` (R2, first step of N12).** Per cell: `depth_cv2`, the extra-Poisson squared CV of the fragment counts per bin against the pooled profile of the other cells, with one normaliser per chromosome (or per depth segment); `depth_index`, the same as an index of dispersion; `depth_cv2_bins`. Autosomal bins only. It is a noise measure. No expected overlap count is corrected with it.
- The per-cell table of `process.cell` has a new column `reads_filtered`.

## Tests

- `tests/testthat/test-depth-noise.R` (synthetic): the filtered bins do not make breakpoints; `depth_cv2` is 0 for count noise and tau / k for a per-copy variance; the normaliser per chromosome takes out the variance between chromosomes; `unit = "segment"` takes out a copy-number change inside a chromosome.

# Songbird 1.9.0 (branch `overlap_hmm`, user decisions 2026-11-14)

HMM ceiling at 9, a per-cell offset F, one combined QC verdict, and a plot of F against index hopping. The design, with the user's decisions and the evidence, is in `reviews/v190_design.md` (outside the repository). It follows report section 7 ("1.8.0 QC modules, Q.8"), finding 1 (wells at the HMM's top state), and reports 7k/7l (the cap rule).

The change set was implemented, adversarially reviewed (23 findings, all fixed or documented) and tested on synthetic data only. The full suite has 1,867 expectations (1,320 in 1.8.0). R CMD check: 0 errors, 0 warnings, 1 note (QDNAseq.hg19/hg38, present since 1.3.0).

## Changed results
- **HMM ceiling ("cap-9").** The overlaps cannot tell the upper HMM states apart: (k - 1)/k changes by about 1% from 9 to 10 copies, and a 1-2% error in g moves a call by about one copy. `overlap_hmm()` (and `ploidy_correction(method = "overlap")`) therefore treats bins called above `max_identified_state = 9` (states 10-12) as *unidentified*:
  - `hmm_ploidy` is **redefined**: the mean over the HMM bins of the HMM state in identified bins and of `round(segmented / hmm_rpcn)` in unidentified bins, where `hmm_rpcn` is the median reads per copy of the identified bins. Without unidentified bins it equals the 1.8.0 value, which is kept as `hmm_ploidy_raw`. `corr.ploidy` takes the new value for HMM cells.
  - `ploidy_source = "above_range"` (no ploidy, NA copy calls) now also for an HMM cell with less than `min_identified_share = 0.5` of its bins identified, and for a pooled-ratio cell whose DNA content K - N F exceeds `max_identified_state`. Before, only r/g >= 1. `too_shallow` is still checked first.
  - `copyCall(anchor = "hmm")` sets reads per copy from the identified bins only; every bin, unidentified ones included, is still called as `round(segmented / reads per copy)`. Objects from 1.8.0 or earlier (no `hmm_max_identified_state`) use all HMM bins, with a message.
  - `overlap_qc()`: `qc_above_range` follows `ploidy_source`, so it fires for the new reasons too. A pooled-ratio cell that becomes above range now has `qc_shallow` FALSE (`qc_pass` is FALSE either way).
  - The assay `hmm_cn` keeps the raw Viterbi states 1-12; nothing is overwritten. With the default F = 0, `hmm_cn` and `pooled_ploidy` are identical to 1.8.0.
  - Functions that read `hmm_ploidy` (`fit_overlap_g()`, `cell_cycle_label()`, `cell_qc_score()` when `wc_K` is missing) see the new value, so they change slightly in cells with bins above 9.
- **New colData from `overlap_hmm()`:** `hmm_ploidy_raw`, `hmm_rpcn`, `hmm_unidentified_frac`, `hmm_identified_bins`, `hmm_max_identified_state`. `overlap_qc()` adds the value `qc_unidentified_frac` (no flag of its own).

## New: well offset F in the HMM, and per cell
- `hmm_overlap(F = 0)`: the well offset in copies enters the emission as `g * (k + F - 1)/(k + F)`. F = 0 is the 1.8.0 HMM.
- **Interface break in `hmm_overlap()`:** F is its sixth argument, between `g` and `p_stay`. A 1.8.0 call that passed `p_stay` by position now sets F; name the argument. (Calls by name are unaffected.)
- `overlap_hmm()` and `ploidy_correction()` gain `max_identified_state = 9`, `min_identified_share = 0.5`, `F = 0`, `cells_per_well = 1`, `F_window = c(-0.1, 0.9)`, `F_max = 0.6`, `F_passes = 3` and `min_modal_bins = 50`. These are added at the end, so positional calls of these two functions still work. F is a number, one value per cell, a colData column name, or `"cell"`; the HMM of each cell uses the well offset N F, and `pooled_ploidy` is K - N F.
- **`cell_offset_F()`** (new, exported): the per-cell F from the HMM's modal state. Over the modal-state bins (identified bins only), K_m = 1/(1 - r_m/g); the well offset o = K_m - k* lies in the one-copy window [-0.1, 0.9), and F_cell = o / N. Columns `F_cell`, `F_cell_se` (Poisson only), `F_status` ("ok", "unreliable" for F_cell > `F_max`, "no_estimate"), `F_reliable`, `F_modal_state`, `F_modal_hmm_state`, `F_modal_bins`, `F_modal_share`, `F_modal_K`, `F_modal_C`; settings in `metadata()$cell_offset_F`.
- `overlap_hmm(F = "cell")` runs the HMM in passes:
  - pass 1 at F = 0, then at N F_cell per cell;
  - it continues while the modal bins change or F_cell moves by more than 0.01, up to `F_passes` passes;
  - it adds the `cell_offset_F` columns of the final pass, plus `F_passes_used`, `F_converged` (FALSE when the passes ran out before the stopping rule was met; `metadata()$cell_offset_F$n_not_converged`) and `F_cells_per_well` (the N of F_cell, used as the default N downstream);
  - it warns when g = 1, because F needs the cross-cell g of `fit_overlap_g_pairs()`.
- A rerun of `overlap_hmm()` without F = "cell" removes the per-cell F columns of an earlier run, so they cannot be mixed with a new `hmm_cn`.
- **g is checked:** `overlap_hmm()` and `ploidy_correction()` stop on a non-finite, non-positive or wrong-length g. Before, an NA g gave NA results silently. One g per cell is accepted. `overlap_g` is stored per cell.
- With `n_cpu = 1`, a cell whose HMM fails now gives a warning and NA, instead of stopping the call. With more cores, a failing cell no longer takes down the other cells of its chunk.
- `ploidy_call(F = "cell")`: v = K - N F_cell per cell, `F_source` "cell (colData F_cell)", and the new gate **"F_unreliable"** (`F_reliable` FALSE or NA), which applies with any prior, `"none"` included, after the S gate. The group gate `F_unidentified` does not apply then; `params$by_group$F` is the group median of F_cell.
- `cell_overlap_summary(F = "F_cell")` uses the per-cell F (documentation only; column names were already accepted).
- `fit_offset_F()` (mixture, pairs) stays, as a group-level diagnostic.

## New: one QC verdict
- **`qc_overall()`** (new, exported) combines `cell_qc_score()`, `overlap_qc()` and `cell_offset_F()` into `qc_overall` ("fail" > "warn" > "pass"; NA when nothing could be assessed), `qc_overall_flags` (fired checks, then not-assessed markers, joined by ";") and `qc_overall_score` (number of fired checks).
  - fail: `contam_local`, `contam_noindex`, `above_range` (`qc_above_range` or `ploidy_source`), `hmm_top_state`, `missing_chromosome`, `F_unreliable`;
  - warn: `low_library` (low library or `qc_shallow`, reported once), `S_phase`, `hopping_high`, `karyotype`, `depth_vs_hmm`, `adjacency`.
  - Both sets can be changed. Karyotype compares the cell with its `overlap_qc()` group, so in tumours set `group` (sample or clone); S phase is a state, not a defect. `qc_class` and `qc_pass` are unchanged. The sets are in `metadata()$qc_overall`.

## New: F against index hopping
- **`plot_F_hopping()`** (new, exported): per condition, per-cell F (y) against the hopping in copy-number units per cell, x = (k/(1 - f)^2 - k)/N with f = `contam_line` (clipped at 0) and k = `F_modal_state`. Lines y = x ("F all from hopping"), y = `F_max` and the median F; points coloured by `qc_overall` (else `F_status`); a subtitle with n, median F (IQR), median x, Spearman rho, median(x)/median(F) and `contam_scale`; a summary page per condition. Takes one object, a named list of objects or a data.frame; writes the PDF to `file` only and returns the plotted data invisibly.
- `plot_cn_qc()`: the page note (internal `qc_page_note()`) gains a line with `qc_overall` and its flags, `F_cell` +- SE (status) and the unidentified share, when present. Without these columns the pages are as in 1.8.0.

## Other fixes
- `copyCall()` works on an object with one cell (a bug present before 1.9.0).
- `plot_F_hopping()` handles an empty-string condition.
- `ploidy_call(F = "cell")` without a `F_reliable` column applies `F_max` to `F_cell` itself.

## Known limits (from the adversarial review; options are open user decisions)
- **Pass 1 at F = 0 (review T3).** A k-copy bin reads k + F at F = 0, and the boundary between states k and k + 1 lies near k + k/(2k + 1), which is 2.40 at k = 2 and 3.43 at k = 3. With F of about 0.4 or more, cells with bins at adjacent copy numbers can pool them in pass 1. They then converge slowly, or to a wrong F with status "ok".
  - Synthetic, 20 seeds: up to 19 of 20 failures in a near-diploid at F 0.45, and up to 7 of 20 silent failures.
  - Starting pass 1 at a well offset of 0.35 reduced the failures to 0-3 of 20.
  - Accurate cells also often need a 4th pass, so `F_converged` is FALSE for some good cells at `F_passes = 3`.
- **Wrap at the window edges (E1/T1).** A modal offset below -0.1 (a per-cell scale error, or g about 1% too high at 4 copies) wraps to k* - 1. The next pass labels the whole cell one copy lower: `hmm_cn`, `hmm_ploidy`, `corr.ploidy`, copy calls and `dna_content`.
  - With an offset above `F_max` the cell is "unreliable" (`qc_overall` fail), but its copy assay is still written.
  - With an F-equivalent of about -0.5 to -0.3 it is "ok", and the overlaps cannot detect it.
  - An offset of 0.95 is read as -0.05 at k + 1.
- **Depth with an offset (T2).** Foreign DNA adds read depth as well as overlaps, so reads per copy from identified bins is inflated by (k_m + delta)/k_m, with delta between N F/2 and N F. Depth-derived copy numbers are pulled towards the modal state: unidentified bins in `hmm_ploidy`, and every bin in `copyCall(anchor = "hmm")`.
  - Synthetic diploid, cap-9 scenario: `hmm_ploidy` 0.04-0.20 low at F 0.17-0.45.
  - An affine depth model removed the bias in simulation: reads per copy = median(s/(h + delta)), copy = round(s/rpcn - delta).
- **`dna_content` with F = "cell" (T4).** F_cell is measured on the same counts as the whole-cell K. A flat cell therefore gets `dna_content` equal to `F_modal_state` exactly, `ploidy_z` 0 and a posterior of about 1. Only `F_unreliable` catches an offset problem.
- **Shallow cells (T5).** Below about 2 x 10^5 fragments (pooled-ratio cells), noisy HMM labels bias F_cell (+0.18 in synthetic aneuploid cells) and spread it beyond `F_cell_se`. `pooled_ploidy` = K - N F_cell is then noisier than K.
- **`F_cell_se`** is Poisson only, with no error in g and no regional overdispersion, so it is a lower bound (T7).
- **Multi-cell wells (T8).** The window bounds the well offset N F, so for N >= 2, F_cell < 0.9/N and "unreliable" never fires. A per-cell F of 0.45 or more in a 2-cell well wraps.
- The cap rule and F depend on a calibrated g: a 1-2% error in g moves the ceiling by about one copy.
- `plot_cn_qc()` and `plot_cn_heatmaps()` still put read depth on the copy scale with the median of segmented / hmm_cn over all HMM bins, while `copyCall()` now uses identified bins only. The two differ in cells with bins above 9.

# Songbird 1.8.0 (branch `overlap_hmm`, user request 2026-11-14)

QC modules for scoring a chip before cancer samples, plus provenance for data handling. The design and the evidence behind each module are in `reviews/qc_modules_overview.md` (outside the repository); every module was ported from the work-folder prototypes, adversarially reviewed and fixed, and tested on synthetic data only. The full suite has 1,320 expectations (257 in 1.7.0).

## Changed results
- **Cells with r/g >= 1** (more DNA than the overlap model can read: about 8-10 copies and more, e.g. multi-cell or flooded wells):
  - `overlap_hmm()` sets `pooled_ploidy = Inf` and `ploidy_source = "above_range"` at any depth. Before, these were NA, or "hmm" with an HMM pinned at its top state.
  - `ploidy_correction()` gives them `corr.ploidy = NA`.
  - `copyCall()` gives them NA copy calls (`copy_anchor = "none"`), instead of a silent search over 2-8.
  - `overlap_qc()` flags them with the new `qc_above_range` (part of `qc_pass`) instead of `qc_shallow`.
  - The legacy `overlap_ploidy` is Inf instead of NA.
  - `plot_cn_heatmaps()` colours "above_range" in its ploidy-source annotation (and any unknown source grey). Before, it stopped with "cannot map colors to some of the levels" (found scoring chip 139566A).
- **`plot_cn_heatmaps()` without `cycle_label`** no longer fails on objects with more than one cell.
- **`pooled_ploidy` excludes near-empty bins**: those below `min_bin_fraction` × the cell's median, the same mask as the HMM. This changes the pooled ratio slightly for cells with lost chromosomes.

## New: per-cell and chip-level QC
- **Helpers (`R/cellSummary.R`):**
  - `well_position()` reads plate row and column from the `-R##-C##` cell ID;
  - `cell_overlap_summary()` gives whole-cell `wc_K = 1/(1 - r/g)`, `wc_v = K - N F`, `flat_share`, and the adjacency molecule count `km` with its DNA-content label `km_label`: G1 <= 1.15, between, S 1.40-1.65, G2 1.65-2.2.
- **Contamination from adjacent wells and index hopping (`R/chipContamination.R`):** the exact-fragment twin test across all wells of a chip.
  - `chip_wells()` lists the wells. `count_twins()` keys same-chromosome, opposite-strand fragments and counts shared keys per well pair with a sparse matrix product; pile-ups in more than `cap` wells are left out.
  - `fit_chip_contamination()` fits chance per experiment pair, a per-well hopping floor, a distance kernel along shared rows and columns, and diagonal exchange, with quasi-Poisson weights and dispersion per region, iterated to convergence.
  - Per-well shares: `contam_hop`, `contam_local`, `contam_line`, `contam_noindex`, `contam_total`, with z-scores.
  - With read pairs and library share per well (`well_exposure()`), the shares are on the foreign-DNA scale. Otherwise they are observed twin shares, a lower bound (`contam_scale`).
  - Wells without pairs of a type are not assessed (NA).
  - `add_contamination()` joins the shares into colData.
- **S phase (`R/sphaseQC.R`):**
  - `bin_rt_track()` maps a user-supplied replication-timing track onto the bins. No track is bundled.
  - `sphase_score()` fits the depth slope on replication timing, with a sign check on the overlap rate. The null is circular shifts of non-flagged cells, split into halves for t99 and for the false-positive rate.
  - Reference: `"two_pass"` (default) or `"lowest_mode"`. The metadata reports `low_mode_tilt` to show a reference tilted by many S cells.
  - Wells with any cell count other than 1 are uncalibrated.
- **QC score (`R/cellQC.R`):** `cell_qc_score()` gives `qc_class` (pass / warn / fail), `qc_score` (number of checks triggered), `qc_flags` and `qc_contam_copies`.
  - fail: local or no-index exchange;
  - warn: high hopping, low library, S phase.
  - Missing inputs are "not assessed".
- **Chip heatmaps (`R/plotChipQC.R`):**
  - `chip_table()` combines colData of one or several objects.
  - `plot_chip_qc()` writes 72 × 72 pages per value (log scale for shares, categorical for classes), with experiment blocks outlined. A contamination fit adds neighbour-pair and kernel pages.
- **Pairwise g (`R/overlapCalibration.R`):** `fit_overlap_g_pairs(n_pairs = 12)` merges pairs of cells in silico. g = sum C_x / sum E_x over the cross-cell overlaps, with the start pool rebuilt from all cells, a bootstrap CI, and disjoint or reused pairs. It is not circular, unlike `fit_overlap_g()`, which is kept.
- **Offset F, two methods:** `fit_offset_F(method = c("mixture", "pairs"))`.
  - `"mixture"`: the guarded {2, 4, 8} mixture optimiser; F is reported as identified only when all six guards hold, otherwise with a reason.
  - `"pairs"`: the median of F = 2 K_G1 - K_G2 over G1 × G2 cell pairs, with a check that the spacing is 2. It is not independent of the mixture when mixture labels are used.
- **Prior for flat cells (`R/ploidyPrior.R`):** `ploidy_call(ploidy_prior = c("none", "248", "even"))`.
  - It computes a whole-cell posterior over k = 1-10, with gates in this order: multi, shallow, QC fail, S, F unidentified, above range, below range, not flat.
  - Classes `between`, `non_lattice` and `out_of_model`, plus a per-group sample gate. It is report-only and does not change `hmm_cn`, `corr.ploidy` or `copy`. Default `"none"`.
  - `ploidy_reachability()` gives the confident and the called v bands. At the default settings only 2 and 4 can be called confidently.
- **Per-cell profile pages:** `plot_cn_qc()` adds a second subtitle line with the QC class, S phase, contamination share and prior call when present (internal `qc_page_note()`), and lists `above_range` among the failed flags.

## New: provenance and data handling
- **`split_merged_bam()`:**
  - writes `split_manifest.tsv`: one row per call with source BAMs, sizes, times, index, parameters, versions, counts and status (completed or stopped);
  - copies small metadata tables given in `metadata_files` (e.g. DLP `alignment_metrics.csv.gz`, `hmmcopy_metrics.csv.gz`) into `outdir/metadata/` with md5s, so the output stays self-contained when the raw data are archived;
  - takes a `tmpdir` argument for its temporary folder.
- **Well metadata:**
  - `read_well_metadata()` reads explicit DLP metrics files into `well_*` columns (row, column, total reads, duplicate fraction, library size, quality, DLP S phase);
  - `well_exposure()` gives the read pairs M and the sequenced library share s;
  - `add_well_metadata()` joins the columns into colData.
- **`process.batch()`** records provenance in `metadata(sce)$songbird`: version, date, genome, bin size, `tag_overlap`, `dup_window`, `near_start_exclusion`, bedpe folders and cells. It takes `well_metadata`. `fit_overlap_g_pairs()` reads these settings back.
- **No function searches fixed folders.** Every input is an explicit argument, and files are written only where the user says.

## Dependencies
- Imports gain `Matrix`, `S4Vectors` and `tools`.

# Songbird 1.7.0 (branch `overlap_hmm`, tool requested 2026-11-12)

Per-cell fragment files straight from a merged DLP+ BAM.

## New

- `split_merged_bam(bam, outdir, cells = NULL, cell_tag = "CB", min_mapq = 30, cores = 4)` reads one or more merged BAMs, such as the DLP+ pipeline's `all_cells_bulk.bam` and `all_cells_bulk_control.bam`, in which each read carries its cell in the `CB` tag. It writes one `individualBams/<cell>.bam.bedpe.gz` per cell, plus `CellIDList.txt` and `split_summary.tsv`.
  - **No per-cell BAM files.** Each BAM is read once through its index (`.bai` or `.csi`), contig by contig, in parallel.
  - **It reproduces `bam_preprocessing/preprocess_mergedBam.sh`:**
    - cells from the header's `@CO CB:` lines;
    - reads `-q 30 -f 3 -F 3072`, plus `fixmate -r`;
    - `markdup -r` within each cell: duplicates have the same contigs, unclipped 5′ ends (soft and hard clips) and strands of both mates, whichever mate is read 1. The best pair by summed base qualities ≥ 15 is kept; a missing quality string counts 255 per base; ties go to the read name first in byte order. Pairs whose two reads both fail QC are not deduplicated, as in `markdup`;
    - `bedtools bamtobed -bedpe -mate1` columns, with the lower MAPQ as score;
    - mates on different contigs are written too.
  - **Same lines as the shell pipeline, apart from row order.** Rows follow the header's contig order, sorted by start within a contig, whatever `cores` is.
    - Six hTERT-1 cells of chip 139566A, rebuilt from their merged BAM, match the existing per-cell files (about 5.5 million fragments) apart from one line.
    - The tests compare the two on hand-built and random merged BAMs whenever samtools and bedtools are installed.
    - **Deliberate exceptions** (documented in `?split_merged_bam`), all on input that DLP+ BWA output does not contain or that `load.preprocess.bed` drops:
      - the end-of-file artefact of `bedtools bamtobed -bedpe`: when a cell's name-sorted file ends with an unpaired read, the read before it is written again, paired with itself. That is at most one line per cell, and it was the one line above;
      - same-strand (FF/RR) pairs are deduplicated by the same rule as other pairs;
      - read names equal under `samtools sort -n` (leading zeros) are kept;
      - reads with neither or both read-1/read-2 flags count as orphans.
  - **Several BAMs are combined per cell** and deduplicated together; a file given twice is read once. Reads whose name occurs more than once as read 1 or read 2 (the same reads in two inputs) are counted as `multi`, not written, with a warning.
  - **Cells without fragments get no file**, with a warning; they are recorded in `split_summary.tsv`.
  - **Resuming.** Cells already done are skipped, so an interrupted run resumes; `overwrite = TRUE` redoes them. The summary and cell list keep the rows of cells not redone.
  - **Robustness.** Workers that die or fail, and incomplete or missing outputs, stop the run with an error; outputs are written atomically.
  - **Memory.** Base qualities are read only for duplicate candidates. Contigs are packed into at least 24 groups, so chromosome 1 forms its own group whatever `cores` is, and total memory scales with `cores`. Measured on a 12 GB merged BAM (49 cells, about 117 million passing reads): 13 GB peak in the chromosome 1 worker, about 1.4 KB per read.
  - `split_summary.tsv` columns: `reads`, `pairs` (before duplicate removal), `duplicates`, `fragments`, `orphans`, `multi`, `file`; `reads = 2 pairs + orphans + multi`.
  - Needs the Bioconductor packages Rsamtools, GenomicAlignments and Biostrings (now in Suggests). The samtools, sinto and GNU parallel programs are not needed.

## Fixed

- **Cell IDs without BAMs.** `process.batch(bedpes = )` without BAMs named every cell `"NULL"`. `process.cell()` now takes the cell ID from the bedpe file name (`<cell>.bam.bedpe.gz`, `<cell>.bedpe.gz`, ...), the same key `check_bam_bedpe_pairs` uses.
- **Empty bedpe files.** An empty bedpe file (a cell without passing reads) stopped `process.cell()` and the whole batch. It now gives NA bins, as a cell with fewer than 100 fragments does.

## Note

- `process.batch(bedpes = )` runs without per-cell BAMs. Read depth per bin is then the number of fragments in the bedpe, GC- and mappability-corrected by QDNAseq (the existing no-BAM path of `estimate.ploidy`). Checked on 4 cells of hTert-1-BLT-1X: all assays filled, and `ploidy_correction(method = "overlap")` and `copyCall` ran.

# Songbird 1.6.0 (branch `overlap_hmm`, Phase 3 of the 2026-11 fix plan)

Calibration of the overlap rate, cell-cycle labels and per-cell QC.

## New

- `fit_overlap_g()`: fits the calibration factor g (C = g · (k − 1)/k · E) on control cells of known copy number.
  - By default it uses G2 cells of a diploid control (k = 4): HMM ploidy within 4 ± 0.5, ≥ 90% of bins in one state, and the ploidy from the HMM.
  - Per cell, r is taken over its bins in state 4, and g = median(r) / 0.75.
  - Pass the result to `ploidy_correction(g = )`. A g fitted on G1 cells (k = 2) is wrong at 4 copies and above.
- `cell_cycle_label()` labels cells "G1", "S", "G2" or ">G2" by their HMM ploidy relative to the G1 level of their group. The G1 level is the lowest clear peak of the group's ploidy distribution, so single odd cells below it are ignored. It adds colData `cycle_label`, `cycle_ratio` and `cycle_base`.
- `ploidy_summary()`: cells, HMM ploidy and mean copy call per group.
- `overlap_qc()`: per-cell flags and `qc_pass`:
  - `qc_top_state`: most bins in the top HMM state;
  - `qc_karyotype`: per-chromosome depth differs from the group's;
  - `qc_missing_chromosome`: an autosome with almost no reads;
  - `qc_depth_vs_hmm`: read depth disagrees with the HMM states;
  - `qc_shallow`;
  - `qc_adjacency`: from `adjacency_qc()`, below.
- `count_adjacency()` counts same-molecule neighbours: pairs whose untrimmed ends overlap the next fragment's start by 8–10 bp (the Tn5 target-site duplication), in opposite orientation, with a background at 15–40 bp.
  - `process.batch()` counts them in its first pass and stores the assays `overlap_D_sig` and `overlap_D_bg`.
  - `overlap_fragments()` now keeps `Strandedness`.
- `adjacency_qc()` checks each cell against the line X = g − (g/μ′)·Y (2026-11 review, P4):
  - X = ΣC/ΣE is the overlap ratio, from other copies;
  - Y is the excess of same-molecule neighbours per Σ N(N − 1)/L, from the same copy.
  - Per group, a robust fit gives `adj_g` (the intercept), `adj_mu` and `adj_r2`. Cells with |z| > 3.5 are flagged.
  - Flags are set only where the line holds (R² ≥ 0.3); otherwise they are NA with a warning.
  - In run 139566A the line held in all three samples: R² 0.95 (hTERT-1), 0.95 (hTERT-2) and 0.93 (HEK; the 2026-11 review's window counts had given 0.03). It flagged 4 hTERT-1, 1 hTERT-2 and 4 HEK cells, plus 10 near-empty wells.
  - The intercept (1.00–1.04) is not a substitute for `fit_overlap_g()` (0.977). The overlap rate is about 4% above (k − 1)/k at 2 copies and about 2% below at ≥ 4, which tilts the line.
- `plot_cn_qc(sbird_sce, file)` writes one PDF.
  - The first page plots HMM ploidy against the mean copy call, and the overlap–adjacency line with flagged cells.
  - Then one page per cell shows three copy-number estimates on one axis along the autosomes:
    - read depth: corrected reads scaled with the `copyCall` anchor, and the final copy calls;
    - overlaps: a rolling 1/(1 − ΣC/(g·ΣE)), the HMM state, and the value per HMM segment;
    - adjacency: a rolling μ′·ΣN(N − 1)/L / Σ(excess neighbours), i.e. 1/H.
  - Cells are ordered by cycle label and ploidy, and each page lists its failed QC flags.
- `plot_cn_heatmaps(sbird_sce, file)` writes six cells × bins heatmaps of copy number in one PDF: an overview page, then each heatmap on its own page.
  - Rows: read depth, overlaps, adjacency. Columns: per bin, and segmented.
  - The segmented panels are the copy calls, and the overlap and adjacency values pooled within the read-depth segments. `segmentation = "hmm"` uses the HMM segments instead.
  - The panels share the `plot_heatmap` copy-number colours, are split by chromosome, and carry cycle-label, ploidy-source and QC annotations.
  - `raw_window` smooths the per-bin overlap and adjacency panels.
- `plot_overlap_scatter(sbird_sce, file)` and `plot_adjacency_scatter(sbird_sce, file)` each write one PDF with one page per cell. Each dot is an HMM bin, coloured by its HMM state.
  - Overlaps: x is the expected overlap count E and y is the observed C. The dashed lines are y = g·(k − 1)/k·x for k = 1–8.
  - Adjacency: x is the expected number of same-molecule neighbours at one copy, μ′·N(N − 1)/L, and y is the observed excess, D_sig − 3/26·D_bg. The dashed lines are y = x/k.
  - Four fits are drawn, and the subtitle gives the copies each slope implies:
    - colour: least squares in black, identity-link Poisson in green;
    - line: through (0, 0) solid, free (with intercept) dot-dash.
  - For overlaps, the Poisson fit through (0, 0) is ΣC/ΣE, consistent with the HMM.
  - For adjacency, y is background-subtracted and can be negative, so the Poisson fits are quasi-Poisson: each bin's variance is its mean plus the background's variance.
  - On the 2026-11 data the lm through 0 read 0.15–0.25 copies above ΣC/ΣE in every group. In cells with several copy-number states every fit leans towards the high-copy bins.
- `plot_count_scatter(sbird_sce, file)` writes one PDF with one page per cell: each bin's raw counts, same-molecule neighbours above background (D_sig − 3/26·D_bg, x) against overlapping pairs (C, y).
  - The theory is a fan of lines through the origin: C = (k − 1)·g/(μ′ρ)·D for k = 1–8, with ρ = ΣN(N − 1)/L / ΣE of the cell.
  - Depth moves a bin outward along its line; copy number changes the line.
  - Same layout as `plot_rate_scatter()`: HMM state and reads per bin, pooled diamonds, and four fits, here through (0, 0) or free. The subtitle gives the copies each slope implies.
- `plot_rate_scatter(sbird_sce, file)` writes one PDF with one page per cell: each bin's adjacency rate (D_sig − 3/26·D_bg per N(N − 1)/L) against its overlap rate (C/E). These are the per-bin versions of Y and X in `adjacency_qc()`.
  - The theory line is y = g − (g/μ′)·x, with k copies at (μ′/k, g·(k − 1)/k). The cell's pooled point is marked with a cross.
  - Each page has two panels: dots coloured by HMM state (left) and by raw reads per bin, the `counts` assay (right).
  - Diamonds pool the bins per HMM state (left) and per decile of reads (right). Pooling removes most of the per-bin noise.
  - Four fits are drawn: least squares on the rates and Poisson on the counts, C ~ Pois(E·(a + b·x)), each with the intercept held at g and free. Per bin x is noisy, so the fitted slopes are flatter than the theory (regression dilution).
- `grDevices` and `grid` added to Imports.

## Changed

- `overlap_hmm()` and `ploidy_correction()`:
  - Bins with fewer than `min_bin_fraction` (0.1) of the cell's median fragments per bin are left out of the HMM. There is no 0-copy state, and with E near 0 any state fits; a cell that had lost two chromosomes got states 11–12 on them. Their `hmm_cn` is NA, and `hmm_ploidy` can change slightly.
  - The 1-copy emission floor `eps` (0.01) is now an argument.
  - The g used is recorded per cell in colData `overlap_g`.
- Tests (synthetic):
  - g is recovered from 4-copy cells;
  - near-empty bins are left out;
  - G1, S and G2 labels, and the lowest-peak rule;
  - QC flags on a cell modelled on the HEK outlier.

## Effect on results

Measured on the 300 cells of run 139566A; hTERT-1 was used as the diploid control.

- **Calibration factor:** g = 0.977, fitted on 18 hTERT-1 G2 cells (r = 0.733 [0.729–0.737]). A fit on G1 cells would give 1.030.
- **HMM ploidy, median per group:**

  | group | uncalibrated → calibrated |
  |---|---|
  | hTERT-1 G1 | 2.02 → 2.03 |
  | hTERT-1 G2 | 3.99 → 4.03 |
  | two-cell wells 2+2 | 3.99 → 4.02 |
  | two-cell wells 2+4 | 5.09 → 5.99 |
  | two-cell wells 4+4 | 7.26 → 8.46 |
  | HEK cells labelled G1 (passing QC) | → 3.37 |

  Copy means follow: 1.98, 3.95, 3.97, 5.96, 8.27 and 3.16.
- **In-silico merges** of hTERT-1 cells, 15 each, read 4.04 (G1+G1), 6.02 (G1+G2) and 7.89 (G2+G2). Real 4+4 wells read higher (8.46): cells sharing a well share biases.
- **Cycle labels** match the review's groups: hTERT-1 G1 cells 67/72 "G1", G2-like 20/23 "G2", 2+2 wells 30/30 "G1", 2+4 wells 54/54 "S".
- **QC:** all hTERT and two-cell-well cells pass apart from 3 shallow cells and 1 top-state well. In HEK, 87 of 94 pass. The flags catch a cell that had lost 2 chromosomes and a probable HEK doublet beyond 12 copies.

# Songbird 1.5.0 (branch `overlap_hmm`, Phase 2 of the 2026-11 fix plan)

The overlap HMM becomes the ploidy estimator, and copy calls take their scale from it. **Default results change** for runs made with `process.batch(overlap = TRUE)`. The 1.4.0 behaviour is still available with `ploidy_correction(method = "window")` and `copyCall(anchor = "peak")`.

## New

- `hmm_overlap()` (exported): a per-cell HMM on the all-pairs counts.
  - Emission `C_b ~ Poisson(g · max((k − 1)/k, 0.01) · E_b)`, states 1–12.
  - One transition matrix for all chromosomes, fitted by scaled Baum–Welch with a Dirichlet prior, so a state that is never visited cannot produce NaN.
  - Viterbi decoding per chromosome.
- `overlap_hmm()` (exported): runs the HMM on every cell over the autosomal `overlap_bin_set` bins. It adds:
  - assay `hmm_cn`;
  - colData `hmm_ploidy`, `hmm_frac_modal`, `hmm_bins`, `overlap_fragments`, `pooled_ploidy` and `ploidy_source`.

## Changed

- `ploidy_correction()` gains `method`, `expectation`, `g`, `states`, `min_fragments` and `n_cpu`. The default method is "overlap" when the overlap assays exist:
  - `corr.ploidy` = the cell's own HMM ploidy;
  - there is no clustering (`pc_groups` is not computed) and no `detect_wgd()`; `wgd` = NA;
  - a G2 cell, or a cell after whole-genome doubling, reads about twice the ploidy instead of sharing its cluster's value;
  - cells with fewer than `min_fragments` (3 × 10⁵) fragments in the HMM bins use the pooled ratio 1/(1 − r/g). The HMM's mean reads too high at low depth. On thinned real cells, the HMM beat the pooled ratio from about 2–3 × 10⁵ fragments for simple genomes and from about 5 × 10⁵ for strongly aneuploid ones;
  - cells with fewer than `min_fragments_pooled` (10⁵) get no overlap-based ploidy (`ploidy_source` = "too_shallow", `corr.ploidy` = NA), so `copyCall` searches modal states 2–8 as before. Without this floor, near-empty wells (10–40 k fragments) got pooled ploidies of 13–423 and copy calls of 13–23.
- `copyCall()` gains `anchor`, which defaults to "hmm" when `hmm_cn` exists.
  - For cells whose ploidy came from the HMM, reads per copy = the median of segmented depth / `hmm_cn`, and copy = round(segmented / reads per copy).
  - This replaces the search over modal states and the tuning of reads per copy, whose upper limit made some diploid cells haploid (TODO 0.5).
  - The scale used is reported per cell in `copy_anchor`.
- `fitMeans()` gains `cn_anchor`, which does the anchored calculation above.
- Tests (synthetic):
  - the HMM recovers known profiles, including 8 copies;
  - g scaling, and bins without an expectation are skipped;
  - per-cell ploidy, with the pooled ratio for shallow cells and no ploidy for very shallow ones;
  - anchored copy calls, robust to a 5% wrong anchor;
  - the choice of anchor per cell.

## Effect on results

Measured on the 300 cells of run 139566A with the README default path. The HMM is uncalibrated (g = 1). The `process.batch()` outputs are identical to 1.4.0.

| group (expected) | `corr.ploidy` 1.4.0 → 1.5.0 | copy mean 1.4.0 → 1.5.0 | modal copy number, cells |
|---|---|---|---|
| hTERT-1 G1 (2) | 2.31 → **2.02** | 2.17 → **1.99** | modal 2: 44 → 70; modal 3: 26 → 2; modal 1: 2 → 0 |
| hTERT-1 G2-like (~4) | 2.44 → **3.99** | 2.72 → **3.95** | modal 4: 0 → 21 of 23 |
| two-cell wells 2+2 (4) | 4.01 → **3.99** | 4.03 → **3.97** | modal 4: 20 → 27 of 30 (the other 3 read 2; probably wells with only one cell) |
| two-cell wells 2+4 (6) | 4.37 → 5.09 | 4.14 → 4.99 | compressed; calibration follows (Phase 3) |
| two-cell wells 4+4 (8) | 4.37 → 7.26 | 4.45 → 7.06 | compressed; calibration follows (Phase 3) |
| HEK G1-like (3.3–3.5) | 3.42 → **3.29** | 3.16 → 3.16 | modal 3: 24 of 28 |
| HEK S/G2 | 3.45 → 5.39 | 3.23 → 5.39 | G2 cells are no longer averaged with G1 cells |

The HMM ploidies reproduce the 2026-11 review's uncalibrated values (2.02 / 4.00 / 3.98 / 5.09 / 7.30 / 3.30) within 0.04.

# Songbird 1.4.0 (branch `overlap_hmm`, Phase 1 of the 2026-11 fix plan)

New all-pairs overlap counting, with an expected count taken from the run's own fragment starts. The change is additive: `est_ploidy`, `corr.ploidy` and `copy` are computed exactly as in 1.3.1. The new per-cell `overlap_ploidy` is reported next to them and is not yet used downstream; Phase 2 will use the counts in an overlap HMM.

## New

- `process.batch()` gains three arguments:
  - `overlap = TRUE`: count all-pairs overlaps and their expectations; FALSE gives the 1.3.1 output;
  - `near_start_exclusion = 10`;
  - `expectation = c("panel", "mask")`.
- **All-pairs counts** (`count_fragment_pairs()`). For every fragment (nse + 1 < length < the cell's length cap), C counts the other fragments that cover its start and start more than `near_start_exclusion` bp before it. Fragments of one molecule never overlap, so per bin the count is (k − 1)/k times its expectation. Unlike the window count of `estimate.ploidy()`, every covering fragment counts, whatever its length.
- **Expected counts from the run** (`expected_pairs()`):
  - E = Σ over pairs [Π(x − nse − 1) − Π(x − L_T)] / Z_b, with Π the cumulative start density on 50 bp tiles, taken from the run's other cells (the cell itself is left out);
  - `panel`: the pooled starts of the other cells;
  - `mask`: uniform over the tiles where the other cells have starts (the data-driven mappable length);
  - either replaces the QDNAseq length × bases × mappability expectation, which is about 13% short for these fragments.
- **Two passes.** `process.batch()` now reads the run twice. The first pass (in chunks of 2 × `n_cpu` cells) also returns each cell's all-pairs counts and its starts per tile, which are pooled; the pool takes about 250 MB for hg38. The second pass re-reads each bedpe to compute E.
- **New outputs:**
  - assays `overlap_N`, `overlap_C`, `overlap_E_panel`, `overlap_E_mask`;
  - `rowData` `overlap_bin_set`: bases ≥ 90, mappability ≥ 50, and QDNAseq `use` or mappability ≥ 80; 88% of hg38 autosomal 500 kb bins, against 35% for `est_ploidy`;
  - colData `overlap_r_panel`, `overlap_r_mask` (ΣC/ΣE over the autosomal bin set), `overlap_ploidy` (1/(1 − r) with the chosen expectation; pooled, uncalibrated) and `overlap_max_length`.
- `process.cell()` and `estimate.ploidy()` gain `overlap_nse` (NULL by default). If it is set, the counts and start tiles are attached as attribute "overlap".
- Tests (synthetic):
  - exact pair counts on hand-built fragments;
  - the pool with the cell left out;
  - simulated cells with 2, 3, 4, 6 and 8 copies, read as 2.01 / 3.00 / 4.01 / 6.01 / 7.99 with both expectations;
  - with an uneven start density inside bins, the panel stays at 2.00–8.03, while the mask fails.

## Not changed

- `est_ploidy`, `ploidy_correction()`, `copyCall()` and their outputs. On the 300 cells of run 139566A, these were identical to 1.3.1 in every cell.

## Effect on results and runtime

- **New `overlap_ploidy`** (panel, pooled, uncalibrated), median per group:

  | group | `overlap_ploidy` | old `est_ploidy` |
  |---|---|---|
  | hTERT-1 G1 cells | 2.08 | 1.93 |
  | hTERT-1 G2-like cells | 3.75 | 3.36 |
  | two-cell hTERT wells 2+2 | 3.73 | 3.15 |
  | two-cell hTERT wells 2+4 | 5.20 | 4.49 |
  | two-cell hTERT wells 4+4 | 7.24 | 5.71 |
  | HEK G1-like | 3.51 | 2.68 |

  These reproduce the 2026-11 review's values within 0.02. Calibration and the per-bin HMM follow in later phases.
- **Runtime:** `process.batch()` takes about 2× as long as in 1.3.1, because of the second read of each bedpe (29 vs 14 min for these 300 cells on 40 cores). `overlap = FALSE` restores the 1.3.1 runtime.

# Songbird 1.3.1 (branch `overlap_hmm`, Phase 0 of the 2026-11 fix plan)

Bug fixes. No argument of an existing function changed. `process.cell()` and `get_peak()` are now exported: their 1.3.0 source already carried `@export`, but the 1.3.0 NAMESPACE had not been regenerated. The NAMESPACE also gains `importFrom(stats, ...)` lines. Results change; see "Effect on results". `R CMD check`: 0 errors, 0 warnings, 1 note (already present in 1.3.0: the QDNAseq annotation packages are loaded by name). The TODO numbers refer to `TODO.md` (a local file, not in the repository), and the review IDs to the 2026-11 code review.

## Fixes

- `filter.bed()`:
  - It no longer returns zero rows when a cell has no duplicates (TODO 0.1).
  - Positions are compared only within a chromosome (TODO 0.3).
  - Every fragment is compared with all others of the same chromosome and orientation, once in start order and once in end order. 1.3.0 compared only neighbours in start order and ignored orientation (TODO 0.2).
  - Fragments of opposite orientation that share a site are kept again, as in 1.1.0. Same-orientation shared sites are artefacts, 3–10 times more frequent than opposite-orientation ones.
  - In a 60-cell check, the 1.3.0 rule left 2–9% of the same-orientation artefact pairs and removed the genuine opposite-orientation pairs. Within the bins used for ploidy the two effects cancel: r is within 0.2% of the new rule.
  - `dup_window` (tolerance) works as before, within an orientation.
- `estimate.ploidy()`: the trimming keeps fragments whose overlap count is *at most* the 99th percentile; it was *below*. At most the top 1% is now dropped. Cells whose 99th percentile was 1 kept only fragments without overlaps and got `est_ploidy` = NaN: 12 of 290 cells with ≥ 10⁵ reads in the 2026-11 baseline (TODO 0.3b).
- `count.overlaps()`: densities are divided by the number of positions in each window. The over window has 50 positions; it was divided by 49. The upstream window has `max + 1`; it was divided by `max`. This made r about 2% too high, e.g. 2.04 for a diploid synthetic cell (TODO 0.3c).
- `detect_wgd()`:
  - It returns FALSE, not NA, for cells without a finite estimate. Such cells previously got `wgd` = NA and `corr.ploidy` = NA in clusters where WGD was called (TODO 0.3b).
  - The k-means start is fixed (lower and upper quartile), so the result no longer depends on the random number generator (TODO 0.7).
- `fitMeans()` (review M7, TODO 0.7):
  - The random null (uniform between the 10th and 90th percentiles) is replaced by evenly spaced quantiles of the same distribution.
  - Its sum over the mid-range bins is replaced by its expected value.
  - `copy` no longer depends on the random seed or on `n_cpu`. On the hTERT-1 G1 cells of the baseline, the new null gives the same calls as the random one.
- `process.batch()`:
  - passes `max_length` to `process.cell()`; it was silently ignored (review I1, TODO 0.4);
  - stops when bams and bedpes differ in number, or when their names do not match (review M8, TODO 0.8).
- `plot_heatmap()`: `bin_attribs` without names no longer fails (a typo, `names(bin_anno)`).
- `identify_subclones()`: the unused argument `method` now defaults to NULL. Its old default, `inv_manhattan`, no longer existed.

## Package and documentation

- `DESCRIPTION`: `Biobase`, `methods` and `utils` added to Imports (review M12); `matrixStats` removed from Imports (unused); `testthat` and `withr` to Suggests; testthat edition 3.
- `R/globals.R`: declares the data.table column names and imports the `stats` functions used (R CMD check).
- `tests/testthat/` (TODO S4): synthetic tests with a fragment simulator of known copy number, ported from the 2026-11 review, with at least one test per fix. No real data.
- roxygen documentation corrected (review M9), and `man/` regenerated with roxygen2 7.3.2:
  - Pages removed for functions that no longer exist: `count.doublets`, `gauss_kernel`, `inv_manhattan`, `inv_wasserstein`.
  - New pages: `check_bam_bedpe_pairs`, `get_peak`.
  - `process.cell()` (now with a description) and `get_peak()` are exported, as their `@export` tags intended.
- `README.md` (review M10):
  - the real preprocessing scripts are named;
  - the bedpe pattern now matches `.bedpe.gz`;
  - `dup_window` is documented, and `focal_amps` (removed in 1.3.0) is gone;
  - notes added for `max_length` and for the `method` argument of `identify_subclones()`.

## Effect on results

Measured on the 300 cells of run 139566A with the README default path, against the 1.3.0 baseline. Details are in the Stage 2 report.

- `est_ploidy`:
  - No NaN for cells with ≥ 10⁵ reads (was 12 of 290).
  - Per cell 2–9% lower, mostly from the window normalisation and most at high ploidy:
    - hTERT-1 G1: 1.96 → 1.93;
    - two-cell hTERT wells 2+2 / 2+4 / 4+4: 3.27 / 4.81 / 6.27 → 3.15 / 4.49 / 5.71;
    - HEK G1-like: 2.75 → 2.68.
- WGD:
  - In hTERT-1 the ratio of the two k-means centres fell from 1.89 to 1.74, below `detect_wgd()`'s 1.8 threshold, so no cell is flagged any more (was 14).
  - G1 and G2 cells of a cluster now share one ploidy.
  - More hTERT-1 G1 cells are called triploid (26 vs 14 of 72), and G2-like cells lose their 4-copy calls.
- `copy` (median of the mean copy number over autosomal `use` bins):

  | group | 1.3.0 | 1.3.1 |
  |---|---|---|
  | hTERT-1 G1 | 2.11 | 2.17 |
  | hTERT-1 G2-like | 3.55 | 2.72 |
  | hTERT-2 2+2 | 4.73 | 4.03 |
  | hTERT-2 2+4 | 4.77 | 4.14 |
  | hTERT-2 4+4 | 4.99 | 4.45 |
  | HEK G1-like | 4.13 | 3.16 |

  `copy` is now reproducible.

## Known issues (not fixed here; both deferred to Phase 2, TODO 2.2 and 2.4)

- `detect_wgd()` requires a fold change of 1.8–2.2 between its two groups. The window estimator compresses the G2/G1 ratio to about 1.75, so WGD is not detected in this run. In 1.3.0, the over-window normalisation error (fixed above) pushed it over the threshold in one hTERT-1 cluster. Phase 2 replaces the shared cluster ploidy with a per-cell estimate, so no interim change was made.
- `fitMeans()` tunes the reads per copy within [peak/(m + 0.5), peak/(m − 0.5)], and the null term pushes it to the upper edge in some cells. Bins at the peak then read 1.5 copies and round down. In the baseline, 3 of 72 diploid hTERT-1 G1 cells were called haploid this way. A fix is to be chosen (TODO 0.5).
- `ploidy_correction()` gives one ploidy to each cluster, and clusters mix G1 and G2 cells and two-cell wells. Phase 2 addresses this (TODO 0.6).

# Songbird 1.3.0.9000 (development, branch `overlap_hmm`)

Setup for Stage 2, 2026-11-11. No changes to package code; the R code is identical to 1.3.0.

- `DESCRIPTION`: Version set to 1.3.0.9000. It still read 1.0.0 although the code was tagged 1.3.0.
- Added `NEWS.md` (this file).
- `CLAUDE.md` (project and assistant instructions, including the change workflow) and `TODO.md` (planned changes, mapped to the review issue IDs) are kept in the working folder only. They are listed in `.gitignore`, so they are not in the repository, and in `.Rbuildignore`.
- `.gitignore` now also excludes `.claude/` (local Claude Code state).
- Added `.gitattributes`: LF line endings for text files, and binary files marked.
- `.Rbuildignore` now excludes `CLAUDE.md`, `TODO.md`, `.claude/` and `.gitattributes` from the built package.
- Known issue found while mapping the review onto 1.3.0: `filter.bed()` returns zero rows when a cell has no duplicate starts or ends (`bed[-c(startDups, endDups), ]` with empty indices). This is TODO 0.1.
- Known issues found in the 1.3.0 baseline run (TODO S5):
  - `estimate.ploidy()` returns NaN for cells whose 99th percentile of per-fragment overlap counts is 1 (TODO 0.3b);
  - `count.overlaps()` divides the 50-position over window by 49 (TODO 0.3c);
  - `ploidy_correction()` shares one ploidy across clusters that mix G1 and G2 cells (TODO 0.6).

# Songbird 1.3.0 (2026-07-06, `master`, tag `1.3.0`)

"Commit for Resubmission". Not contained in `hmm_experimental`.

## Input and ploidy estimation

- `process.cell()` replaces `process.bam()`, `process.bedpe()` and `process.bam.bedpe()`. One function now handles bam and/or bedpe input:
  - without a bam, bin annotations come from QDNAseq;
  - without a bedpe, ploidy estimation is skipped.
- `process.batch()` drops `focal_amps` and gains `dup_window = 0`. Genome `mm10` added.
- `load.preprocess.bed()`:
  - drops pairs whose mates map to the same strand (FF/RR);
  - takes fragment coordinates from the two 5′ read ends;
  - removes fragments with non-positive length after the Tn5 trim;
  - gains a new argument `tolerance` (set from `dup_window`).
- `filter.bed()` now treats as duplicates any consecutive fragments whose starts, or whose ends, differ by at most `tol` bp. Fragments are sorted by chromosome, start, end and orientation first. Orientation is no longer part of the key.
- `count.overlaps()`:
  - uses the background window `[Start − 2·max, Start − max]` (introduced in 1.2.0);
  - gains `excl.window = 1`, the number of bp next to the reference excluded from the overlap window;
  - the overlap window is normalised by `min.size − excl.window`.
- `estimate.ploidy()`:
  - drops fragments whose `OlapCount` is outside the 1–99% quantiles before summing. This replaces the bin-level focal-amplification filter.
  - the low-coverage "hybrid" ratio branch is removed;
  - cells with fewer than 100 fragments return NA columns;
  - empty bins are now set to 0 (the former `is.na(counts) <- 0` was a no-op);
  - bedpe-derived reads are rescaled to sum to 10,000.
- Known issue carried over: `process.batch()` still does not pass `max_length` on.

## Copy-number calling

- `sanitize_ploidy()`: the candidate modal states are `round(0.75p)` to `round(1.5p)`. States that would mean whole-genome halving or doubling of the expected ploidy are excluded.
- `fitMeans()`:
  - returns NA for cells with more than 50% empty bins;
  - takes the peak from `get_peak()` (density peak with median fallback, now using its own argument);
  - excludes bins above the 90% quantile from the score;
  - draws the null uniformly over the 10–90% quantiles.
- `ploidy_correction()`: within each clone, WGD and non-WGD cells each get their own mean ploidy, instead of doubling the WGD cells.
- `detect_wgd()` needs more than 2 cells, and the two cluster centres must differ by a factor of about 2 (|fold change − 2| < 0.2).
- `copyCall()`: the per-cell noise is `sqrt(sum(x²))` of the residual matrix, instead of 0.9 × SD.
- `ubh_segment()`: a single-bin segment takes the value of the preceding bin, not the following one.

## Clustering

- `clustering.R` simplified.
- `inv_manhattan()` and `inv_wasserstein()` are no longer exported.

# Songbird 1.2.0 (2026-04-03, `master`, tag `1.2.0`)

"Updating CN Calling and Integer fitting to be more accurate". Not contained in `hmm_experimental`.

- `count.overlaps()`: the background window moves from `[Start − max, Start − min − 1]` to `[Start − 2·max, Start − max]`, normalised by `max.size`.
- `sanitize_ploidy()`: candidate modal states extended up to `round(1.75p)`.
- `fitMeans()`:
  - the null model is drawn uniformly between the minimum and maximum segment means;
  - a Gaussian penalty is added for deviation of the fitted mean copy number from the expected ploidy.
- New `get_peak()`. It is not yet used here, and it referenced an undefined variable; both were fixed in 1.3.0.
- `ploidy_correction(callWGD = TRUE)`: WGD calling can be switched off.
- New internal `poisson_nll()` (removed again in 1.3.0). `process.bam.bedpe()` gets an `@export` tag.

# Songbird 1.1.0 (2026-01-30, tag `1.1.0`)

Bedpe-only input.

- `process.batch()`:
  - accepts bedpe files without bams (`bams = NULL`), and stops if neither is given;
  - the genome must be `hg38`, `hg19` or `hs1` (T2T; previously `chm13v2`).
- `process.cell()` is split into three functions:
  - `process.bam.bedpe()`: bam plus bedpe;
  - `process.bam()`: bam only, with no ploidy estimate;
  - `process.bedpe()`: bedpe only. Bin annotations come from QDNAseq and read counts per bin from the bedpe fragments, followed by QDNAseq filtering and GC/mappability correction.
- The per-cell defaults now match `process.batch()`: `tag_overlap = 10` (was 9) and `focal_amps = TRUE` (was FALSE).
- `estimate.ploidy()` reworked so that it accepts a QDNAseq bin annotation object.
- Preprocessing (`preprocess_splitBams.sh`):
  - the filter for MAPQ ≥ 30, proper pairs and no duplicate or supplementary reads (`-q 30 -f 3 -F 3072`) is applied before name sorting;
  - BAM index files are removed at the end.
- README: either bams or bedpes are required. The banner image is renamed to `banner.jpg`.

# Songbird 1.0.0 (2025-12-22, tag `release`)

First package release ("Preparation for first package release", plus function documentation and README).

- **Workflow:**
  1. `process.batch()`, which runs `process.cell()` per cell:
     - QDNAseq read counts from the bam, with GC/mappability correction;
     - unbalanced-Haar wavelet segmentation (`ubh_segment()`);
     - ploidy estimation from the overlaps of bedpe fragments (`estimate.ploidy()`, `count.overlaps()`, `is.doublet()`).
  2. `ploidy_correction()`: clone-level ploidy with whole-genome-doubling detection.
  3. `copyCall()`: integer copy-number fit per cell (`fitMeans()`, `est_cn()`).
  4. `identify_subclones()`.
- **Exported functions:** `process.batch`, `ploidy_correction`, `copyCall`, `fitMeans`, `est_cn`, `identify_subclones`, `inv_manhattan`, `inv_wasserstein`, `plot_cell`, `plot_heatmap`.
- **Genomes:** hg38, hg19, chm13v2.
- BAM-to-bedpe preprocessing scripts in `bam_preprocessing/`.

## Development before 1.0.0 (2025-02 to 2025-12, from commit messages)

- **2025-02:** initial ploidy-estimation functions and segmentation scripts.
- **2025-03:** first functional package; fix for segmentation blackout regions; plotting functions.
- **2025-04:** genome flexibility; plotting and copy-number fixes.
- **2025-05:**
  - own clustering;
  - refactoring;
  - whole-genome-doubling fixes;
  - simpler, faster segmentation and copy-number calling.
- **2025-06:**
  - removed ploidy correction, bin averaging and the wavelet optimisation of the segmentation;
  - removed minimum SV-size estimates;
  - documentation and R CMD check fixes;
  - clustering and copy-number optimisation fixes.
- **2025-07/08:** fitting on reads instead of segments tried (branch `fitReads`); copy-number calling and clustering consolidated.
- **2025-10/11:**
  - bed filtering reworked;
  - ploidy estimation fixed;
  - reads-per-copy optimiser;
  - mappability filtering actually applied (2025-11-14);
  - fix for single-bin segments;
  - data.table rewrite and probabilistic copy-number assignment (pull requests #2 and #3, branch `dataTable`);
  - preprocessing scripts added;
  - fix for low-coverage cells whose segmentation fits the bin counts exactly;
  - hg19 and T2T fixes; unified parameters.
- **2025-12:**
  - 99% cap on fragment length, against misalignments and slow runs;
  - installation instructions;
  - release preparation.

# Songbird 1.1.0.9000 (side branch `hmm_experimental`, not merged into `master` or `overlap_hmm`)

Experimental overlap-based HMM ploidy estimation, based on 1.1.0 (commits `80fa536` 2026-03-19 and `687c71b` 2026-03-24). It contains none of the 1.2.0 or 1.3.0 changes.

## New functions

- `hmm_ploidy()`: a Poisson hidden Markov model over bins. It runs on the overlap ("doublet") counts against the upstream background and returns a per-bin copy-number path and the cell ploidy.
- `hmm_ploidy_joint()`: a joint HMM on overlap counts and read depth.
- `ploidy_correction_hmm()` and `ploidy_correction_hmm_joint()`: cluster-level ploidy correction based on these HMMs.
  - Selected with `process.batch(ploidy_method = "hmm")`.
  - The choice is stored in `metadata(sce)$ploidy_method`.
- `optimise_symmetric_x()` and `plot_background_decay()`: show how background density decays with distance from the fragment start, and choose the half-width of the symmetric window.
- `plot_hmm_doublet()` and `plot_overlap_fit()`: diagnostic plots.

## Changes

- `process.batch()` gains these arguments:
  - `ploidy_method = c("ratio", "hmm")`
  - `background_method = c("original", "symmetric")`
  - `symmetric_x = 25000`
  - `background_exclusion = NULL`
  - `near_start_exclusion = 0L`
- `count.overlaps()` gains a `"symmetric"` background: ±`symmetric_x` around the fragment start, with the overlap zone removed. It also gains optional `background_exclusion` and `near_start_exclusion` regions.
- `create_sce()` stores the per-cell overlap counts as assays (`Count.Over`, `Count.Upstream`, `Total.Window.Size`, `Bin.Reads`), and the QDNAseq bin annotations `bases` and `use` in `rowData`.
- `detect_wgd()` returns "no WGD" when fewer than two distinct ploidies are available.
- `copyCall()` and `create_sce_from_res()` always use at least one core.
- Commented-out code removed from `clustering.R`.
- `DESCRIPTION`: `S4Vectors` added to Imports; RoxygenNote 7.3.2.
- New run scripts for the 139566A samples: `hTert-1_run.R`, `hTert-2_run.R`, `HEK_1_run.R`.

## Known issues (Stage 1 code review, 2026-11-10/11)

Details, tests and fix options are in `reviews/code_review.md` and `reviews/fix_plan.md`, under `~/Dropbox/DKFZ/Projects/2026-11-10_Songbird/`. How each issue maps onto 1.3.0 is listed in `TODO.md`.

- **C1:** `hmm_ploidy_joint()` returns the middle copy-number state as the ploidy, whatever the data.
- **C2:** the Baum–Welch step of `hmm_ploidy()` is computed in linear space, so rows become NaN when the signal is strong. On real data 62.7% of `hmm_cn` is NA.
- **C3:** the candidate modal states in `sanitize_ploidy()` (`floor(p)` to `round(1.5p)`) let diploid cells be called haploid; 41% of hTERT-1 cells were.
- **I1/I2:** `process.batch()` does not pass `max_length` on, and the bam + bedpe branch drops `background_exclusion`.
- **Bin selection:** ploidy estimation uses only bins with mappability ≥ 90 (35% of autosomal bins).
- **Bin length:** the effective bin length (L × bases × QDNAseq mappability) is about 13% too short for paired-end fragments.
