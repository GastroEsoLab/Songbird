# 1.21.0: deprecated exports (R/deprecated.R). Each export keeps its arguments, warns (class deprecatedWarning) and
# calls its internal copy (.name); the package's own code calls the internal copies. Synthetic data only.

ns <- asNamespace("Songbird")

# the number of deprecation warnings that expr signals (other warnings and messages are muffled)
n_deprecated <- function(expr) {
  n <- 0L
  suppressMessages(suppressWarnings(withCallingHandlers(expr, deprecatedWarning = function(w) {
    n <<- n + 1L; invokeRestart("muffleWarning") })))
  n
}

# the calls of the internal copy .f inside the body of the export f
internal_calls <- function(x, f) {
  if (is.call(x)) {
    here <- if (identical(x[[1]], as.name(paste0(".", f)))) list(x) else list()
    c(here, unlist(lapply(as.list(x)[-1], internal_calls, f = f), recursive = FALSE))
  } else list()
}
# the formals that the export tests with missing(): forwarded only when given (missing() does not see through a
# formal with a default)
missing_tested <- function(ex) {
  m <- regmatches(paste(deparse(body(ex)), collapse = " "), gregexpr("missing\\(([A-Za-z_.][A-Za-z0-9_.]*)\\)",
                                                                       paste(deparse(body(ex)), collapse = " ")))[[1]]
  unique(sub("^missing\\((.*)\\)$", "\\1", m))
}

test_that("every deprecated export has the arguments of its internal copy and forwards each one by name", {
  for (f in DEPRECATED_1210) {
    ex <- get(f, envir = ns); int <- get(paste0(".", f), envir = ns)
    expect_true(f %in% getNamespaceExports("Songbird"), info = f)
    expect_false(paste0(".", f) %in% getNamespaceExports("Songbird"), info = f)
    expect_identical(formals(ex), formals(int), info = f)
    b <- as.list(body(ex))
    expect_identical(b[[2]][[1]], as.name("songbird_deprecated"), info = f)        # first: the warning
    expect_identical(b[[2]][[2]], f, info = f)
    nm <- names(formals(ex)); opt <- missing_tested(ex)
    expect_true(all(opt %in% nm), info = f)
    calls <- internal_calls(body(ex), f)
    expect_gte(length(calls), 1)
    expect_equal(length(calls), if (length(opt)) 2L else 1L, info = f)              # one call, or one per branch
    for (cl in calls) {
      args <- as.list(cl)[-1]
      an <- if (is.null(names(args))) rep("", length(args)) else names(args)
      got <- unname(ifelse(nzchar(an), an, vapply(args, deparse, "")))
      expect_identical(got, nm[nm %in% got], info = f)                              # in the order of the formals
      expect_true(all(setdiff(nm, got) %in% opt), info = f)                         # only a missing()-tested one left out
      named <- nzchar(an)
      expect_identical(unname(vapply(args[named], deparse, "")), an[named], info = f)   # name = name
    }
  }
})

test_that("each deprecated export warns once, calls its internal copy and passes the arguments as given", {
  withr::local_options(songbird.warn_deprecated = TRUE)
  for (f in DEPRECATED_1210) {
    # the internal copy is replaced by one that reports the arguments it received (unevaluated)
    rep_args <- function(...) names(as.list(match.call()))[-1]
    local_mocked_bindings(!!!stats::setNames(list(rep_args), paste0(".", f)))
    ex <- get(f, envir = ns)
    first <- names(formals(ex))[1]
    expect_warning(got <- do.call(f, stats::setNames(list(1), first), envir = ns), class = "deprecatedWarning")
    # every formal is passed on, except one tested with missing() and not given here
    expect_identical(got, setdiff(names(formals(ex)), c("...", missing_tested(ex))), info = f)
    if (length(missing_tested(ex))) {                                                # given: passed on as well
      given <- stats::setNames(list(1, 1), c(first, missing_tested(ex)[1]))
      got2 <- suppressWarnings(do.call(f, given, envir = ns))
      expect_identical(got2, setdiff(names(formals(ex)), "..."), info = f)
    }
    expect_equal(n_deprecated(do.call(f, stats::setNames(list(1), first), envir = ns)), 1L, info = f)
  }
  # the message names the function and the replacement
  expect_warning(get_peak(c(1, 2, 2, 3)), "'get_peak\\(\\)' is deprecated in Songbird 1.21.0; use copyCall\\(\\)")
  expect_warning(adjacency_qc(1), "use overlap_adjacency_qc\\(\\) instead")
})

test_that("a deprecated export gives the result of its internal copy; the option silences the warning", {
  withr::local_options(songbird.warn_deprecated = TRUE)
  cn <- c(rep(2, 600), rep(3, 200), rep(1, 100), rep(2, 100))
  means <- withr::with_seed(5, cn * 1.7 + stats::rnorm(length(cn), sd = 0.05))
  expect_warning(a <- fitMeans(means, TRUE, 30, 2.1), class = "deprecatedWarning")
  expect_identical(a, Songbird:::.fitMeans(means, TRUE, 30, 2.1))
  expect_warning(p <- get_peak(means), class = "deprecatedWarning")
  expect_identical(p, Songbird:::.get_peak(means))
  # the warning names the user's call and carries the fields of .Deprecated()
  w <- tryCatch(get_peak(means), warning = function(w) w)
  expect_identical(conditionCall(w)[[1]], as.name("get_peak"))
  expect_identical(c(w$old, w$new, w$package), c("get_peak", "copyCall()", "Songbird"))
  expect_warning(r <- ploidy_reachability(0.965, 0.17), class = "deprecatedWarning")
  expect_identical(r, Songbird:::.ploidy_reachability(0.965, 0.17))
  raw <- default_sce(run = FALSE)
  expect_warning(h <- suppressMessages(overlap_hmm(raw, g = 0.97, min_fragments = 1e4, min_fragments_pooled = 5e3,
                                                   n_cpu = 1)), class = "deprecatedWarning")
  expect_identical(h, suppressMessages(Songbird:::.overlap_hmm(raw, g = 0.97, min_fragments = 1e4,
                                                               min_fragments_pooled = 5e3, n_cpu = 1)))
  # missing arguments stay missing: process.cell without genome fails as before
  expect_error(suppressWarnings(process.cell(bedpe = "none.bedpe.gz")), "genome")
  # silenced
  withr::local_options(songbird.warn_deprecated = FALSE)
  expect_equal(n_deprecated(get_peak(means)), 0L)
})

test_that("no function of the package calls a deprecated export; the calling paths give no deprecation warning", {
  skip_if_not_installed("codetools")
  fns <- Filter(function(x) is.function(get(x, envir = ns)), ls(ns, all.names = TRUE))
  for (x in setdiff(fns, DEPRECATED_1210)) {
    used <- codetools::findGlobals(get(x, envir = ns), merge = TRUE)
    expect_identical(intersect(used, DEPRECATED_1210), character(0), info = x)
  }
  withr::local_options(songbird.warn_deprecated = TRUE)
  raw <- default_sce(run = FALSE)
  # the default pipeline: the block model, copyCall, overlap_qc, qc_overall
  b <- block_cells(); SummarizedExperiment::rowData(b)$overlap_use <- TRUE
  expect_equal(n_deprecated({
    b <- ploidy_correction(b, g = 0.97, min_fragments = 1e4, n_cpu = 1,
                           block_args = list(deep_fragments = 1e5, A = block_truth$A, phi_b = block_truth$phi))
    b <- copyCall(b, n_cpu = 1); qc_overall(overlap_qc(b))
  }), 0L)
  expect_equal(S4Vectors::metadata(b)$ploidy_method, "excess")                        # the block model ran
  # the older estimates through ploidy_correction and copyCall use the internal copies
  expect_equal(n_deprecated({
    o <- ploidy_correction(raw, g = 0.97, min_fragments = 1e4, min_fragments_pooled = 5e3, n_cpu = 1, method = "overlap")
    copyCall(o, n_cpu = 1); copyCall(o, n_cpu = 1, anchor = "peak")
  }), 0L)
  # overlap_qc with the adjacency assays runs the line check (internal adjacency_qc)
  ps <- profile_sce(c(rep(list(rep(2, 300)), 8), rep(list(rep(4, 300)), 4)))
  SummarizedExperiment::rowData(ps)$overlap_use <- TRUE
  expect_equal(n_deprecated(overlap_qc(ps)), 0L)
  expect_true("qc_adjacency" %in% names(SummarizedExperiment::colData(suppressWarnings(suppressMessages(overlap_qc(ps))))))
})
