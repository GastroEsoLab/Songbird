# 1.21.0: the legacy exports warn when they are called (help("Songbird-deprecated")). Their own tests call them on
# purpose, so the warnings are off for the suite (reset when the suite ends); test-deprecated.R turns them on where it
# checks them. A setup file, not a helper: teardown_env() exists only once the setup files run.
withr::local_options(songbird.warn_deprecated = FALSE, .local_envir = testthat::teardown_env())
