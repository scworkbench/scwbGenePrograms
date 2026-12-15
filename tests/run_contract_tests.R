args <- commandArgs(trailingOnly = FALSE)
file_arg <- sub("^--file=", "", args[grepl("^--file=", args)])
root <- if (length(file_arg)) normalizePath(file.path(dirname(file_arg), ".."),
  mustWork = TRUE) else normalizePath(getwd(), mustWork = TRUE)
test_dir <- if (file.exists(file.path(root, "tests", "helper_geneprogram_fixture.R")))
  file.path(root, "tests") else root
# The clean replay contract uses the shared synthetic producer from Trajectory.
fixture <- Sys.getenv("SCWB_OUTPUT_PROVENANCE_FIXTURE", unset =
  file.path(root, "..", "scwbTrajectory", "tests", "fixtures", "output-provenance"))
if (!nzchar(system.file("scworkbench", "operation-pack.json",
    package = "scwbOutputProvenanceFixture"))) {
  if (!file.exists(file.path(fixture, "DESCRIPTION")))
    stop("Set SCWB_OUTPUT_PROVENANCE_FIXTURE to scwbTrajectory/tests/fixtures/output-provenance")
  lib <- tempfile("geneprogram-test-library-")
  dir.create(lib)
  stopifnot(system2(file.path(R.home("bin"), "R"), c("CMD", "INSTALL",
    shQuote(paste0("--library=", lib)), shQuote(fixture))) == 0L)
  .libPaths(c(lib, .libPaths()))
}
source(file.path(test_dir, "helper_geneprogram_fixture.R"), local = .GlobalEnv)
files <- sort(list.files(test_dir, pattern = "^test_.*\\.R$", full.names = TRUE))
for (file in files) source(file, local = .GlobalEnv)
tests <- sort(ls(.GlobalEnv, pattern = "^test_(geneprogram_|fixed_feature_mean)"))
passed <- failed <- skipped <- 0L
for (name in tests) {
  value <- tryCatch({ fn <- get(name, .GlobalEnv); if ("root" %in% names(formals(fn))) fn(tempfile("fixed-mean-contract-")) else fn() }, error = identity)
  if (inherits(value, "error")) {
    failed <- failed + 1L; cat("FAIL", name, conditionMessage(value), "\n")
  } else if (!is.null(attr(value, "skip"))) {
    skipped <- skipped + 1L; cat("SKIP", name, attr(value, "skip"), "\n")
  } else { passed <- passed + 1L; cat("PASS", name, "\n") }
}
cat(sprintf("RESULT discovered=%d executed=%d passed=%d skipped=%d failed=%d\n",
  length(tests), length(tests), passed, skipped, failed))
if (failed) quit(status = 1L)
