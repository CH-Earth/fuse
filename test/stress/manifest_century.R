# Century-wide three-way stress test (WB3b.3a / pre-SUNDIALS).
# Standalone manifest: the existing two-basin manifest.R is unchanged.
fuse_dir    <- "~/models/fuse"
legacy_dir  <- "~/models/fuse-legacy"
century_dir <- "~/data/fuse/century"
modern_exe  <- file.path(fuse_dir, "bin/fuse.exe")
legacy_exe  <- file.path(legacy_dir, "bin/fuse.exe")

case_names <- readLines(file.path(script_dir, "century_basins.txt"))
n_parameter_sets <- 100L
seed <- 20261226L
n_workers <- 10L
timeout_seconds <- 180L
retry_failed <- FALSE

# One calendar year of initialization, then two evaluation years.
# All dates are inclusive; numerical diagnostics cover the entire run.
start_date <- "1987-01-01"
last_date  <- "1989-12-31"
eval_start <- "1988-01-01"
eval_last  <- "1989-12-31"

# Paired controls retained for compatibility; Century reporting requires
# --three-way. Use a fresh name for changed numerical methods or inputs.
experiment <- "paired_112x100_wb3b3a"
keep_trajectories <- 1L
three_way_experiment <- "threeway_112x100_wb3b3a"
three_way_keep_trajectories <- 1L  # default vector per basin; also retain fallback cases
retain_fallback_trajectories <- TRUE
report_mode <- "century"           # pooled tables/overview, not per-basin PDFs
summary_every_batches <- 10L       # result.rds still written for every completed triplet
