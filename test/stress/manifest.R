# Century paired legacy/modern stress experiment.
# Paths and experiment settings are edited here.

fuse_dir    <- "~/models/fuse"
legacy_dir  <- "~/models/fuse-legacy"
century_dir <- "~/data/fuse/century"

# Use NULL to discover out/release/fuse.exe, then bin/fuse.exe.
modern_exe <- file.path(fuse_dir, "bin/fuse.exe")
legacy_exe <- "~/models/fuse-legacy/bin/fuse.exe"

experiment <- "paired_2x1000_wb4"
case_names <- c("CAN_05BB001", "USA_02069700")
# For all 112, replace the preceding line with:
# case_names <- readLines(file.path(script_dir, "century_basins.txt"))
n_parameter_sets <- 1000L
seed <- 20261226L
n_workers <- 10L               # independent pairs run concurrently on Mac/Linux
timeout_seconds <- 180L        # per executable invocation
keep_trajectories <- 3L        # keep daily vectors for first three successful pairs per basin
retry_failed <- FALSE          # TRUE retries numerical failures; old attempts are preserved

# Explicit calendar days, both ends inclusive.
# The preflight determines the file-manager date conventions for each binary.
# The actual time arrays must match these dates exactly.
start_date <- "1987-01-01"
last_date  <- "2009-12-31"
eval_start <- "1988-12-31"
eval_last  <- "1999-01-31"

# Use the anchor structure and numerical controls from the regression fixture.
# This first benchmark uses original physics, fixed one-day implicit Euler.
# Run the supported common two-store architecture with --three-way.
# Keep its results separate from the paired anchor experiment.
three_way_experiment <- "threeway_2x1000_wb3b2b_diag"
three_way_keep_trajectories <- 5L # at least the entire pilot, per basin
