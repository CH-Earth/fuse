#!/usr/bin/env Rscript

# Read-only audit of a completed (pre-patch or patched) stress experiment.
# Recover native solver statistics for EVERY successful run from retained
# parameter NetCDFs. Recompute full available balances for retained paired
# daily trajectories only. Never replace old results.

script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
script_dir <- dirname(normalizePath(script))
source(file.path(script_dir, "stress_helpers.R"))
source(file.path(script_dir, "diagnostics.R"))

args <- commandArgs(trailingOnly=TRUE)
if(!length(args) || "--help" %in% args || length(args)>2L ||
   (length(args)==2L && args[2]!="--pre-wb1")) {
  cat("Usage: Rscript test/stress/audit_existing.R EXPERIMENT_DIRECTORY [--pre-wb1]\n")
  quit(status=if(identical(args,"--help")) 0L else 1L)
}
pre_wb1 <- length(args)==2L
require_that(requireNamespace("ncdf4", quietly = TRUE), "Install ncdf4")
folder <- normalizePath(args[1], mustWork = TRUE)
runs <- read.csv(file.path(folder, "runs.csv"), stringsAsFactors = FALSE)
pairs <- read.csv(file.path(folder, "pair.csv"), stringsAsFactors = FALSE)
key <- function(basin, id, implementation = "") paste(basin, id, implementation, sep = "/")
require_that(!anyDuplicated(key(runs$basin, runs$parameter_set, runs$implementation)) &&
               !anyDuplicated(key(pairs$basin, pairs$parameter_set)), "Duplicate results")
good <- subset(runs, status == "OK")
require_that(nrow(good) > 0, "No successful runs")
paired <- subset(pairs, status == "PAIRED" & time_identical & parameters_identical)
require_that(nrow(paired) > 0, "No verified pairs")

# Resolve paths relative to the experiment directory, even if it was moved.
member_directory <- function(recorded) {
  require_that(grepl("/pairs/", recorded, fixed = TRUE),
               paste("Invalid recorded member path:", recorded))
  path <- file.path(folder, "pairs", sub("^.*/pairs/", "", recorded))
  result <- normalizePath(path, mustWork = TRUE)
  require_that(startsWith(result, paste0(file.path(folder, "pairs"), "/")),
               "Member directory outside experiment")
  result
}

# The authoritative ensemble uses double variables containing exact float32 values.
nc <- ncdf4::nc_open(file.path(folder, "parameter_sets.nc"))
ensemble <- tryCatch(list(id = nc_read(nc, "par"), delay = nc_read(nc, "TIMEDELAY")),
                     finally = ncdf4::nc_close(nc))
require_that(!anyDuplicated(ensemble$id), "Duplicate ensemble index")

# Recover true simulation-wide numerical statistics (one record per member).
cat("Recovering native solver statistics for", nrow(good), "runs\n")
solver <- lapply(seq_len(nrow(good)), function(i) {
  row <- good[i, ]
  file <- one_file(member_directory(row$directory), "para_(pre_out|idx)[.]nc$")
  native <- read_native_solver(file)
  data.frame(basin = row$basin, parameter_set = row$parameter_set,
             implementation = row$implementation, as.list(native), parameter_file = file)
})
solver <- do.call(rbind, solver)

# Recompute diagnostics where the original runner preserved daily.rds.
balance <- routing <- list()
for (i in seq_len(nrow(paired))) {
  row <- paired[i, ]
  pair_folder <- file.path(folder, "pairs", row$basin, sprintf("p%04d", row$parameter_set))
  daily_file <- file.path(pair_folder, "daily.rds")
  if (!file.exists(daily_file)) next
  daily <- readRDS(daily_file)
  params <- readRDS(file.path(pair_folder, "parameters.rds"))
  delay <- ensemble$delay[match(row$parameter_set, ensemble$id)]
  require_that(length(delay) == 1 && is.finite(delay), "Parameter set missing from ensemble")
  # Old experiment daily.rds has no timing metadata. REQUIRE an explicit
  # flag for old files: never guess from the shape or values of the series.
  bands <- NULL
  for (implementation in c("modern","legacy")) {
    theta <- params[[implementation]]
    identical_values(theta[["TIMEDELAY"]],delay,"retained TIMEDELAY")
    x <- daily[[implementation]]
    if(is.null(x$state_timing)) {
      require_that(pre_wb1,"Retained trajectory has no timing metadata; use --pre-wb1 only for known old output")
      x$state_timing <- "start_of_interval"
    } else if(implementation=="modern") {
      require_that(!pre_wb1 && x$state_timing=="end_of_interval",
                   "Do not use --pre-wb1 on WB1/WB2 trajectories")
    }
    if(is.null(x$dt_days)) {
      require_that(all(diff(x$time)==1),"Expected historical daily time")
      x$dt_days <- rep(1,length(x$time))
    }
    if(is.null(x$qintf_1)) x$qintf_1 <- rep(0,length(x$time)) # fixed no-interflow anchor
    if(is.null(x$weights) || is.null(x$elevation)) {
      if(is.null(bands)) {
        file <- one_file(file.path(folder,"input",row$basin),"_elev_bands[.]nc$")
        nc <- ncdf4::nc_open(file)
        bands <- tryCatch(list(weights=nc_read(nc,"area_frac"),elevation=nc_read(nc,"mean_elev")),
                          finally=ncdf4::nc_close(nc))
      }
      x$weights <- bands$weights; x$elevation <- bands$elevation
    }
    b <- water_balance(x,theta,x$weights,x$elevation,implementation)
    balance[[length(balance)+1L]] <- data.frame(basin=row$basin,
      parameter_set=row$parameter_set,implementation=implementation,
      state_timing=x$state_timing,b$summary)
  }
  k <- routing_audit(daily$modern, daily$legacy, delay, row$basin, row$parameter_set)
  routing[[length(routing) + 1L]] <- k
  cat(row$basin, row$parameter_set, "routing", k$status, k$explanation, "\n")
}
require_that(length(routing) > 0, "No retained daily trajectories to audit")
balance <- do.call(rbind, balance)
routing <- do.call(rbind, routing)

# A new report directory; leave original runs.csv and all provenance unchanged.
out <- file.path(folder, paste0("diagnostic_audit_", format(Sys.time(), "%Y%m%d_%H%M%S")))
require_that(dir.create(out), paste("Cannot create new audit directory", out))
write.csv(solver, file.path(out, "native_solver.csv"), row.names = FALSE)
write.csv(balance, file.path(out, "water_balance_retained.csv"), row.names = FALSE)
write.csv(routing, file.path(out, "routing_retained.csv"), row.names = FALSE)
writeLines(c(paste("Source experiment:", folder),
             paste("Native solver statistics:", nrow(solver), "of", nrow(runs), "members"),
             paste("Retained trajectories:", nrow(routing), "of", nrow(paired), "verified pairs"),
             paste("Explicit pre-WB1 historical timing:",pre_wb1),
             "The non-retained trajectories cannot be re-audited without running FUSE again.",
             capture.output(sessionInfo())), file.path(out, "audit_provenance.txt"))
cat("Audited", nrow(routing), "of", nrow(paired), "verified pairs; all other daily trajectories were discarded.\n")
print(table(routing$status, routing$explanation))
cat("Reports:", out, "\n")
quit(status = as.integer(any(routing$status != "PASS")))
