#!/usr/bin/env Rscript

# The manifest defines the experiment. The runner stages each basin once,
# establishes compatible time windows, and executes independent paired trials.
# --pilot runs the first five sets from the SAME saved ensemble.

script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
script_dir <- dirname(normalizePath(script))
source(file.path(script_dir, "manifest_helpers.R"))
args <- commandArgs(trailingOnly = TRUE)
if ("--help" %in% args) {
  cat("Rscript test/stress/run.R [--manifest PATH] [--pilot] [--three-way | --four-way]\n",
      "Default manifest: test/stress/manifest.R\n",sep="")
  quit(status = 0)
}
cli <- parse_stress_cli(args,script_dir,c("--pilot","--three-way","--four-way"))
args <- cli$flags
source(cli$manifest)
stress_manifest_defaults()
source(file.path(script_dir, "stress_helpers.R"))
source(file.path(script_dir, "diagnostics.R"))
four_way <- "--four-way" %in% args
if(four_way && "--three-way" %in% args) stop("Select one comparison mode")
three_way <- four_way || "--three-way" %in% args
if(four_way) {
  require_that(report_mode=="century" && exists("four_way_experiment"),"Use manifest_four_way.R")
  three_way_experiment <- four_way_experiment
  three_way_keep_trajectories <- keep_trajectories
}
validate_stress_report_mode(report_mode,three_way)
require_that(is.numeric(summary_every_batches) && length(summary_every_batches)==1L &&
               is.finite(summary_every_batches) && summary_every_batches>=1 &&
               summary_every_batches==floor(summary_every_batches), "Invalid summary_every_batches")
require_that(is.logical(retain_fallback_trajectories) && length(retain_fallback_trajectories)==1L &&
               !is.na(retain_fallback_trajectories), "Invalid retain_fallback_trajectories")
if (three_way) {
  source(file.path(script_dir,"three_way_helpers.R"))
  if(four_way) {
    source(file.path(script_dir,"four_way_helpers.R"))
    three_members <- four_members
    three_comparisons <- four_pairs
    four_settings("cvodes",cvodes_tolerances)
  }
  experiment <- three_way_experiment
  require_that(is.numeric(three_way_keep_trajectories) && length(three_way_keep_trajectories)==1L &&
                 is.finite(three_way_keep_trajectories) && three_way_keep_trajectories>=0 &&
                 three_way_keep_trajectories==floor(three_way_keep_trajectories),
               "Invalid three_way_keep_trajectories")
  keep_trajectories <- if(report_mode=="century") three_way_keep_trajectories else
    max(5L,three_way_keep_trajectories)
  # These field lists are scoped to this R process, not the paired manifest.
  active_parameters <- three_parameters
  state_fields <- three_states
  flux_fields <- three_fluxes
  output_fields <- c("ppt","temp","pet","q_obs",state_fields,flux_fields,solver_fields,
                     "swe_z","swe_tot","snwacml_z","snwmelt_z")
}
implementations <- if(three_way) three_members else c("modern","legacy")
require_that(requireNamespace("ncdf4", quietly = TRUE), "Install the R package ncdf4")
Sys.setenv(OMP_NUM_THREADS = "1")

# ---- Resolve the manifest and establish reproducibility --------------------

fuse_dir <- normalizePath(fuse_dir, mustWork = TRUE)
legacy_dir <- normalizePath(legacy_dir, mustWork = TRUE)
century_dir <- normalizePath(century_dir, mustWork = TRUE)
if (is.null(modern_exe)) {
  candidates <- file.path(fuse_dir, c("bin/fuse.exe", "out/release/fuse.exe"))
  modern_exe <- candidates[file.access(candidates, 1) == 0][1]
}
require_that(length(modern_exe) == 1 && !is.na(modern_exe), "Set modern_exe to a built executable")
modern_exe <- normalizePath(modern_exe, mustWork = TRUE)
legacy_exe <- normalizePath(legacy_exe, mustWork = TRUE)
require_that(all(file.access(c(modern_exe, legacy_exe), 1) == 0), "Executable not runnable")
require_that(!identical(unname(tools::md5sum(modern_exe)), unname(tools::md5sum(legacy_exe))),
             "Modern and legacy executable bytes are identical")
require_that(length(case_names) > 0 && !anyDuplicated(case_names) &&
               all(grepl("^(CAN|USA)_[A-Z0-9]+$", case_names)), "Invalid case names")
require_that(n_parameter_sets >= 1 && n_parameter_sets == floor(n_parameter_sets), "Invalid set count")
require_that(n_workers >= 1 && n_workers == floor(n_workers), "Invalid workers")
require_that(timeout_seconds > 0 && keep_trajectories >= 0, "Invalid execution settings")
require_that(grepl("^[A-Za-z0-9_-]+$", experiment), "Use a simple experiment name")

template_root <- file.path(fuse_dir, "test/CAN_05BB001/lumped/settings")
modern_bounds <- parameter_bounds(file.path(template_root, "fuse_v2/fuse_zConstraints_snow.txt"))
legacy_bounds <- parameter_bounds(file.path(template_root, "fuse_v1/fuse_zConstraints_snow.txt"))
require_that(identical(modern_bounds, legacy_bounds), "Common parameter bounds/defaults differ")
ensemble <- make_ensemble(n_parameter_sets, seed, modern_bounds)
time <- daily_axis(start_date, last_date)
eval_time <- daily_axis(eval_start, eval_last)
require_that(all(eval_time %in% time), "Evaluation period must be within the simulation")

run_dir <- make_dir(file.path(century_dir, "stress", experiment))
parameter_file <- file.path(run_dir, "parameter_sets.nc")
config <- list(template_root = template_root, modern_exe = modern_exe, legacy_exe = legacy_exe,
               parameter_file = parameter_file, start_date = start_date, last_date = last_date,
               eval_start = eval_start, eval_last = eval_last, eval_time = eval_time,
               keep_trajectories = keep_trajectories, timeout_seconds = timeout_seconds,
               retain_fallback_trajectories = retain_fallback_trajectories)
if(four_way) {
  config$four_way <- TRUE
  config$cvodes_tolerances <- cvodes_tolerances
}
if(three_way) {
  config$decisions <- three_decisions
  config$inactive_legacy <- three_inactive
}
inputs <- setNames(lapply(case_names, function(b) prepared_files(century_dir, b)), case_names)
all_inputs <- unlist(inputs, use.names = FALSE)
require_that(all(file.exists(all_inputs)), paste("Missing prepared input files:",
                                                  paste(all_inputs[!file.exists(all_inputs)], collapse = " ")))
templates <- list.files(template_root, recursive = TRUE, full.names = TRUE, pattern = "[.](txt|toml)$")
git_info <- function(dir) {
  tryCatch(suppressWarnings(system2("git", c("-C", shQuote(dir), "rev-parse", "HEAD"),
                   stdout = TRUE, stderr = TRUE)), error = function(e) "unknown")
}
signature <- list(case_names = case_names, seed = seed, ensemble = ensemble, dates = c(start_date, last_date,
                  eval_start, eval_last), keep_trajectories = keep_trajectories,
                  report_mode = report_mode, retain_fallback_trajectories = retain_fallback_trajectories,
                  revisions = list(modern = git_info(fuse_dir), legacy = git_info(legacy_dir)),
                  hashes = tools::md5sum(c(modern_exe, legacy_exe, templates, all_inputs,
                                           file.path(script_dir, c("run.R", "manifest_helpers.R", "stress_helpers.R", "diagnostics.R")))))
if(three_way) {
  signature$implementations <- implementations
  signature$decisions <- config$decisions
  signature$hashes <- c(signature$hashes,tools::md5sum(file.path(script_dir,"three_way_helpers.R")))
}
if(four_way) {
  signature$cvodes_tolerances <- cvodes_tolerances
  signature$hashes <- c(signature$hashes,tools::md5sum(file.path(script_dir,"four_way_helpers.R")))
}
if(exists("qbsat_reference",inherits=FALSE)) {
  stopifnot(four_way,basename(run_dir)=="fourway_112x100_qbsat_direct_core")
  source(file.path(script_dir,"qbsat_direct.R"))
  config$direct <- setup_direct(qbsat_reference,signature,script_dir)
  signature$direct <- config$direct
  signature$hashes <- c(signature$hashes,tools::md5sum(file.path(script_dir,
    c("manifest_qbsat.R","qbsat_direct.R","qbsat.bin","direct.nc"))))
}
signature_file <- file.path(run_dir, "experiment.rds")
if (file.exists(signature_file)) {
  require_that(identical(readRDS(signature_file), signature),
               "Experiment changed. Use a new experiment name in the selected manifest.")
} else {
  require_that(length(list.files(run_dir)) == 0, "Output directory already contains an unfinished experiment setup")
  # Write sufficient digits to reconstruct the exact binary parameter values.
  csv <- ensemble
  csv[active_parameters] <- lapply(csv[active_parameters], function(x) sprintf("%.17g", x))
  write.table(csv, file.path(run_dir, "parameter_sets.csv"), sep = ",",
              row.names = FALSE, quote = FALSE)
  write.csv(modern_bounds, file.path(run_dir, "parameter_bounds.csv"), row.names = FALSE)
  write_parameter_file(ensemble, parameter_file)
  require_that(file.copy(cli$manifest, file.path(run_dir, "manifest.R")),
               "Cannot archive selected manifest")
  writeLines(case_names,file.path(run_dir,"basins.txt"))
  writeLines(c(paste("Source manifest:",cli$manifest),capture.output(sessionInfo()), "", capture.output(str(signature$revisions)),
               "", capture.output(print(signature$hashes))),
             file.path(run_dir, "provenance.txt"))
  saveRDS(signature, signature_file)
}
verify_parameter_file(ensemble, parameter_file)

cat("Manifest:",cli$manifest,"\nExperiment:", run_dir, "\n",
    length(case_names), "basins;", n_parameter_sets, "parameter sets;",
    length(implementations) * length(case_names) * n_parameter_sets, "simulations\n",
    length(time), "daily simulation records;", length(eval_time), "evaluation records\n",
    "Modern:", modern_exe, "\nLegacy:", legacy_exe, "\n")

theta_for <- function(id) {
  setNames(as.numeric(unlist(ensemble[id, active_parameters], use.names = FALSE)), active_parameters)
}
pair_dir <- function(basin, id) file.path(run_dir, if(four_way) "quartets" else if(three_way) "triplets" else "pairs", basin, sprintf("p%04d", id))
finish_group <- function(folder, members, basin, id) {
  if(three_way) finish_three_way(folder,members,basin,id,config) else
    finish_pair(folder,members$modern,members$legacy,basin,id,config)
}
group_ok <- function(report) {
  if(four_way) report$quartet$status=="QUARTET" else if(three_way) report$triplet$status=="TRIPLET" else report$pair$status=="PAIRED"
}
route_ok <- function(report) group_ok(report) && !is.null(report$routing) &&
  all(report$routing$status=="PASS") && (!three_way || nrow(report$routing)==length(implementations))
attempt_dir <- function(folder) make_dir(tempfile("attempt-", tmpdir = make_dir(folder)))

# ---- Per-basin preflight ---------------------------------------------------

staged <- alignments <- setNames(vector("list", length(case_names)), case_names)
for (basin in case_names) {
  staged[[basin]] <- stage_inputs(inputs[[basin]], file.path(run_dir, "input", basin), time)
  require_that(sum(is.finite(staged[[basin]]$forcing$q_obs[time %in% eval_time])) >= 2,
               paste("Insufficient observations:", basin))
  folder <- make_dir(pair_dir(basin, 1))
  alignment_file <- file.path(folder, "alignment.rds")
  result_file <- file.path(folder, "result.rds")
  if (file.exists(alignment_file) && file.exists(result_file)) {
    alignments[[basin]] <- readRDS(alignment_file)
  } else {
    attempt <- attempt_dir(folder)
    theta <- theta_for(1)
    probes <- setNames(lapply(implementations,function(k)
      align_control(attempt,k,basin,theta,staged[[basin]],config)),implementations)
    alignment <- lapply(probes,function(a) a[c("name","offset")])
    summary <- finish_group(folder,lapply(probes,function(a) a$result),basin,1L)
    require_that(group_ok(summary), "Preflight group failed")
    if(!route_ok(summary))
      warning("Preflight routing discrepancy (outputs retained): ",folder)
    saveRDS(alignment, alignment_file)
    alignments[[basin]] <- alignment
  }
}
alignment_table <- do.call(rbind, lapply(case_names, function(basin) {
  do.call(rbind, lapply(implementations, function(implementation) {
    a <- alignments[[basin]][[implementation]]
    dates <- offset_dates(config, a$offset)
    data.frame(basin = basin, implementation = implementation, convention = a$name,
               control_start = dates[1], control_end = dates[2],
               control_eval_start = dates[3], control_eval_end = dates[4],
               actual_first_day = start_date, actual_last_day = last_date,
               records = length(time), eval_records = length(eval_time))
  }))
}))
write.csv(alignment_table, file.path(run_dir, "time_alignment.csv"), row.names = FALSE)

# ---- Paired experiment and restart logic -----------------------------------

jobs <- expand.grid(parameter_set = seq_len(n_parameter_sets), basin = case_names,
                    stringsAsFactors = FALSE)
jobs <- jobs[order(jobs$parameter_set, jobs$basin), ]
job_key <- function(basin, id) paste(basin, id, sep = "/")

reports <- list()
for (i in seq_len(nrow(jobs))) {
  j <- jobs[i, ]
  path <- file.path(pair_dir(j$basin, j$parameter_set), "result.rds")
  if (file.exists(path)) reports[[job_key(j$basin, j$parameter_set)]] <- readRDS(path)
}

save_reports <- function(progress=FALSE) {
  for (name in c(if(four_way) c("quartet","comparisons") else if(three_way) c("triplet","comparisons") else "pair",
                 "runs", "variables", "routing", "water_balance")) {
    # The full experiment has over a million variable rows. Each group
    # already has an atomic checkpoint. Publish large tables at the end.
    if(four_way && progress && name!="quartet") next
    rows <- lapply(reports, function(x) x[[name]])
    x <- do.call(rbind, rows)
    target <- file.path(run_dir,paste0(name,".csv"))
    if (!is.null(x)) {
      temp <- tempfile(tmpdir=run_dir)
      write.csv(x,temp,row.names=FALSE)
      require_that(file.rename(temp,target),"Cannot publish CSV")
    } else if(four_way && file.exists(target)) unlink(target)
  }
}
save_reports(progress=four_way)
fatal_contract <- function(report) any(report$runs$status == "CONTRACT_FAILED")
if (any(vapply(reports, fatal_contract, logical(1))) && !retry_failed)
  stop("Earlier input/parameter/time contract failed. Inspect runs.csv before continuing.")

limit <- if ("--pilot" %in% args) min(5L, n_parameter_sets) else n_parameter_sets
jobs <- jobs[jobs$parameter_set <= limit, ]
pending <- vapply(seq_len(nrow(jobs)), function(i) {
  key <- job_key(jobs$basin[i], jobs$parameter_set[i])
  is.null(reports[[key]]) || (retry_failed && !route_ok(reports[[key]]))
}, logical(1))
jobs <- jobs[pending, ]

execute_pair <- function(i) {
  job <- jobs[i, ]
  basin <- job$basin
  id <- job$parameter_set
  folder <- make_dir(pair_dir(basin, id))
  attempt <- attempt_dir(folder)
  theta <- theta_for(id)
  a <- alignments[[basin]]
  members <- setNames(lapply(implementations,function(k)
    run_member(file.path(attempt,k),k,basin,id,theta,staged[[basin]],config,a[[k]]$offset)),implementations)
  finish_group(folder,members,basin,id)
}

# Process short batches with independent work directories; only the parent
# writes CSV summaries. A completed pair is published before its worker exits.
if (nrow(jobs)) {
  batches <- split(seq_len(nrow(jobs)), ceiling(seq_len(nrow(jobs)) / 32))
  for (b in seq_along(batches)) {
    batch <- batches[[b]]
    results <- if (n_workers > 1L && .Platform$OS.type != "windows")
      parallel::mclapply(batch, execute_pair, mc.cores = min(n_workers, length(batch)),
                        mc.preschedule = FALSE) else lapply(batch, execute_pair)
    fatal <- FALSE
    for (k in seq_along(results)) {
      j <- jobs[batch[k], ]
      r <- results[[k]]
      if (inherits(r, "try-error") || is.null(r)) {
        cat("Worker failed:", j$basin, j$parameter_set, "\n")
        fatal <- TRUE
        next
      }
      reports[[job_key(j$basin, j$parameter_set)]] <- r
      cat(j$basin, sprintf("%04d", j$parameter_set),
          if(four_way) r$quartet$status else if(three_way) r$triplet$status else r$pair$status,
          paste(r$runs$implementation,r$runs$status,sep="=",collapse=" "),
          "routing", if(route_ok(r)) "PASS" else "FAIL/INCOMPLETE", "\n")
      fatal <- fatal || fatal_contract(r)
    }
    # Every result.rds is durable even if CSV publication is less frequent.
    if (fatal || b %% summary_every_batches==0L || (!four_way && b==length(batches)))
      save_reports(progress=!fatal)
    if (fatal) stop("Worker or input/parameter/time contract failure. Inspect runs.csv and logs.")
  }
}
if(four_way) save_reports()
selected <- Filter(function(x) (if(four_way) x$quartet$parameter_set else if(three_way) x$triplet$parameter_set else x$pair$parameter_set) <= limit, reports)
paired <- sum(vapply(selected,group_ok,logical(1)))
label <- if(four_way) "quartets" else if(three_way) "triplets" else "pairs"
cat(sprintf("%d/%d %s verified. Results: %s\n", paired, length(case_names) * limit, label, run_dir))
routing_passed <- sum(vapply(selected,route_ok,logical(1)))
cat(sprintf("%d/%d %s passed independent routing audits.\n", routing_passed, paired,label))
quit(status = as.integer(paired != length(case_names) * limit || routing_passed != paired))
