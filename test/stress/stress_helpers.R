# Functions for run.R. All time and parameter checks are hard gates.

require_that <- function(ok, message, kind = "CONTRACT_FAILED") {
  if (!isTRUE(ok)) {
    condition <- simpleError(message)
    class(condition) <- c(kind, class(condition))
    stop(condition)
  }
}

make_dir <- function(p) {
  dir.create(p, recursive = TRUE, showWarnings = FALSE)
  normalizePath(p, mustWork = TRUE)
}

one_file <- function(folder, pattern) {
  files <- list.files(folder, pattern, full.names = TRUE)
  require_that(length(files) == 1L, paste("Expected one", pattern, "in", folder))
  files
}

read_lines <- function(p) readLines(p, warn = FALSE)
nc_read <- function(nc, v) as.numeric(ncdf4::ncvar_get(nc, v))
# Only observation data may contain missing values. NetCDF fill values are
# decoded as NA by ncdf4, while IEEE NaNs may be returned as NaN. Normalize
# both before exact comparison; do not round or replace any valid runoff.
nc_read_observations <- function(nc, v) {
  q <- nc_read(nc, v)
  require_that(all(is.na(q) | is.finite(q)), paste("Invalid observations:", v))
  q[is.na(q)] <- NA_real_
  q
}
is_nc_var <- function(nc, v) v %in% c(names(nc$var), names(nc$dim))
identical_values <- function(x, y, label) {
  require_that(identical(as.numeric(x), as.numeric(y)), paste("Mismatch:", label))
}

# ---- Shared parameter ensemble ---------------------------------------------

# Order used by assign_par.f90 for the anchor structure and RFERR_MLT.
active_parameters <- c("RFERR_MLT", "MBASE", "MFMAX", "MFMIN", "PXTEMP", "OPG",
                       "LAPSE", "FRACTEN", "MAXWATR_1", "PERCFRAC", "FPRIMQB",
                       "MAXWATR_2", "QBRATE_2A", "QBRATE_2B", "PERCRTE", "PERCEXP",
                       "AXV_BEXP", "TIMEDELAY")

parameter_line <- function(lines, name) {
  ix <- which(grepl("^[TF] [01]", lines) &
                grepl(paste0(" ", name, " "), lines, fixed = TRUE))
  require_that(length(ix) == 1, paste("Missing or duplicate parameter:", name))
  ix
}

parameter_bounds <- function(file) {
  lines <- read_lines(file)
  data <- t(vapply(active_parameters, function(name) {
    line <- lines[parameter_line(lines, name)]
    as.numeric(c(substr(line, 5, 13), substr(line, 15, 23), substr(line, 25, 33)))
  }, numeric(3)))
  data.frame(parameter = active_parameters, default = data[, 1],
             lower = data[, 2], upper = data[, 3], row.names = NULL)
}

make_ensemble <- function(n, seed, bounds) {
  stopifnot(n >= 1, all(is.finite(as.matrix(bounds[, -1]))),
            all(bounds$lower <= bounds$default & bounds$default <= bounds$upper))
  set.seed(seed, kind = "Mersenne-Twister", sample.kind = "Rejection")
  values <- matrix(rep(bounds$default, each = n), nrow = n,
                   dimnames = list(NULL, bounds$parameter))
  if (n > 1) {
    # Independent uniform draws in the original physical parameter bounds.
    # Reject combinations for which the maximum melt factor is below the minimum.
    for (i in 2:n) {
      repeat {
        draw <- as_float(runif(nrow(bounds), bounds$lower, bounds$upper))
        names(draw) <- bounds$parameter
        draw["RFERR_MLT"] <- 1             # no rainfall perturbation
        if (draw["MFMIN"] <= draw["MFMAX"] &&
            all(draw >= as_float(bounds$lower) & draw <= as_float(bounds$upper))) break
      }
      values[i, ] <- draw
    }
  }
  # Both drivers read doubles, but parameter output may use NetCDF float.
  # Use exactly representable binary32 inputs for strict equality in both.
  values[] <- as_float(values)
  stopifnot(all(values[, "MFMIN"] <= values[, "MFMAX"]),
            !anyDuplicated(as.data.frame(values)))
  data.frame(parameter_set = seq_len(n), values, check.names = FALSE)
}

# One shared NetCDF ensemble. Each named variable has the dimension "par".
# The indexed driver reads each named parameter with NF_GET_VAR1_DOUBLE.
write_parameter_file <- function(ensemble, file) {
  dim <- ncdf4::ncdim_def("par", "1", ensemble$parameter_set)
  defs <- lapply(active_parameters, function(name)
    ncdf4::ncvar_def(name, "", list(dim), prec = "double", missval = -9999))
  nc <- ncdf4::nc_create(file, defs)
  tryCatch({
    for (name in active_parameters) ncdf4::ncvar_put(nc, name, ensemble[[name]])
  }, finally = ncdf4::nc_close(nc))
}

verify_parameter_file <- function(ensemble, file) {
  nc <- ncdf4::nc_open(file)
  on.exit(ncdf4::nc_close(nc))
  identical_values(nc_read(nc, "par"), ensemble$parameter_set, "parameter indices")
  for (name in active_parameters)
    identical_values(nc_read(nc, name), ensemble[[name]], paste("ensemble", name))
}

as_float <- function(x) {
  readBin(writeBin(as.double(x), raw(), size = 4), "numeric",
          n = length(x), size = 4)
}

verify_parameters <- function(file, theta) {
  nc <- ncdf4::nc_open(file)
  on.exit(ncdf4::nc_close(nc))
  result <- setNames(numeric(length(theta)), names(theta))
  for (name in names(theta)) {
    require_that(name %in% names(nc$var), paste("Parameter absent from output:", name))
    actual <- nc_read(nc, name)
    prec <- nc$var[[name]]$prec
    require_that(prec %in% c("float", "double"), paste("Unexpected parameter type:", name))
    identical_values(actual, theta[[name]], paste("effective parameter", name))
    result[name] <- actual
  }
  result
}

# ---- Staging and time axes -------------------------------------------------

daily_axis <- function(first, last) {
  as.numeric(seq(as.Date(first), as.Date(last), by = "day") - as.Date("1950-01-01")) + 0.5
}

read_time <- function(nc) {
  units <- ncdf4::ncatt_get(nc, "time", "units")$value
  require_that(is.character(units) && startsWith(units, "days since 1950-01-01"),
               paste("Unexpected time units:", units))
  nc_read(nc, "time")
}

verify_bounds <- function(nc, time, required = TRUE) {
  if (!is_nc_var(nc, "time_bnds")) {
    require_that(!required, "Missing time bounds")
    return(invisible(NULL))
  }
  bounds <- ncdf4::ncvar_get(nc, "time_bnds", collapse_degen = FALSE)
  dims <- vapply(nc$var$time_bnds$dim, function(d) d$name, character(1))
  if (dims[1] == "time") bounds <- t(bounds)
  identical_values(bounds, rbind(time - 0.5, time + 0.5), "daily time bounds")
}

prepared_files <- function(century_dir, basin) {
  folder <- file.path(century_dir, "domain", basin, "lumped/input")
  setNames(file.path(folder, paste0(basin, c("_daymet_qobs_merged.nc",
                                             "_daymet_qobs_merged_legacy.nc",
                                             "_elev_bands.nc"))),
           c("modern", "legacy", "bands"))
}

read_forcing <- function(file) {
  nc <- ncdf4::nc_open(file)
  on.exit(ncdf4::nc_close(nc))
  time <- read_time(nc)
  require_that(length(time) > 0 && all(diff(time) == 1) &&
                 all(time %% 1 == 0.5), "Invalid daily forcing time")
  verify_bounds(nc, time)
  list(time = time, ppt = nc_read(nc, "prcp"), temp = nc_read(nc, "temp"),
       pet = nc_read(nc, "pet_oudin"), q_obs = nc_read_observations(nc, "runoff_obs"))
}

stage_inputs <- function(files, folder, target_time) {
  # Store both inputs only once per catchment. An additional grid_q variable
  # is required by the historical reader (as in test/regression/io.R).
  input <- make_dir(folder)
  staged <- setNames(file.path(input, basename(files)), names(files))
  for (name in names(files)) {
    if (!file.exists(staged[name])) {
      require_that(file.copy(files[name], staged[name]), "Cannot stage input file")
    }
  }
  for (name in c("modern", "bands")) {
    require_that(identical(unname(tools::md5sum(files[name])),
                           unname(tools::md5sum(staged[name]))),
                 paste("Staged file checksum differs:", name))
  }
  modern <- read_forcing(staged["modern"])
  legacy <- read_forcing(staged["legacy"])
  for (name in names(modern)) identical_values(modern[[name]], legacy[[name]], paste("input", name))
  ix <- match(target_time, modern$time)
  require_that(!anyNA(ix) && all(diff(ix) == 1), "Requested dates absent from forcing")
  nc <- ncdf4::nc_open(staged["legacy"], write = TRUE)
  tryCatch({
    if (!"grid_q" %in% names(nc$var)) {
      grid <- ncdf4::ncvar_def("grid_q", "mm/day",
                               unname(nc$dim[c("longitude", "latitude", "time")]),
                               missval = -9999, prec = "float")
      nc <- ncdf4::ncvar_add(nc, grid)
      ncdf4::ncvar_put(nc, "grid_q", ifelse(is.na(legacy$q_obs), -9999, legacy$q_obs))
    }
  }, finally = ncdf4::nc_close(nc))
  nc <- ncdf4::nc_open(staged["legacy"])
  tryCatch(identical_values(nc_read_observations(nc, "grid_q"), legacy$q_obs, "legacy grid observations"),
           finally = ncdf4::nc_close(nc))
  nc <- ncdf4::nc_open(staged["bands"])
  bands <- tryCatch(list(weights=nc_read(nc,"area_frac"),elevation=nc_read(nc,"mean_elev")),
                    finally=ncdf4::nc_close(nc))
  require_that(all(is.finite(bands$weights) & bands$weights >= 0) &&
                 abs(sum(bands$weights)-1)<1e-6 &&
                 length(bands$weights)==length(bands$elevation) &&
                 all(is.finite(bands$elevation)), "Invalid elevation bands")
  list(directory=input,forcing=lapply(modern,function(x) x[ix]),
       weights=bands$weights,elevation=bands$elevation)
}

# ---- Control files ---------------------------------------------------------

# Fixed anchor decisions. Check the template is still the expected structure.
anchor <- c("multiplc_e", "tension1_1", "tens2pll_2", "arno_x_vic",
            "perc_f2sat", "sequential", "intflwnone", "rout_gamma",
            "temp_index", "no_intrcep")

state_fields <- c("watr_1", "watr_2", "tens_1", "free_1", "tens_2", "free_2a", "free_2b")
flux_fields <- c("eff_ppt", "satarea", "evap_1", "evap_2", "qsurf", "qintf_1", "qperc_12",
                 "qbase_2", "qbase_2a", "qbase_2b", "oflow_1", "oflow_2",
                 "q_instnt", "q_routed")
solver_fields <- c("num_funcs", "numjacobian", "sub_accept", "sub_reject",
                   "sub_noconv", "max_iterns")
output_fields <- c("ppt", "temp", "pet", "q_obs", state_fields, flux_fields,
                   solver_fields, "swe_z", "swe_tot", "snwacml_z", "snwmelt_z")

offset_dates <- function(config, offset) {
  dates <- as.Date(c(config$start_date, config$last_date,
                    config$eval_start, config$eval_last))
  as.character(dates + rep(offset, 2))
}

set_key <- function(lines, key, value) {
  ix <- grep(paste0("^", key, "[[:space:]]*="), lines)
  require_that(length(ix) == 1L, paste("Missing or duplicate TOML key", key))
  lines[ix] <- paste0(key, ' = "', value, '"')
  lines
}

# Labels distinguish the two physics paths of the same modern binary.
output_convention <- function(implementation) {
  require_that(implementation %in% c("modern","legacy","differentiable","cvodes"), "Unknown implementation")
  if (implementation == "legacy") "legacy" else "modern"
}
selected_physics <- function(implementation) {
  if (implementation %in% c("differentiable","cvodes")) "differentiable" else "original"
}
verify_physics <- function(file, mode) {
  nc <- ncdf4::nc_open(file)
  on.exit(ncdf4::nc_close(nc))
  attr <- ncdf4::ncatt_get(nc, 0, "physics_mode")
  require_that(attr$hasatt && identical(attr$value, mode), paste("Wrong NetCDF physics mode:", file))
}

write_controls <- function(work, implementation, basin, theta, input, config, offset) {
  modern <- output_convention(implementation) == "modern"
  template <- file.path(config$template_root, if (modern) "fuse_v2" else "fuse_v1")
  # Both indexed/predefined runs use a parameter file. Constraints are static.
  require_that(file.copy(file.path(template, "fuse_zConstraints_snow.txt"),
                         file.path(work, "fuse_zConstraints_snow.txt")),
               "Cannot copy constraints")

  # Same model structure and solver method in both implementations.
  decisions <- read_lines(file.path(config$template_root, "fuse_v2", "fuse_zDecisions_2.txt"))
  # Keep the historical gamma comparison independent of the v2 example.
  decisions[9] <- sub("^rout_lognm Q_TDH", "rout_gamma Q_TDH", decisions[9])
  require_that(identical(substr(decisions[2:11], 1, 10), anchor), "Anchor decisions changed")
  require_that(substr(decisions[12], 1, 16) == "topmodel_q QBSAT", "Expected QBSAT after INTRC")
  if (!is.null(config$decisions)) {
    require_that(length(config$decisions) == 11L && all(nchar(config$decisions) == 10L),
                 "Invalid common model decisions")
    decisions[2:12] <- paste0(config$decisions, substring(decisions[2:12], 11))
  }
  if (modern && !is.null(config$direct))
    substr(decisions[12], 1, 10) <- "direct_qbs"
  if (!modern) decisions <- decisions[-c(11L,12L)]  # legacy lacks INTRC and QBSAT
  writeLines(decisions, file.path(work, "fuse_zDecisions_2.txt"))
  numerics <- read_lines(file.path(config$template_root, "fuse_v2", "fuse_zNumerix.txt"))
  for (k in seq_along(c(1L, 2L, 18L))) {
    i <- c(1L, 2L, 18L)[k]
    numerics[i] <- paste(c(2, 0, 1440)[k], sub("^[^!]*", "", numerics[i]))
  }
  writeLines(numerics, file.path(work, "fuse_zNumerix.txt"))

  dates <- offset_dates(config, offset)
  if (modern) {
    lines <- read_lines(one_file(template, "control.*[.]toml$"))
    keys <- c("settings_dir", "input_dir", "output_dir", "date_start_sim",
              "date_end_sim", "date_start_eval", "date_end_eval", "numtim_sub_str")
    values <- c("./", paste0(input, "/"), "./", dates, "-9999")
    for (i in seq_along(keys)) lines <- set_key(lines, keys[i], values[i])
    lines <- set_key(lines, "physics_mode", selected_physics(implementation))
    if (implementation %in% c("differentiable","cvodes"))
      lines <- lines[!grepl("^numerics_file[[:space:]]*=", lines)]
    i <- grep("^variables[[:space:]]*=", lines)
    require_that(length(i) == 1L, "Cannot locate output variables")
    j <- min(which(trimws(lines) == "]" & seq_along(lines) > i))
    require_that(is.finite(j), "Cannot locate output list end")
    lines <- c(lines[seq_len(i)],
               paste0('  "', output_fields, '"', c(rep(",", length(output_fields) - 1), "")),
               lines[j:length(lines)])
    if(isTRUE(config$four_way))
      lines <- c(lines,four_settings(implementation,config$cvodes_tolerances))
    control <- "control.toml"
  } else {
    info <- read_lines(file.path(template, "input_info.txt"))
    info <- sub("   pr ", "   prcp ", info, fixed = TRUE)
    info <- sub("   pet ", "   pet_oudin ", info, fixed = TRUE)
    info <- sub("   q_obs ", "   grid_q ", info, fixed = TRUE)
    require_that(any(grepl("grid_q", info, fixed = TRUE)), "Legacy observation mapping missing")
    writeLines(info, file.path(work, "input_info.txt"))
    lines <- read_lines(one_file(template, "control.*[.]txt$"))
    lines[3:5] <- paste0("'", c("./", paste0(input, "/"), "./"), "'")
    lines <- sub("_input.nc", "_daymet_qobs_merged_legacy.nc", lines, fixed = TRUE)
    # Replace the four quoted date values by their documented field comments.
    for (i in seq_along(dates)) {
      label <- c("date_start_sim", "date_end_sim", "date_start_eval", "date_end_eval")[i]
      k <- grep(paste0("!.*", label), lines)
      require_that(length(k) == 1, paste("Cannot locate legacy date field", label))
      lines[k] <- sub("'[^']*'", paste0("'", dates[i], "'"), lines[k])
    }
    control <- "control.txt"
  }
  writeLines(lines, file.path(work, control))
  control
}

# ---- Native executions and contract checks ---------------------------------

read_output <- function(file, implementation, expected, weights, elevation,
                        inactive_legacy = "qintf_1") {
  nc <- ncdf4::nc_open(file)
  on.exit(ncdf4::nc_close(nc))
  time <- read_time(nc)
  require_that(identical(time, expected$time),
               sprintf("Output time mismatch: got %d records (%s to %s); expected %d (%s to %s)",
                       length(time), head(time, 1), tail(time, 1), length(expected$time),
                       head(expected$time, 1), tail(expected$time, 1)))
  verify_bounds(nc, time, required = implementation == "modern")
  result <- list(time=time,dt_days=rep(1,length(time)),weights=weights,elevation=elevation)
  # Solver fields in time-series outputs broadcast scalars; use native summaries instead.
  for (name in c("ppt", "temp", "pet", "q_obs", state_fields, flux_fields)) {
    var <- if (name == "q_obs" && !is_nc_var(nc, name)) "obsq" else name
    # Only fluxes known to be structurally zero may be absent in legacy.
    # Missing active fluxes and partially missing series remain contract errors.
    if (implementation=="legacy" && name %in% inactive_legacy && !is_nc_var(nc,var)) {
      result[[name]] <- rep(0,length(time))
      next
    }
    require_that(is_nc_var(nc, var), paste("Missing output", name))
    result[[name]] <- if (name == "q_obs") nc_read_observations(nc, var) else nc_read(nc, var)
    if(implementation=="legacy" && name %in% inactive_legacy && all(is.na(result[[name]])))
      result[[name]] <- rep(0,length(time))
    require_that(length(result[[name]]) == length(time), paste("Wrong output length", name))
  }
  # Direct basin SWE is authoritative; WB1 also exports the aligned
  # elevation-band state and both fluxes. The old executable has basin SWE only.
  require_that(is_nc_var(nc,"swe_tot"),"Missing direct SWE output")
  result$swe_tot <- nc_read(nc,"swe_tot")
  require_that(length(result$swe_tot)==length(time),"Wrong total SWE length")
  state_names <- c(state_fields,"swe_tot")
  if(implementation=="modern") {
    state_names <- c(state_names,"swe_z")
    for(name in c("swe_z","snwacml_z","snwmelt_z"))
      result[[name]] <- wb_bands(nc,name,length(weights),length(time))
    for(name in c("ppt",setdiff(flux_fields,"satarea"),"snwacml_z","snwmelt_z")) {
      a <- ncdf4::ncatt_get(nc,name,"time_sampling")
      require_that(a$hasatt && identical(a$value,"interval_rate"),
                   paste("Missing WB1 interval rate metadata:",name))
    }
  }
  result$state_timing <- wb_timing(nc,implementation,state_names)
  for (name in names(expected)) identical_values(result[[name]], expected[[name]], paste("actual output", name))

  for (name in c(state_fields, flux_fields, "swe_tot")) {
    x <- result[[name]]
    require_that(all(is.finite(x) & x >= -1e-6 & x < 1e30),
                 paste("Invalid trajectory:", name), "INVALID_TRAJECTORY")
  }
  require_that(all(result$satarea <= 1 + 1e-6), "Saturated area exceeds one", "INVALID_TRAJECTORY")
  result
}

read_log_count <- function(log, label) {
  line <- grep(label, log, fixed = TRUE, value = TRUE)
  if (!length(line)) return(NA_integer_)
  as.integer(trimws(sub(".*=", "", tail(line, 1))))
}

run_member <- function(work, implementation, basin, id, theta, staged, config, offset) {
  make_dir(work)
  old <- setwd(work)
  on.exit(setwd(old))
  elapsed <- NA_real_
  tryCatch({
    direct <- !is.null(config$direct) && implementation!="legacy"
    if(direct) {
      config$parameter_file <- config$direct$file
      theta <- direct_vector(theta,config$direct$rates[[id]])
      active_parameters <- names(theta)
    }
    ctl <- write_controls(work, implementation, basin, theta, staged$directory, config, offset)
    modern <- output_convention(implementation) == "modern"
    exe <- if (modern) config$modern_exe else config$legacy_exe
    if (!modern) {
      # Legacy run_pre reads row 1 from each file in its filename list.
      one_set <- data.frame(parameter_set = 1L, as.list(theta), check.names = FALSE)
      write_parameter_file(one_set, "parameters_in.nc")
      verify_parameter_file(one_set, "parameters_in.nc")
      writeLines("parameters_in.nc", "parameter_list.txt")
    }
    args <- if (modern) c("-d", basin, "-c", ctl, "-m", "idx",
                            "--sets", config$parameter_file, "--index", as.character(id)) else
      c(ctl, basin, "run_pre", "parameter_list.txt")
    writeLines(paste(shQuote(c(exe, args)), collapse = " "), "command.txt")
    start <- proc.time()[["elapsed"]]
    status <- system2(exe, shQuote(args), stdout = "run.log", stderr = "run.log",
                      timeout = config$timeout_seconds)
    elapsed <- proc.time()[["elapsed"]] - start
    log <- read_lines("run.log")
    require_that(status == 0 && any(trimws(log) == "Done"),
                 paste("Incomplete executable run; exit", status), "RUN_FAILED")
    if (modern) require_that(any(trimws(log) == paste("Physics mode =", selected_physics(implementation))),
                             paste("Expected", selected_physics(implementation), "physics"))

    # Check the actual written binary parameters at their storage precision.
    parameter_output <- one_file(".", "para_(pre_out|idx)[.]nc$")
    params <- if(direct) check_direct_output(parameter_output,theta,log) else
      verify_parameters(parameter_output, theta)
    solver <- read_native_solver(parameter_output,implementation=="cvodes")
    # Modern also prints the full working-precision vector on initialization.
    marker <- grep("Parameter set added to data structure:", log, fixed = TRUE)
    if (modern && length(marker)) {
      line <- log[marker[1] + 1L]
      printed <- suppressWarnings(as.numeric(strsplit(trimws(line), "[[:space:]]+")[[1]]))
      if (length(printed) == length(theta) && all(is.finite(printed))) {
        require_that(all(abs(printed - theta) <= 1e-13 * pmax(1, abs(theta))),
                     "Printed full-precision parameter vector differs")
      }
    }
    if (!modern) {
      matches <- grep("PARAM VALUES:", log, fixed = TRUE, value = TRUE)
      require_that(length(matches) == length(theta), "Missing legacy input parameter echo")
      labels <- trimws(sub(".*PARAM VALUES:[[:space:]]*", "", sub("->.*", "", matches)))
      numbers <- suppressWarnings(as.numeric(trimws(sub(".*->", "", matches))))
      require_that(setequal(labels, names(theta)), "Legacy parameter names differ")
      require_that(all(abs(numbers[match(names(theta), labels)] - theta) <=
                         1e-13 * pmax(1, abs(theta))), "Legacy printed parameters differ")
    }
    series_output <- one_file(".", "runs_(pre|idx)[.]nc$")
    if (modern && !is.null(config$decisions)) {
      # Three-way mode requires independent mode provenance in both files.
      verify_physics(parameter_output, selected_physics(implementation))
      verify_physics(series_output, selected_physics(implementation))
      if(isTRUE(config$four_way)) for(f in c(parameter_output,series_output))
        verify_backend(f,implementation,config$cvodes_tolerances)
    }
    inactive <- if (is.null(config$inactive_legacy)) "qintf_1" else config$inactive_legacy
    daily <- read_output(series_output, output_convention(implementation),
                         staged$forcing, staged$weights, staged$elevation, inactive)
    if(implementation=="cvodes")
      daily$adaptive <- read_adaptive_work(series_output,solver,length(daily$time))
    if (!is.null(config$decisions) && !modern) {
      # The pinned legacy and modern source initialize soil at 25% of
      # reference storage and snow at zero. Only legacy exports t=0.
      expected_initial <- .25 * theta[c("MAXWATR_1","MAXWATR_2")]
      initial <- c(daily$watr_1[1], daily$watr_2[1])
      require_that(all(abs(initial-expected_initial) <= 2e-7*pmax(1,abs(expected_initial))) &&
                     abs(daily$swe_tot[1]) <= 1e-7, "Unexpected legacy initial storage")
    }
    eval <- daily$time %in% config$eval_time
    count <- read_log_count(log, "Number of time steps in evaluation period (EP)")
    valid_count <- read_log_count(log, "Number of time steps with observed streamflow in EP")
    if (!is.na(count)) require_that(count == sum(eval), "Native evaluation count differs")
    if (!is.na(valid_count)) require_that(valid_count == sum(eval & !is.na(daily$q_obs)),
                                         "Native observed count differs")
    list(status = "OK", message = "", elapsed = elapsed, parameters = params,
         solver = solver, daily = daily, native_eval_count = count, native_obs_count = valid_count,
         directory = work)
  }, error = function(e) {
    kind <- intersect(class(e), c("CONTRACT_FAILED", "INVALID_TRAJECTORY", "RUN_FAILED"))
    list(status = if (length(kind)) kind[1] else "ERROR", message = conditionMessage(e),
         elapsed = elapsed, directory = work)
  })
}

# Preflight date conventions. No output is trimmed or shifted to force agreement.
align_control <- function(folder, implementation, basin, theta, staged, config) {
  candidates <- list(inclusive = c(0, 0), half_open = c(0, 1), historical_midpoint = c(1, 1))
  order <- if (output_convention(implementation) == "modern") c(1, 2, 3) else c(3, 2, 1)
  for (name in names(candidates)[order]) {
    offset <- candidates[[name]]
    work <- file.path(folder, implementation, name)
    result <- run_member(work, implementation, basin, 1L, theta, staged, config, offset)
    cat("Preflight", basin, implementation, name, result$status, result$message, "\n")
    if (result$status == "OK") return(list(name = name, offset = offset, result = result))
  }
  stop("No valid date convention for ", basin, " / ", implementation,
       ". Inspect ", folder, call. = FALSE)
}

# ---- Paired diagnostics ----------------------------------------------------

scores <- function(q, obs, mask) {
  keep <- mask & is.finite(q) & is.finite(obs)
  q <- q[keep]; obs <- obs[keep]
  if (length(q) < 2 || mean(obs) == 0 || sd(obs) == 0) return(c(KGE=NA, NSE=NA, bias=NA))
  r <- if (sd(q) > 0) cor(q, obs) else NA_real_
  alpha <- sd(q) / sd(obs)
  beta <- mean(q) / mean(obs)
  c(KGE = 1 - sqrt((r - 1)^2 + (alpha - 1)^2 + (beta - 1)^2),
    NSE = 1 - sum((q - obs)^2) / sum((obs - mean(obs))^2), bias = beta - 1)
}

summarize_member <- function(result, basin, id, implementation, config, balance) {
  row <- data.frame(basin = basin, parameter_set = id, implementation = implementation,
                    status = result$status, message = result$message, elapsed_s = result$elapsed,
                    native_eval_count = NA_integer_, native_obs_count = NA_integer_,
                    KGE = NA_real_, NSE = NA_real_, bias = NA_real_, n_obs = NA_integer_,
                    state_timing=NA_character_,
                    soil_balance_intervals = NA_integer_, max_soil_residual_mm = NA_real_,
                    soil_residual_mm = NA_real_, soil_abs_residual_mm = NA_real_,
                    mean_nfuncs = NA_real_, mean_njacob = NA_real_, mean_accept = NA_real_,
                    mean_reject = NA_real_, mean_noconv = NA_real_, maxnum_iter = NA_real_,
                    directory = result$directory)
  if (result$status == "OK") {
    x <- result$daily
    mask <- x$time %in% config$eval_time
    stat <- scores(x$q_routed, x$q_obs, mask)
    row[names(stat)] <- as.list(stat)
    row$n_obs <- sum(mask & is.finite(x$q_obs))
    row$native_eval_count <- result$native_eval_count
    row$native_obs_count <- result$native_obs_count
    row$state_timing <- x$state_timing
    soil <- soil_summary(balance)
    row[names(soil)] <- as.list(soil)
    row[native_solver_fields] <- as.list(result$solver[native_solver_fields])
  }
  row
}

summarize_pair <- function(modern, legacy, basin, id, config) {
  members <- list(modern=modern,legacy=legacy)
  balances <- lapply(names(members),function(implementation) {
    member <- members[[implementation]]
    if(member$status!="OK") return(NULL)
    d <- member$daily
    water_balance(d,member$parameters,d$weights,d$elevation,implementation,
                  keep_steps=id<=config$keep_trajectories)
  })
  names(balances) <- names(members)
  runs <- rbind(summarize_member(modern, basin, id, "modern", config, balances$modern),
                summarize_member(legacy, basin, id, "legacy", config, balances$legacy))
  water <- do.call(rbind,lapply(names(balances),function(implementation) {
    b <- balances[[implementation]]
    if(is.null(b)) return(NULL)
    data.frame(basin=basin,parameter_set=id,implementation=implementation,
               state_timing=members[[implementation]]$daily$state_timing,b$summary)
  }))
  pair <- data.frame(basin = basin, parameter_set = id,
                     status = if (all(runs$status == "OK")) "PAIRED" else "FAILED",
                     modern_status = modern$status, legacy_status = legacy$status,
                     time_identical = FALSE, parameters_identical = FALSE,
                     KGE_modern = runs$KGE[1], KGE_legacy = runs$KGE[2],
                     delta_KGE = NA_real_, q_rmse = NA_real_, q_max_abs = NA_real_,
                     q_volume_difference_mm = NA_real_)
  variables <- routing <- NULL
  if (pair$status == "PAIRED") {
    identical_values(modern$daily$time, legacy$daily$time, "paired actual timestamps")
    identical_values(modern$parameters, legacy$parameters, "paired parameters (NetCDF precision)")
    pair$time_identical <- TRUE; pair$parameters_identical <- TRUE
    pair$delta_KGE <- pair$KGE_modern - pair$KGE_legacy
    variables <- do.call(rbind,lapply(c(state_fields,flux_fields,"swe_tot"),function(name) {
      is_state <- name %in% c(state_fields,"swe_tot")
      d <- modern$daily; l <- legacy$daily
      ix <- wb_pair_indices(length(d$time),is_state,d$state_timing,l$state_timing)
      delta <- d[[name]][ix$a]-l[[name]][ix$b]
      worst <- which.max(abs(delta))
      stamp <- d$time[ix$a[worst]] + (if(is_state)
        (if(d$state_timing=="end_of_interval") 1 else -1)*d$dt_days[ix$a[worst]]/2 else 0)
      data.frame(basin=basin,parameter_set=id,variable=name,
                 sampling=if(is_state) "boundary" else "interval",
                 compared_records=length(delta),modern_first=ix$a[1],
                 modern_last=tail(ix$a,1),legacy_first=ix$b[1],legacy_last=tail(ix$b,1),
                 rmse=sqrt(mean(delta^2)),max_abs=max(abs(delta)),
                 mean_difference=mean(delta),sum_difference=sum(delta),
                 worst_time_days=stamp,
                 worst_day=as.character(as.Date(floor(stamp),origin="1950-01-01")))
    }))
    q <- variables[variables$variable == "q_routed", ]
    pair$q_rmse <- q$rmse; pair$q_max_abs <- q$max_abs
    pair$q_volume_difference_mm <- q$sum_difference
    routing <- routing_audit(modern$daily, legacy$daily, modern$parameters[["TIMEDELAY"]],
                             basin, id)
  }
  list(pair=pair,runs=runs,variables=variables,routing=routing,
       water_balance=water,steps=lapply(balances,function(b) if(is.null(b)) NULL else b$steps))
}

# Save detailed results selectively. Always preserve failed NetCDF files,
# parameter/control files and logs; all successful pairs keep their summaries.
finish_pair <- function(folder, modern, legacy, basin, id, config) {
  report <- summarize_pair(modern, legacy, basin, id, config)
  keep_daily <- TRUE
  if (report$pair$status == "PAIRED") {
    keep_daily <- id <= config$keep_trajectories || report$routing$status != "PASS"
    if (keep_daily)
      saveRDS(list(modern = modern$daily, legacy = legacy$daily), file.path(folder, "daily.rds"))
    # Save the full per-interval ledger only for retained members; summaries
    # for all completed runs are written to water_balance.csv before deletion.
    if(id<=config$keep_trajectories)
      saveRDS(report$steps,file.path(folder,"water_balance_steps.rds"))
    # Save output parameter vectors for every pair before deleting bulky time series.
    saveRDS(list(modern = modern$parameters, legacy = legacy$parameters),
            file.path(folder, "parameters.rds"))
  }
  # Store small summaries only in result.rds (including successful single
  # members of failed pairs). Raw outputs of all failed pairs are retained.
  report$steps <- NULL
  # Publish the result atomically so interrupted attempts cannot be mistaken for completed pairs.
  temp <- tempfile(tmpdir = folder)
  saveRDS(report, temp)
  require_that(file.rename(temp, file.path(folder, "result.rds")), "Cannot save result")
  # Never discard time series before the durable per-pair summary exists.
  if(!keep_daily) for(member in list(modern,legacy))
    unlink(list.files(member$directory,"runs_(pre|idx)[.]nc$",full.names=TRUE))
  report
}
