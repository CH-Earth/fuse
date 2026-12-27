#!/usr/bin/env Rscript

# =============================================================================
# User settings
# =============================================================================

camels_dir <- c(
  "~/data/camels-spat/forcing",
  "~/data/camels-spat/observations",
  "~/data/camels-spat/geospatial",
  "~/data/camels-spat/shapefiles"
)

output_dir <- "~/data/fuse/century"
fuse_dir   <- "~/models/fuse"

run_mode   <- "prepare"       # "inventory", "prepare" or "verify"
band_width <- 100             # metres
basin_ids  <- character(0)    # all 112; use "CAN_05BB001" for a test

# Run from a terminal with Rscript prepare_century.R.
# Keep verify_century_inputs.R in test/scripts/lumped/ alongside this script.
# Existing input folders are verified and never overwritten.
# Use a new output_dir to regenerate them.

# =============================================================================
# Century catchments (from SUMMA manifest_century.toml)
# =============================================================================

century <- scan(text = "
CAN_01AD003 CAN_01AM001 CAN_01BJ010 CAN_01DG003 CAN_01FB001 CAN_02BA003
CAN_02DD015 CAN_02FB010 CAN_02GC010 CAN_02HB012 CAN_02HM004 CAN_02YC001
CAN_02YQ001 CAN_02ZH001 CAN_03QC002 CAN_04CA003 CAN_04LJ001 CAN_05BB001
CAN_05CA009 CAN_05EA005 CAN_05LL014 CAN_05PB018 CAN_05TG002 CAN_05UG001
CAN_06FB002 CAN_07BJ001 CAN_07EE010 CAN_07GG001 CAN_08AA009 CAN_08EE020
CAN_08FF003 CAN_08HB048 CAN_08KA007 CAN_08LB024 CAN_08LG056 CAN_08MG013
CAN_08NB012 CAN_08NE087 CAN_08NH115 CAN_08NL050 CAN_08NN023 CAN_09CB001
CAN_10CD004 CAN_10QA001 USA_01057000 USA_01142500 USA_01365000 USA_01451800
USA_01532000 USA_01550000 USA_01605500 USA_01644000 USA_02013000 USA_02014000
USA_02051000 USA_02069700 USA_02111500 USA_02152100 USA_02246000 USA_02314500
USA_02369800 USA_02381600 USA_02469800 USA_03015500 USA_03078000 USA_03182500
USA_03213700 USA_03285000 USA_03439000 USA_03500000 USA_04040500 USA_04122200
USA_04216418 USA_05087500 USA_05412500 USA_05495500 USA_05585000 USA_06289000
USA_06406000 USA_06470800 USA_06632400 USA_06803510 USA_06889200 USA_06921200
USA_07068000 USA_07083000 USA_07196900 USA_07301500 USA_07376000 USA_08086212
USA_08164300 USA_08189500 USA_08194200 USA_08378500 USA_09081600 USA_09430500
USA_09480000 USA_09508300 USA_10244950 USA_10336645 USA_11162500 USA_11284400
USA_11481200 USA_11522500 USA_12025000 USA_12092000 USA_12167000 USA_12447390
USA_13240000 USA_14138900 USA_14185900 USA_14400000
", what = character(), quiet = TRUE)

# =============================================================================
# Input files and basin areas
# =============================================================================

# Stop the current basin on failure. The main loop records the error and
# continues with the next basin.
check <- function(ok, message) {
  if (!isTRUE(ok)) stop(message, call. = FALSE)
}

make_directory <- function(directory) {
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  normalizePath(directory, mustWork = TRUE)
}

raw_suffix <- c(forcing = "daymet_lumped.nc",
                qobs = "daily_flow_observations.nc",
                dem = "merit_hydro_elv.tif",
                shape = "lumped.shp")

input_files <- function(folder, basin) {
  file.path(folder, paste0(basin, "_", c("daymet_qobs_merged.nc",
                                         "daymet_qobs_merged_legacy.nc",
                                         "elev_bands.nc")))
}

read_basin_areas <- function(fuse_dir) {
  metadata <- read.csv(file.path(fuse_dir, "test/metadata/camels-spat-metadata.csv"),
                       colClasses = "character")
  ids <- paste(metadata$Country, metadata$Station_id, sep = "_")
  selected <- ids %in% century
  check(sum(selected) == 112 && setequal(ids[selected], century),
        "Missing or duplicate Century metadata")
  areas <- setNames(as.numeric(metadata$Basin_area_km2[selected]), ids[selected])
  check(all(is.finite(areas) & areas > 0), "Invalid basin areas")
  areas
}

find_raw_files <- function(basin, files) {
  result <- setNames(character(4), names(raw_suffix))
  for (type in names(raw_suffix)) {
    filename <- paste0(basin, "_", raw_suffix[type])
    matches <- files[basename(files) == filename]
    check(length(matches) == 1,
          paste(filename, "has", length(matches), "matches:", paste(matches, collapse = ", ")))
    result[type] <- matches
  }

  # A shapefile also needs its attribute table, index and projection.
  shape_base <- tools::file_path_sans_ext(result["shape"])
  required <- c(result, paste0(shape_base, c(".dbf", ".shx", ".prj")))
  missing <- required[!file.exists(required) | file.size(required) <= 0]
  check(length(missing) == 0, paste("Missing or empty:", paste(missing, collapse = ", ")))
  result
}

# =============================================================================
# Run the existing FUSE preprocessing scripts
# =============================================================================

run_script <- function(program, arguments, logfile) {
  status <- system2(program, shQuote(as.character(arguments)),
                    stdout = logfile, stderr = logfile)
  check(status == 0, paste(program, "failed. See", logfile))
}

prepare_basin <- function(basin, area, raw, folder, logfile) {
  scripts <- file.path(fuse_dir, "test/scripts/lumped")

  # Prepare in a temporary directory. Publish files only after verification.
  # Keep the directory structure expected by prepare_fuse_input_data.sh.
  work <- tempfile("stage-", tmpdir = make_directory(dirname(folder)))
  dir.create(work)
  previous_directory <- setwd(work)
  on.exit({setwd(previous_directory); unlink(work, recursive = TRUE)}, add = TRUE)

  # The shell preprocessor uses awk to retrieve the area by station ID.
  # Supply a small metadata file so descriptive CSV fields cannot interfere.
  dir.create("test/metadata", recursive = TRUE)
  writeLines(c("Station_id,Basin_area_km2",
               paste(sub("^[^_]+_", "", basin), formatC(area, digits = 12,
                     format = "f", decimal.mark = "."), sep = ",")),
             "test/metadata/camels-spat-metadata.csv")

  stage <- make_directory(file.path(work, basin, "lumped/input"))
  files <- input_files(stage, basin)

  # 1. Modern and legacy meteorological forcing and streamflow observations.
  run_script("bash", c(file.path(scripts, "prepare_fuse_input_data.sh"),
                       raw["forcing"], raw["qobs"], files[1]), logfile)

  # 2. Elevation bands, using the patched repository script directly.
  run_script("Rscript", c(file.path(scripts, "make_elev_bands.R"),
                          raw["dem"], raw["shape"], band_width, files[3]),
             paste0(logfile, ".bands"))

  # Correct the source description for Canadian and US catchments.
  for (filename in files[1:2]) {
    nc <- ncdf4::nc_open(filename, write = TRUE)
    tryCatch({
      ncdf4::ncatt_put(nc, 0, "century_case", basin)
      ncdf4::ncatt_put(nc, 0, "streamflow_source",
                       paste("CAMELS-SPAT daily flow observations for", basin))
    }, finally = ncdf4::nc_close(nc))
  }

  # 3. Verify and publish the three input files, excluding intermediate files.
  stats <- verify_inputs(files, area, raw)
  ready <- make_directory(file.path(work, "verified"))
  check(all(file.rename(files, file.path(ready, basename(files)))), "Cannot stage inputs")
  check(!file.exists(folder) && file.rename(ready, folder),
        paste("Cannot publish inputs to", folder))
  stats
}

# =============================================================================
# Main workflow
# =============================================================================

# Optional shortcuts for the most common operations. All other settings are
# edited in the user settings above.
args <- commandArgs(trailingOnly = TRUE)
if (any(args %in% c("-h", "--help"))) {
  cat("Edit the user settings at the top of prepare_century.R.\n",
      "Optional switches: --inventory, --prepare, --verify, --basin ID\n", sep = "")
  quit(status = 0)
}
if ("--basin" %in% args) basin_ids <- character(0)
while (length(args) > 0) {
  if (args[1] %in% c("--inventory", "--prepare", "--verify")) {
    run_mode <- substring(args[1], 3)
    args <- args[-1]
  } else if (args[1] == "--basin" && length(args) >= 2) {
    basin_ids <- c(basin_ids, args[2])
    args <- args[-c(1, 2)]
  } else {
    stop("Unknown option: ", args[1], ". Edit settings at the top of the script.")
  }
}

check(run_mode %in% c("inventory", "prepare", "verify"), "Invalid run_mode")
check(length(century) == 112 && !anyDuplicated(century), "Invalid Century list")
if (length(basin_ids) == 0) basin_ids <- century
check(all(basin_ids %in% century), "Unknown Century basin ID")
check(length(band_width) == 1 && is.finite(band_width) && band_width > 0 &&
      band_width == floor(band_width), "Invalid band_width")
check(length(camels_dir) > 0 || run_mode == "verify", "Specify camels_dir")

fuse_dir <- normalizePath(fuse_dir, mustWork = TRUE)
output_dir <- make_directory(output_dir)
areas <- read_basin_areas(fuse_dir)

# Search the source tree once for all catchments.
raw_files <- character(0)
for (directory in camels_dir) {
  directory <- normalizePath(directory, mustWork = TRUE)
  raw_files <- c(raw_files, list.files(directory, recursive = TRUE,
                                      full.names = TRUE, pattern = "[.](nc|tif|shp)$"))
}
# Keep only filenames needed by the selected catchments.
wanted <- as.vector(outer(basin_ids, raw_suffix, paste, sep = "_"))
raw_files <- raw_files[basename(raw_files) %in% wanted]
raw_files <- unique(normalizePath(raw_files, mustWork = TRUE))

if (run_mode != "inventory") {
  source(file.path(fuse_dir, "test/scripts/lumped/verify_century_inputs.R"))
  check(requireNamespace("ncdf4", quietly = TRUE), "Install ncdf4")
  if (length(camels_dir)) check(requireNamespace("terra", quietly = TRUE), "Install terra")
}
if (run_mode == "prepare" && any(!dir.exists(file.path(output_dir, "domain", basin_ids, "lumped/input")))) {
  check(requireNamespace("airGR", quietly = TRUE), "Install airGR")
  commands <- c("bash", "Rscript", "ncks", "ncap2", "ncatted", "ncecat", "ncpdq", "ncrename", "ncwa")
  missing <- commands[Sys.which(commands) == ""]
  check(length(missing) == 0, paste("Missing programs:", paste(missing, collapse = ", ")))
}

report_dir <- make_directory(file.path(output_dir, "reports",
                              paste(run_mode, format(Sys.time(), "%Y%m%d_%H%M%S"), Sys.getpid(), sep = "_")))
report_file <- file.path(report_dir, "status.csv")
failures <- 0L

for (basin in basin_ids) {
  area <- areas[[basin]]
  folder <- file.path(output_dir, "domain", basin, "lumped/input")
  row <- data.frame(case_name = basin, area_km2 = area, status = "FOUND",
                    start = "", end = "", days = NA_integer_, valid_q = NA_integer_,
                    bands = NA_integer_, dem_km2 = NA_real_, error = "",
                    forcing = "", qobs = "", dem = "", shape = "")

  row <- tryCatch({
    raw <- if (length(camels_dir)) find_raw_files(basin, raw_files) else NULL
    if (!is.null(raw)) row[names(raw)] <- as.list(raw)

    if (run_mode == "verify" || (run_mode == "prepare" && file.exists(folder))) {
      stats <- verify_inputs(input_files(folder, basin), area, raw)
      row[names(stats)] <- stats
      row$status <- "VERIFIED"
    } else if (run_mode == "prepare") {
      stats <- prepare_basin(basin, area, raw, folder, file.path(report_dir, paste0(basin, ".log")))
      row[names(stats)] <- stats
      row$status <- "CREATED"
    }
    row
  }, error = function(e) {
    row$status <- "FAILED"
    row$error <- conditionMessage(e)
    row
  })
  if (row$status == "FAILED") failures <- failures + 1L

  # Append each result immediately so progress survives a stopped run.
  append_report <- file.exists(report_file)
  write.table(row, report_file, sep = ",", row.names = FALSE,
              col.names = !append_report, append = append_report, na = "", qmethod = "double")
  cat(basin, row$status, row$error, "\n")
}

cat(sprintf("%d/%d successful. Report: %s\n", length(basin_ids) - failures, length(basin_ids), report_file))
quit(status = as.integer(failures > 0))
