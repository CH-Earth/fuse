# Verification routines for prepare_century.R. The wrapper supplies check().

# =============================================================================
# Verification (independent of the preprocessing scripts)
# =============================================================================

# Read NetCDF variables as vectors, and report dimensions in file order.
nc_values <- function(nc, variable) as.numeric(ncdf4::ncvar_get(nc, variable))
nc_dimensions <- function(nc, variable) {
  rev(unname(vapply(nc$var[[variable]]$dim, function(d) d$name, character(1))))
}

compare_values <- function(actual, expected, label, tolerance = 1e-6) {
  check(length(actual) == length(expected) && identical(is.na(actual), is.na(expected)),
        paste("Different length or missing values:", label))
  keep <- !is.na(actual)
  check(all(is.finite(actual[keep]) & is.finite(expected[keep])) &&
        all(abs(actual[keep] - expected[keep]) <= tolerance + 2e-6 * abs(expected[keep])),
        paste("Different values:", label))
}

# Return the start of each daily interval, in days since 1950-01-01.
daily_bounds <- function(nc, observations = FALSE) {
  bounds <- ncdf4::ncvar_get(nc, "time_bnds", collapse_degen = FALSE)
  if (nc_dimensions(nc, "time_bnds")[1] == "time") bounds <- t(bounds)
  attribute <- ncdf4::ncatt_get(nc, "time_bnds", "units")
  units <- if (attribute$hasatt && nzchar(attribute$value)) attribute$value else nc$dim$time$units
  expected_units <- if (observations) "minutes" else "days"
  check(startsWith(units, paste(expected_units, "since 1950-01-01")),
        paste("Unsupported time units:", units))
  if (observations) bounds <- bounds / 1440
  check(nrow(bounds) == nc$dim$time$len && nrow(bounds) > 0 && ncol(bounds) == 2 &&
        all(is.finite(bounds)) && all(abs(bounds[, 2] - bounds[, 1] - 1) < 1e-8) &&
        all(abs(diff(bounds[, 1]) - 1) < 1e-8), "Invalid or discontinuous daily bounds")
  bounds[, 1]
}

# Calculate elevation fractions independently using zonal sums of cell areas.
# A check of the sum of fractions alone would miss the old terra masking bug.
verify_dem <- function(raw, bands, elevations, area) {
  dem <- terra::rast(raw["dem"])
  boundary <- terra::vect(raw["shape"])
  if (!terra::same.crs(dem, boundary)) boundary <- terra::project(boundary, terra::crs(dem))
  dem <- terra::mask(terra::crop(dem, boundary), boundary)
  width <- ncdf4::ncatt_get(bands, 0, "elevation_band_width_m")
  width <- if (width$hasatt) width$value else 100
  check(is.finite(width) && width > 0, "Invalid elevation-band width")

  zones <- floor(dem / width)
  areas <- terra::zonal(terra::cellSize(dem, unit = "m", mask = TRUE),
                        zones, "sum", na.rm = TRUE)
  areas <- areas[order(areas[[1]]), ]
  check(length(elevations) == nrow(areas) &&
        all(floor(elevations / width) == areas[[1]]), "Incorrect elevation intervals")
  fractions <- areas[[2]] / sum(areas[[2]])
  compare_values(nc_values(bands, "area_frac"), fractions, "DEM area fractions", 1e-7)
  compare_values(nc_values(bands, "prec_frac"), fractions, "DEM precipitation fractions", 1e-7)

  dem_area <- sum(areas[[2]]) / 1e6
  if (abs(dem_area / area - 1) > 0.05)
    warning(sprintf("DEM area %.2f differs from metadata area %.2f km2", dem_area, area),
            immediate. = TRUE)
  dem_area
}

verify_inputs <- function(files, area, raw) {
  check(all(file.exists(files)), paste("Missing files:", paste(files[!file.exists(files)], collapse = ", ")))
  modern <- ncdf4::nc_open(files[1])
  on.exit(ncdf4::nc_close(modern), add = TRUE)
  legacy <- ncdf4::nc_open(files[2])
  on.exit(ncdf4::nc_close(legacy), add = TRUE)
  bands <- ncdf4::nc_open(files[3])
  on.exit(ncdf4::nc_close(bands), add = TRUE)

  days <- daily_bounds(modern)
  variables <- c("temp", "prcp", "pet", "pet_oudin", "runoff_obs")

  # Check both file formats and the agreement between them.
  for (nc in list(modern, legacy)) {
    spatial_dims <- if (identical(nc, modern)) "hru" else c("latitude", "longitude")
    for (dimension in c(spatial_dims, "nobs"))
      check(nc$dim[[dimension]]$len == 1, paste("Expected singleton dimension:", dimension))
    check(startsWith(nc$dim$time$units, "days since 1950-01-01") &&
          identical(daily_bounds(nc), days) &&
          identical(nc_values(nc, "time"), days + 0.5), "Time mismatch")
    compare_values(nc_values(nc, "basin_area"), area, "basin area")
    compare_values(nc_values(nc, "cell_area_in_basin"), area * 1e6, "cell area")

    for (variable in variables) {
      expected_dims <- c("time", if (variable == "runoff_obs") "nobs" else spatial_dims)
      check(identical(nc_dimensions(nc, variable), expected_dims), paste("Wrong dimensions:", variable))
      values <- nc_values(nc, variable)
      if (variable == "runoff_obs") values <- values[!is.na(values)]
      check(length(values) > 0 && all(is.finite(values)), paste("Invalid values:", variable))
      if (variable == "temp") {
        check(all(values > -150 & values < 100), "Invalid temperature")
      } else {
        check(all(values >= 0), paste("Negative values:", variable))
      }
    }
  }
  for (variable in variables)
    compare_values(nc_values(modern, variable), nc_values(legacy, variable), paste("modern vs legacy", variable))

  for (coordinate in c("latitude", "longitude")) {
    value <- nc_values(modern, coordinate)
    limit <- if (coordinate == "latitude") 90 else 180
    check(length(value) == 1 && abs(value) <= limit, paste("Invalid", coordinate))
    compare_values(value, nc_values(legacy, coordinate), coordinate, 0.001)
    compare_values(value, nc_values(bands, coordinate), paste("band", coordinate), 0.01)
  }

  # Check elevation bands.
  elevations <- nc_values(bands, "mean_elev")
  check(length(elevations) > 0 && all(is.finite(elevations)) && all(diff(elevations) > 0),
        "Invalid elevations")
  for (variable in c("area_frac", "prec_frac")) {
    fractions <- nc_values(bands, variable)
    check(length(fractions) == length(elevations) && all(is.finite(fractions)) &&
          all(fractions >= 0) && abs(sum(fractions) - 1) < 1e-6, paste("Invalid", variable))
  }

  # Compare with original CAMELS-SPAT data, including dates and runoff units.
  runoff <- nc_values(modern, "runoff_obs")
  dem_area <- NA_real_
  if (!is.null(raw)) {
    forcing <- ncdf4::nc_open(raw["forcing"])
    on.exit(ncdf4::nc_close(forcing), add = TRUE)
    observations <- ncdf4::nc_open(raw["qobs"])
    on.exit(ncdf4::nc_close(observations), add = TRUE)

    check(identical(daily_bounds(forcing), days), "Daymet date mismatch")
    for (variable in c("prcp", "pet"))
      compare_values(nc_values(modern, variable), nc_values(forcing, variable), paste("Daymet", variable))
    temperature <- (nc_values(forcing, "tmin") + nc_values(forcing, "tmax")) / 2
    compare_values(nc_values(modern, "temp"), temperature, "Daymet temperature", 1e-5)

    index <- match(days, daily_bounds(observations, observations = TRUE))
    # Convert m3/s to mm/day using catchment area in km2.
    expected_runoff <- nc_values(observations, "q_obs")[index] * 86.4 / area
    compare_values(runoff, expected_runoff, "Runoff dates and conversion")
    dem_area <- verify_dem(raw, bands, elevations, area)
  }

  list(start = as.character(as.Date(days[1], origin = "1950-01-01")),
       end = as.character(as.Date(tail(days, 1), origin = "1950-01-01")),
       days = length(days), valid_q = sum(is.finite(runoff)),
       bands = length(elevations), dem_km2 = dem_area)
}

