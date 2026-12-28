# Shared CLI selection for the stress runner and analyzer.
parse_stress_cli <- function(args, script_dir, allowed) {
  manifest <- file.path(script_dir, "manifest.R")
  seen_manifest <- FALSE
  flags <- character()
  i <- 1L
  while (i <= length(args)) {
    token <- args[i]
    if (token == "--manifest") {
      if (seen_manifest || i == length(args) || !nzchar(args[i+1L]) ||
          startsWith(args[i+1L], "--"))
        stop("Specify --manifest PATH once", call.=FALSE)
      manifest <- path.expand(args[i+1L])
      # Resolve explicit paths from the caller's working directory, or
      # allow a basename beside the stress scripts.
      if (!file.exists(manifest) && basename(manifest)==manifest)
        manifest <- file.path(script_dir, manifest)
      seen_manifest <- TRUE
      i <- i+2L
    } else {
      if (!token %in% allowed || token %in% flags)
        stop("Unknown or duplicate argument: ", token, call.=FALSE)
      flags <- c(flags, token)
      i <- i+1L
    }
  }
  if (!file.exists(manifest) || isTRUE(file.info(manifest)$isdir))
    stop("Missing manifest file: ", manifest, call.=FALSE)
  list(manifest=normalizePath(manifest, mustWork=TRUE), flags=flags)
}

# Defaults preserve the two-basin runner/analysis and older custom manifests.
stress_manifest_defaults <- function(env=parent.frame()) {
  defaults <- list(report_mode="detailed", summary_every_batches=1L,
                   retain_fallback_trajectories=FALSE)
  for (nm in names(defaults))
    if (!exists(nm, envir=env, inherits=FALSE)) assign(nm,defaults[[nm]],envir=env)
}

validate_stress_report_mode <- function(mode, three_way) {
  if (!is.character(mode) || length(mode)!=1L || is.na(mode) ||
      !mode %in% c("detailed","century"))
    stop("report_mode must be detailed or century", call.=FALSE)
  if (mode=="century" && !three_way)
    stop("Century reporting requires --three-way", call.=FALSE)
}
