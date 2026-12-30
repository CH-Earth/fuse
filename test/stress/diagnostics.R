# Independent water-balance diagnostics. All depths are mm; rate outputs
# are mm/day. Source stress_helpers.R first (validation and NetCDF helpers).
# No correction is made to model states or fluxes.

# A positive residual is an unexplained gain: delta storage - (in - out).
# Exact association of state boundary samples with physical intervals;
# never shift forcing, runoff or observations.
wb_indices <- function(n, timing) {
  require_that(n >= 2L && length(timing)==1L && timing %in% c("start_of_interval", "end_of_interval"),
               "Need at least two states and an explicit timing convention")
  if (timing == "end_of_interval")
    list(record = 2:n, before = 1:(n-1L), after = 2:n)
  else list(record = 1:(n-1L), before = 1:(n-1L), after = 2:n)
}

wb_timing <- function(nc, implementation, state_names) {
  require_that(implementation %in% c("modern","legacy"), "Unknown implementation")
  # The historical executable is the pinned start-state legacy version.
  attrs <- lapply(state_names, function(k) ncdf4::ncatt_get(nc,k,"time_sampling"))
  if (implementation == "legacy") {
    require_that(!any(vapply(attrs,function(x) x$hasatt,logical(1))),
                 "Unexpected state timing metadata in legacy output")
    return("start_of_interval")
  }
  require_that(all(vapply(attrs,function(x)
    x$hasatt && identical(x$value,"end_of_interval"),logical(1))),
    "Modern output lacks WB1 end-of-interval state metadata")
  "end_of_interval"
}

wb_vector <- function(x, n, name) {
  require_that(is.numeric(x) && length(x)==n && all(is.finite(x)),
               paste("Incomplete/nonfinite water balance variable:",name))
  as.numeric(x)
}

# Precipitation delivered to the snow/land system, independent of exported
# effective precipitation. Match the registered rainfall correction and
# elevation adjustment. Do not normalize the band weights behind the model.
wb_precip <- function(ppt, theta, weights, elevation, snow=TRUE,
                      rainfall_error="multiplc_e") {
  require_that(rainfall_error %in% c("multiplc_e","additive_e"), "Unknown rainfall correction")
  parameter <- if (rainfall_error=="multiplc_e") "RFERR_MLT" else "RFERR_ADD"
  value <- theta[[parameter]]
  require_that(length(value)==1L && is.finite(value), paste("Missing",parameter))
  adjust <- function(p) if(rainfall_error=="multiplc_e") p*value else pmax(p+value,0)
  if(!snow) return(adjust(ppt))
  require_that(length(weights)>0L && length(weights)==length(elevation) &&
                 all(is.finite(weights) & weights>=0) && abs(sum(weights)-1)<1e-6 &&
                 all(is.finite(elevation)), "Invalid elevation bands")
  opg <- theta[["OPG"]]
  require_that(length(opg)==1L && is.finite(opg) && opg>=0,"Missing/negative OPG")
  dz <- (elevation-sum(elevation*weights))*opg/1000
  factor <- ifelse(dz>=0,1+dz,1/(1-dz))
  as.numeric(crossprod(weights,adjust(outer(factor,ppt))))
}

# Read a single-cell/lumped band array in canonical band x time order.
# Reject unexpected dimensions rather than flattening a distributed domain.
wb_bands <- function(nc, name, nb, nt) {
  v <- nc$var[[name]]
  require_that(!is.null(v),paste("Missing band variable",name))
  dims <- vapply(v$dim,function(d) d$name,character(1))
  sizes <- vapply(v$dim,function(d) as.integer(d$len),integer(1))
  require_that(identical(dims,c("x","y","band","time")) &&
                 identical(sizes,as.integer(c(1,1,nb,nt))),
               paste("Expected lumped x/y/band/time dimensions:",name))
  matrix(ncdf4::ncvar_get(nc,name,collapse_degen=FALSE),nrow=nb,ncol=nt)
}

# Each component is an independently formed control volume. Available
# state intervals differ by output convention; "common" restricts both
# implementations to the same interior intervals 2 through N-1.
# With keep_steps=TRUE retain the dimensional per-interval ledger.
water_balance <- function(daily, theta, weights, elevation, implementation,
                          snow=TRUE, rainfall_error="multiplc_e",
                          routing="rout_gamma", keep_steps=FALSE, fixed_upper=NULL) {
  require_that(implementation %in% c("modern","legacy"), "Unknown implementation")
  # Scope: cold-start lumped model with NO canopy interception or network routing.
  n <- length(daily$time)
  require_that(n>=2L, "Need at least two intervals for a storage balance")
  time <- wb_vector(daily$time,n,"time")
  dt <- wb_vector(daily$dt_days,n,"dt_days")
  require_that(all(dt>0) && all(abs(diff(time)-(head(dt,-1)+tail(dt,-1))/2)<1e-8),
               "Noncontiguous interval midpoints/bounds")
  ix <- wb_indices(n,daily$state_timing); i <- ix$record
  v <- function(k) wb_vector(daily[[k]],n,k)
  upper <- v("watr_1"); lower <- v("watr_2"); swe <- v("swe_tot")
  p <- wb_precip(v("ppt"),theta,weights,elevation,snow,rainfall_error)*dt
  eff <- v("eff_ppt")*dt
  e1 <- v("evap_1")*dt; e2 <- v("evap_2")*dt
  surf <- v("qsurf")*dt; upper_over <- v("oflow_1")*dt
  inter <- v("qintf_1")*dt; perc <- v("qperc_12")*dt
  base <- v("qbase_2")*dt; lower_over <- v("oflow_2")*dt
  q <- v("q_instnt")*dt; outlet <- v("q_routed")*dt
  change <- function(x) x[ix$after]-x[ix$before]
  # Independent route reconstruction from generated runoff DEPTHS; queue
  # starts empty and is not obtained from cumulative observed inflow-outflow.
  require_that(routing %in% c("rout_gamma","rout_lognm","no_routing"),"Unsupported routing")
  if(routing!="no_routing") {
    require_that(all(abs(dt-dt[1])<1e-10),"Routing requires constant interval length")
    kernel <- routing_kernel(theta[["TIMEDELAY"]],implementation,dt[1],routing,fixed_upper)
  } else kernel <- list(weights=1,bins=1L,omitted_mass=0)
  route <- gamma_convolution(q,kernel$weights)
  queue <- route$storage_mm
  dqueue <- diff(c(0,queue))
  summaries <- steps <- list()
  add <- function(component, record, input, output, delta) {
    require_that(length(record)==length(input) && length(record)==length(output) &&
                   length(record)==length(delta) &&
                   all(is.finite(c(input,output,delta))),paste("Invalid ledger:",component))
    residual <- delta-(input-output)
    # Store the residual as computed; do not threshold or 'correct' it.
    summarize <- function(j,scope) {
      r <- residual[j]; k <- j[which.max(abs(r))]
      total_in <- sum(input[j])
      denom <- if(component=="swe_aggregation" || total_in<=0) NA_real_ else total_in
      data.frame(component=component,scope=scope,intervals=length(j),
                 first_record=record[j[1]],last_record=record[tail(j,1)],
                 first_bound_days=time[record[j[1]]]-dt[record[j[1]]]/2,
                 last_bound_days=time[record[tail(j,1)]]+dt[record[tail(j,1)]]/2,
                 input_mm=total_in,output_mm=sum(output[j]),
                 storage_change_mm=sum(delta[j]),residual_mm=sum(r),
                 absolute_residual_mm=sum(abs(r)),
                 signed_residual_pct=100*sum(r)/denom,
                 absolute_residual_pct=100*sum(abs(r))/denom,rmse_mm=sqrt(mean(r^2)),
                 max_abs_residual_mm=max(abs(r)),worst_record=record[k],
                 worst_time_days=time[record[k]],worst_residual_mm=residual[k])
    }
    summaries[[length(summaries)+1L]] <<- summarize(seq_along(record),"available")
    j <- which(record>=2L & record<=n-1L)
    if(length(j) && !startsWith(component,"snow_band_") &&
       !component %in% c("snow_transfer","swe_aggregation"))
      summaries[[length(summaries)+1L]] <<- summarize(j,"common")
    if(keep_steps) steps[[length(steps)+1L]] <<- data.frame(
      component=component,record=record,time_days=time[record],dt_days=dt[record],
      input_mm=input,output_mm=output,storage_change_mm=delta,residual_mm=residual,
      cumulative_residual_mm=cumsum(residual))
  }
  add("snow",i,p[i],eff[i],change(swe))
  add("upper_soil",i,eff[i],(e1+surf+upper_over+inter+perc)[i],change(upper))
  add("lower_soil",i,perc[i],(e2+base+lower_over)[i],change(lower))
  add("soil",i,eff[i],(e1+e2+q)[i],change(upper)+change(lower))
  add("land",i,p[i],(e1+e2+q)[i],change(upper)+change(lower)+change(swe))
  add("runoff_assembly",seq_len(n),surf+upper_over+inter+base+lower_over,q,rep(0,n))
  add("routing",seq_len(n),q,outlet,dqueue)
  add("catchment",i,p[i],(e1+e2+outlet)[i],
      change(upper)+change(lower)+change(swe)+dqueue[i])

  # Modern WB1 exports aligned band snowfall and melt, and snow starts at
  # zero. This ledger can include every interval, unlike soil storage.
  # Older outputs have no reliable band fluxes: report only the snow-system
  # balance above, never synthesize an 'observed' accumulation or melt.
  band_names <- c("swe_z","snwacml_z","snwmelt_z")
  present <- band_names %in% names(daily)
  if(any(present)) {
    require_that(all(present) && daily$state_timing=="end_of_interval",
                 "Band flux ledger requires all WB1 band outputs")
    nb <- length(weights)
    require_that(nb>0L && all(vapply(daily[band_names],function(x)
      is.matrix(x) && identical(dim(x),c(as.integer(nb),as.integer(n))) &&
        all(is.finite(x)),logical(1))),"Invalid band matrices")
    bs <- daily$swe_z
    acc <- sweep(daily$snwacml_z,2,dt,"*")
    melt <- sweep(daily$snwmelt_z,2,dt,"*")
    ds <- bs-cbind(rep(0,nb),bs[,-n,drop=FALSE])
    for(b in seq_len(nb)) if(weights[b]>0)
      add(sprintf("snow_band_%03d",b),seq_len(n),acc[b,],melt[b,],ds[b,])
    weighted <- function(x) as.numeric(crossprod(weights,x))
    a <- weighted(acc); m <- weighted(melt)
    add("snow_band_weighted",seq_len(n),a,m,weighted(ds))
    add("snow_transfer",seq_len(n),p,eff+a-m,rep(0,n))
    # Direct basin SWE versus the independently weighted band state.
    # Treat this as an equality diagnostic rather than a flux balance.
    add("swe_aggregation",seq_len(n),weighted(bs),swe,rep(0,n))
  }
  list(summary=do.call(rbind,summaries),steps=if(keep_steps) do.call(rbind,steps) else NULL,
       routing=route,kernel=kernel,initial_soil_known=FALSE)
}

# Backward-compatible columns in runs.csv; residual sign now matches the
# explicitly documented convention used in the full component table.
soil_summary <- function(balance) {
  b <- subset(balance$summary,component=="soil" & scope=="available")
  c(soil_balance_intervals=b$intervals,max_soil_residual_mm=b$max_abs_residual_mm,
    soil_residual_mm=b$residual_mm,soil_abs_residual_mm=b$absolute_residual_mm)
}

# State values from legacy and WB1 are not at the same time by row number.
# Return matching boundaries; interval fluxes continue to use all records.
wb_pair_indices <- function(n, is_state, timing_a, timing_b) {
  a <- b <- seq_len(n)
  require_that(length(timing_a)==1L && length(timing_b)==1L && timing_a %in% c("start_of_interval","end_of_interval") &&
                 timing_b %in% c("start_of_interval","end_of_interval"),"Unknown paired timing")
  if(is_state && timing_a!=timing_b) {
    if(timing_a=="end_of_interval") { a <- head(a,-1L); b <- tail(b,-1L) }
    else { a <- tail(a,-1L); b <- head(b,-1L) }
  }
  list(a=a,b=b)
}

# These are native statistics of the whole simulation (mean per forcing step
# except maxnum_iter). Do not average/sum the broadcast daily solver scalars.
native_solver_fields <- c("mean_nfuncs", "mean_njacob", "mean_accept",
                          "mean_reject", "mean_noconv", "maxnum_iter")

read_native_solver <- function(file,cvodes=FALSE) {
  nc <- ncdf4::nc_open(file)
  on.exit(ncdf4::nc_close(nc))
  result <- setNames(numeric(length(native_solver_fields)), native_solver_fields)
  for (name in native_solver_fields) {
    require_that(name %in% names(nc$var), paste("Missing native solver statistic", name, "in", file))
    value <- nc_read(nc, name)
    if(cvodes && name=="maxnum_iter") {
      require_that(length(value)==1L && isTRUE(value== -1),"Expected unavailable CVODES iteration maximum")
      result[name] <- NA_real_
      next
    }
    require_that(length(value) == 1L && is.finite(value) && value >= 0,
                 paste("Invalid native solver statistic", name, "in", file))
    result[name] <- value
  }
  result
}

# Independent gamma CDF (R pgamma; not FUSE GAMMP). Both implementations use
# shape=2.5 and rate=2.5/TIMEDELAY, at most 500 days, and normalize retained bins.
# Historical pin 3df37245: retain the first bin with mass < EPSILON(1._SP),
# where SP=mrk=drk (binary64). Modern: retain the first bin reaching CDF >= .999.
# Include the stopping bin in BOTH kernels. Modern supports a constant
# subdaily timestep; the legacy convention is supported on daily intervals.
# This is the lumped hillslope convolution, NOT mizuRoute/network routing.
gamma_kernel <- function(delay, implementation, dt = 1) {
  routing_kernel(delay, implementation, dt, "rout_gamma")
}

routing_kernel <- function(delay, implementation, dt, routing, fixed_upper=NULL) {
  require_that(routing=="rout_gamma" || (routing=="rout_lognm" && implementation=="modern"),
               "Unsupported routing convention")
  require_that(implementation %in% c("modern", "legacy"), "Unknown routing convention")
  require_that(length(delay) == 1 && is.finite(delay) && delay > 0 &&
                 length(dt) == 1 && is.finite(dt) && dt > 0 &&
                 (implementation=="modern" || dt==1),
               "Expected positive TIMEDELAY and supported routing timestep")
  edges <- seq_len(ceiling(500/dt)) * dt
  cdf <- if (routing=="rout_lognm")
    plnorm(edges, meanlog=log(delay/sqrt(1.4)), sdlog=sqrt(log(1.4))) else
    pgamma(edges, shape=2.5, rate=2.5/delay)
  masses <- pmax(0, diff(c(0, cdf)))
  stop_at <- if (implementation == "modern") which(cdf >= 0.999) else
    which(masses < .Machine$double.eps)
  n <- if (length(stop_at)) stop_at[1] else length(cdf)
  if(!is.null(fixed_upper)) {
    stopifnot(implementation=="modern",is.finite(fixed_upper),fixed_upper>0)
    q <- max(qgamma(.999,2.5,rate=2.5),qlnorm(.999,-log(1.4)/2,sqrt(log(1.4))))
    n <- min(length(cdf),ceiling(1.01*fixed_upper*q/dt))
  }
  captured <- cdf[n]
  require_that(captured >= 0.99, "Reference routing kernel captures less than 99%")
  retained <- masses[seq_len(n)]
  list(weights = retained / sum(retained), bins = n, omitted_mass = 1 - captured)
}

# Finite, causal convolution with zero initial queue. Calculate the complete
# output including water still in transit at the simulation end.
gamma_convolution <- function(runoff, weights) {
  require_that(length(runoff) > 0 && all(is.finite(runoff)) &&
                 length(weights) > 0 && all(is.finite(weights) & weights >= 0) &&
                 abs(sum(weights) - 1) < 1e-12, "Invalid reference convolution")
  n <- length(runoff)
  out <- numeric(n + length(weights) - 1L)
  for (j in seq_along(weights)) {
    i <- seq_len(n) + j - 1L
    out[i] <- out[i] + runoff * weights[j]
  }
  pending <- if (length(out) > n) sum(out[(n + 1L):length(out)]) else 0
  routed <- out[seq_len(n)]
  require_that(abs(sum(runoff) - sum(routed) - pending) <=
                 1e-10 * max(1, sum(abs(runoff))), "Reference routing mass balance failed")
  # Survival convolution gives the remaining mass at every end boundary.
  # Independent of the observed outlet and the accumulated residual.
  storage <- numeric(n)
  if(length(weights)>1L) {
    survival <- rev(cumsum(rev(weights)))[-1L]
    for(j in seq_len(min(length(survival),n))) {
      i <- j:n
      storage[i] <- storage[i] + runoff[seq_along(i)]*survival[j]
    }
  }
  require_that(abs(tail(storage,1)-pending)<=1e-10*max(1,sum(abs(runoff))),
               "Inconsistent reference routing storage")
  list(routed = routed, pending_mm = pending, storage_mm = storage)
}

# Each predicted outlet series uses its OWN exported instantaneous runoff.
# Only when those inputs agree can a matched outlet difference be attributed
# solely to the two tail conventions. All series are compared at daily output
# precision: exported inflow and outflow are rounded to binary32. The mixed
# tolerance allows several float32 rounding units, not hydrologic differences.
routing_audit <- function(modern, legacy, delay, basin, id) {
  identical_values(modern$time, legacy$time, "routing audit timestamps")
  require_that(length(modern$time) > 1 && all(diff(modern$time) == 1),
               "Routing audit requires daily intervals")
  n <- length(modern$time)
  for (x in list(modern, legacy))
    require_that(length(x$q_instnt) == n && length(x$q_routed) == n &&
                   all(is.finite(c(x$q_instnt, x$q_routed))), "Missing routing trajectories")

  km <- gamma_kernel(delay, "modern")
  kl <- gamma_kernel(delay, "legacy")
  rm <- gamma_convolution(modern$q_instnt, km$weights)
  rl <- gamma_convolution(legacy$q_instnt, kl$weights)
  em <- modern$q_routed - rm$routed
  el <- legacy$q_routed - rl$routed
  observed <- modern$q_routed - legacy$q_routed
  predicted <- rm$routed - rl$routed
  error <- observed - predicted
  tolerance_m <- 5e-7 + 5e-7 * abs(rm$routed)
  tolerance_l <- 5e-7 + 5e-7 * abs(rl$routed)
  tolerance_delta <- tolerance_m + tolerance_l
  score <- function(x, tol) max(abs(x) / tol)
  rms <- function(x) sqrt(mean(x^2))
  scaled_m <- score(em, tolerance_m)
  scaled_l <- score(el, tolerance_l)
  scaled_delta <- score(error, tolerance_delta)
  passed <- max(scaled_m, scaled_l, scaled_delta) <= 1
  same_input <- identical(as.numeric(modern$q_instnt), as.numeric(legacy$q_instnt))
  resolved <- any(abs(observed) > tolerance_delta)
  explanation <- if (!passed) "UNEXPLAINED" else if (!same_input) "INPUTS_DIFFER" else
    if (!resolved) "WITHIN_OUTPUT_PRECISION" else "TAIL_TRUNCATION"
  data.frame(basin = basin, parameter_set = id, TIMEDELAY = delay,
             status = if (passed) "PASS" else "FAIL", explanation = explanation,
             q_instnt_identical = same_input,
             bins_modern = km$bins, bins_legacy = kl$bins,
             omitted_mass_modern = km$omitted_mass, omitted_mass_legacy = kl$omitted_mass,
             observed_delta_rmse = rms(observed), predicted_delta_rmse = rms(predicted),
             delta_error_rmse = rms(error), delta_error_max_abs = max(abs(error)),
             modern_error_max_abs = max(abs(em)), legacy_error_max_abs = max(abs(el)),
             modern_scaled_error = scaled_m, legacy_scaled_error = scaled_l,
             delta_scaled_error = scaled_delta,
             observed_delta_volume_mm = sum(observed),
             predicted_delta_volume_mm = sum(predicted),
             pending_modern_mm = rm$pending_mm, pending_legacy_mm = rl$pending_mm)
}
