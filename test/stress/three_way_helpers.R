# Common two-store configuration for the legacy, modern-original and
# modern-differentiable Century experiment. Keep the paired anchor unchanged.
three_members <- c("legacy","modern","differentiable")
three_comparisons <- list(c("modern","legacy"), c("differentiable","modern"),
                          c("differentiable","legacy"))
three_decisions <- c("multiplc_e","onestate_1","unlimpow_2","arno_x_vic",
                     "perc_w2sat","sequential","intflwnone","rout_gamma",
                     "temp_index","no_intrcep","topmodel_q")
# assign_par order, including the topographic-index parameters for unlimpow_2.
three_parameters <- c("RFERR_MLT","MBASE","MFMAX","MFMIN","PXTEMP","OPG","LAPSE",
                      "FRACTEN","MAXWATR_1","MAXWATR_2","BASERTE","LOGLAMB","TISHAPE",
                      "QB_POWR","PERCRTE","PERCEXP","AXV_BEXP","TIMEDELAY")
three_states <- c("watr_1","watr_2")
three_fluxes <- c("eff_ppt","satarea","evap_1","evap_2","qsurf","qintf_1","qperc_12",
                  "qbase_2","oflow_1","oflow_2","q_instnt","q_routed")
three_inactive <- c("qintf_1","evap_2","oflow_2")
three_labels <- c(legacy="Legacy",modern="Modern original",differentiable="Differentiable")
three_colors <- c(legacy="#5B6472",modern="#2475A4",differentiable="#D45B19")
three_lty <- c(legacy=2,modern=3,differentiable=1)

# Align states on physical boundaries, not row number. For a complete
# triplet the common state domain has N-1 boundaries; interval fluxes have N.
three_aligned <- function(daily, variable) {
  require_that(identical(names(daily),three_members), "Missing or unordered triplet")
  state <- variable %in% c(three_states,"swe_tot")
  stamp <- lapply(daily,function(d) {
    if (!state) return(d$time)
    require_that(d$state_timing %in% c("start_of_interval","end_of_interval"),
                 "Unknown state timing")
    d$time + (if(d$state_timing=="end_of_interval") 1 else -1)*d$dt_days/2
  })
  time <- sort(Reduce(intersect,stamp))
  n <- length(daily$legacy$time)
  require_that(length(time)==n-as.integer(state), "Unmatched triplet timestamps")
  values <- vapply(three_members,function(k) {
    require_that(length(daily[[k]][[variable]])==n, paste("Wrong variable length:",variable,k))
    daily[[k]][[variable]][match(time,stamp[[k]])]
  },numeric(length(time)))
  colnames(values) <- three_members
  require_that(all(is.finite(values)),paste("Nonfinite triplet variable:",variable))
  list(time=time,values=values,sampling=if(state) "boundary" else "interval")
}

three_variable_metrics <- function(daily, basin, id) {
  do.call(rbind,lapply(c(three_states,"swe_tot",three_fluxes),function(variable) {
    a <- three_aligned(daily,variable)
    do.call(rbind,lapply(three_comparisons,function(pair) {
      delta <- a$values[,pair[1]]-a$values[,pair[2]]
      k <- which.max(abs(delta))
      # Only true flux rates have a meaningful integrated depth.
      volume <- if(a$sampling=="interval" && variable!="satarea")
        sum(delta*daily$legacy$dt_days) else NA_real_
      data.frame(basin=basin,parameter_set=id,comparison=paste(pair,collapse="_vs_"),
                 implementation=pair[1],reference=pair[2],variable=variable,
                 sampling=a$sampling,compared_records=length(delta),
                 rmse=sqrt(mean(delta^2)),mae=mean(abs(delta)),max_abs=max(abs(delta)),
                 mean_difference=mean(delta),volume_difference_mm=volume,
                 worst_time_days=a$time[k],
                 worst_day=as.character(as.Date(floor(a$time[k]),origin="1950-01-01")))
    }))
  }))
}

three_routing <- function(d, balance, implementation, basin, id) {
  reference <- balance$routing$routed/d$dt_days
  error <- d$q_routed-reference
  scaled <- max(abs(error)/(5e-7+5e-7*abs(reference)))
  data.frame(basin=basin,parameter_set=id,implementation=implementation,
             status=if(scaled<=1) "PASS" else "FAIL",
             error_max_abs=max(abs(error)),scaled_error=scaled,
             pending_mm=balance$routing$pending_mm,bins=balance$kernel$bins)
}

three_kge_components <- function(q,obs,mask) {
  ok <- mask & is.finite(q) & is.finite(obs)
  a <- q[ok]; b <- obs[ok]
  if(length(b)<2L || sd(b)==0 || mean(b)==0)
    return(c(KGE_r=NA_real_,KGE_alpha=NA_real_,KGE_beta=NA_real_))
  c(KGE_r=if(sd(a)>0) cor(a,b) else NA_real_,KGE_alpha=sd(a)/sd(b),KGE_beta=mean(a)/mean(b))
}

summarize_three_way <- function(members, basin, id, config) {
  require_that(identical(names(members),three_members), "Wrong triplet members")
  balances <- setNames(lapply(three_members,function(k) {
    m <- members[[k]]
    if(m$status!="OK") return(NULL)
    d <- m$daily
    water_balance(d,m$parameters,d$weights,d$elevation,output_convention(k),
                  keep_steps=id<=config$keep_trajectories,
                  fixed_upper=if(k %in% c("differentiable","cvodes")) 5 else NULL)
  }),three_members)
  runs <- do.call(rbind,lapply(three_members,function(k) {
    m <- members[[k]]
    r <- summarize_member(m,basin,id,k,config,balances[[k]])
    r[c("KGE_r","KGE_alpha","KGE_beta","min_upper_mm","min_lower_mm",
        "max_upper_excess_mm","max_et_excess_mm_day")] <- NA_real_
    if(m$status=="OK") {
      d <- m$daily
      r[names(three_kge_components(d$q_routed,d$q_obs,d$time %in% config$eval_time))] <-
        as.list(three_kge_components(d$q_routed,d$q_obs,d$time %in% config$eval_time))
      r$min_upper_mm <- min(d$watr_1); r$min_lower_mm <- min(d$watr_2)
      r$max_upper_excess_mm <- max(0,d$watr_1-m$parameters[["MAXWATR_1"]])
      r$max_et_excess_mm_day <- max(0,d$evap_1+d$evap_2-d$pet)
    }
    r
  }))
  water <- do.call(rbind,lapply(three_members,function(k) {
    b <- balances[[k]]
    if(is.null(b)) return(NULL)
    data.frame(basin=basin,parameter_set=id,implementation=k,
               state_timing=members[[k]]$daily$state_timing,b$summary)
  }))
  routing <- do.call(rbind,lapply(three_members,function(k) {
    if(is.null(balances[[k]])) return(NULL)
    three_routing(members[[k]]$daily,balances[[k]],k,basin,id)
  }))
  success <- all(runs$status=="OK")
  triplet <- data.frame(basin=basin,parameter_set=id,status=if(success) "TRIPLET" else "FAILED",
                       legacy_status=members$legacy$status,modern_status=members$modern$status,
                       differentiable_status=members$differentiable$status,
                       time_identical=FALSE,parameters_identical=FALSE)
  if("cvodes" %in% three_members) {
    triplet$cvodes_status <- members$cvodes$status
    runs$backend <- c("legacy","original","implicit_euler","cvodes")
    if(success) {
      # CVODES integrates the constant effective input by quadrature.
      # Allow rounding in the single-precision daily output.
      e <- members$differentiable$daily$eff_ppt
      b <- members$cvodes$daily$eff_ppt
      require_that(length(e)>0 && length(e)==length(b) &&
                   all(is.finite(e) & is.finite(b) & abs(e-b)<=2e-7*pmax(1,abs(e))),
                   "Euler and CVODES effective precipitation differ")
      for(field in c("swe_tot","swe_z","snwacml_z","snwmelt_z"))
        identical_values(members$differentiable$daily[[field]],members$cvodes$daily[[field]],
                         paste("Euler and CVODES snow or forcing",field))
      triplet$status <- "QUARTET"
    }
  }
  comparisons <- variables <- NULL
  if(success) {
    daily <- lapply(members,function(m) m$daily)
    for(k in setdiff(three_members,"legacy")) {
      identical_values(daily[[k]]$time,daily$legacy$time,"triplet actual timestamps")
      require_that(daily[[k]]$state_timing=="end_of_interval" &&
                     daily$legacy$state_timing=="start_of_interval","Wrong triplet state timing")
      if(!is.null(config$direct)) {
        expected <- direct_vector(members$legacy$parameters,config$direct$rates[[id]])
        require_that(identical(names(members[[k]]$parameters),names(expected)) &&
                     identical(as.numeric(members[[k]]$parameters),as.numeric(expected)),
                     paste("Non-equivalent direct parameter vector:",k))
        next
      }
      require_that(identical(names(members[[k]]$parameters),names(members$legacy$parameters)),
                   "Triplet parameter names differ")
      identical_values(members[[k]]$parameters,members$legacy$parameters,"triplet effective parameters")
    }
    triplet$time_identical <- TRUE
    triplet$parameters_identical <- is.null(config$direct)
    variables <- three_variable_metrics(daily,basin,id)
    comparisons <- do.call(rbind,lapply(three_comparisons,function(pair) {
      tag <- paste(pair,collapse="_vs_")
      q <- variables[variables$comparison==tag & variables$variable=="q_routed",]
      m <- runs[runs$implementation==pair[1],]; l <- runs[runs$implementation==pair[2],]
      data.frame(basin=basin,parameter_set=id,comparison=tag,implementation=pair[1],reference=pair[2],
                 KGE=m$KGE,KGE_reference=l$KGE,delta_KGE=m$KGE-l$KGE,
                 q_rmse=q$rmse,q_max_abs=q$max_abs,q_volume_difference_mm=q$volume_difference_mm)
    }))
  }
  if(!is.null(config$direct)) triplet$parameters_equivalent <- success
  list(triplet=triplet,runs=runs,comparisons=comparisons,variables=variables,routing=routing,
       water_balance=water,steps=lapply(balances,function(b) if(is.null(b)) NULL else b$steps))
}

finish_three_way <- function(folder, members, basin, id, config) {
  report <- summarize_three_way(members,basin,id,config)
  success <- report$triplet$status %in% c("TRIPLET","QUARTET")
  routing_ok <- !is.null(report$routing) && nrow(report$routing)==length(three_members) && all(report$routing$status=="PASS")
  # For wide experiments retain the anchor and any differentiable
  # fallback member, even when its execution/routing contracts pass.
  fallback <- isTRUE(config$retain_fallback_trajectories) &&
    any(report$runs$implementation=="differentiable" & report$runs$status=="OK" &
        is.finite(report$runs$mean_noconv) & report$runs$mean_noconv>0)
  keep <- !success || !routing_ok || fallback || id<=config$keep_trajectories ||
          file.exists(file.path(folder,"daily.rds"))
  if(success) {
    if(keep) {
      saveRDS(lapply(members,function(m) m$daily),file.path(folder,"daily.rds"))
      if(id<=config$keep_trajectories) saveRDS(report$steps,file.path(folder,"water_balance_steps.rds"))
    }
    saveRDS(lapply(members,function(m) m$parameters),file.path(folder,"parameters.rds"))
  }
  if(isTRUE(config$four_way)) {
    report$quartet <- report$triplet
    report$triplet <- NULL
    report$quartet$routing_passed <- routing_ok
    if(!routing_ok) report$variables <- report$comparisons <- NULL
  }
  report$steps <- NULL
  temp <- tempfile(tmpdir=folder)
  saveRDS(report,temp)
  require_that(file.rename(temp,file.path(folder,"result.rds")),"Cannot save triplet result")
  if(!keep) for(m in members)
    unlink(list.files(m$directory,"runs_(pre|idx)[.]nc$",full.names=TRUE))
  report
}
