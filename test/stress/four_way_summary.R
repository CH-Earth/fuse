# Assemble one row per complete, routing-verified basin and parameter set.
# All differences are Euler minus CVODES. Costs are CVODES divided by Euler.
solver_pairs <- function(groups,runs,routing,comparison,variables,days) {
  key <- function(x) paste(x$basin,x$parameter_set,sep="/")
  keys <- key(groups)
  require_that(nrow(runs)==4L*length(keys) && all(key(runs) %in% keys) &&
               !anyDuplicated(runs[c("basin","parameter_set","implementation")]),
               "Incomplete quartet run table. Resume run.R to refresh CSV files.")
  matched_parameters <- if("parameters_equivalent" %in% names(groups))
    groups$parameters_equivalent else groups$parameters_identical
  ok <- groups$status=="QUARTET" & groups$time_identical & matched_parameters & groups$routing_passed
  ids <- keys[ok]
  require_that(nrow(comparison)==6L*length(ids) &&
               nrow(variables)==length(ids)*6L*(length(three_states)+1L+length(three_fluxes)),
               "Incomplete quartet comparisons. Resume run.R before analysis.")
  if(!length(ids)) return(data.frame())
  matched <- function(x) {
    i <- match(ids,key(x))
    require_that(!anyNA(i) && !anyDuplicated(key(x)),"Missing or duplicate matched records")
    x[i,,drop=FALSE]
  }
  for(k in four_members) {
    require_that(all(matched(runs[runs$implementation==k,])$status=="OK") &&
                 all(matched(routing[routing$implementation==k,])$status=="PASS"),"Invalid audited group")
  }
  for(pair in four_pairs) {
    tag <- paste(pair,collapse="_vs_")
    matched(comparison[comparison$comparison==tag,])
  }
  e <- matched(subset(runs,implementation=="differentiable"))
  b <- matched(subset(runs,implementation=="cvodes"))
  q <- matched(subset(comparison,comparison=="differentiable_vs_cvodes"))
  ratio <- function(x,y) ifelse(is.finite(x) & is.finite(y) & x>0 & y>0,x/y,NA_real_)
  ans <- data.frame(basin=e$basin,parameter_set=e$parameter_set,
    euler_fallback_intervals=round(days*e$mean_noconv),
    cvodes_nonlinear_failures=round(days*b$mean_noconv),
    cvodes_error_test_failures=round(days*b$mean_reject),
    euler_elapsed_s=e$elapsed_s,cvodes_elapsed_s=b$elapsed_s,
    runtime_ratio=ratio(b$elapsed_s,e$elapsed_s),rhs_ratio=ratio(b$mean_nfuncs,e$mean_nfuncs),
    cvodes_steps_per_day=b$mean_accept,delta_KGE=q$delta_KGE,delta_NSE=e$NSE-b$NSE,
    delta_bias=e$bias-b$bias,q_volume_difference_mm=q$q_volume_difference_mm,
    euler_max_soil_mm=e$max_soil_residual_mm,cvodes_max_soil_mm=b$max_soil_residual_mm)
  v <- subset(variables,comparison=="differentiable_vs_cvodes")
  for(k in c(three_states,"swe_tot",three_fluxes)) {
    a <- matched(v[v$variable==k,])
    ans[[paste0(k,"_rmse")]] <- a$rmse
  }
  ans
}

solver_summary <- function(x) {
  data.frame(quartets=nrow(x),finite_KGE=sum(is.finite(x$delta_KGE)),
    euler_fallback_runs=sum(x$euler_fallback_intervals>0),
    cvodes_nonlinear_failures=sum(x$cvodes_nonlinear_failures),
    cvodes_error_test_failures=sum(x$cvodes_error_test_failures),
    timed_pairs=sum(is.finite(x$runtime_ratio)),median_runtime_ratio=century_q(x$runtime_ratio),
    p95_runtime_ratio=century_q(x$runtime_ratio,.95),median_rhs_ratio=century_q(x$rhs_ratio),
    median_bdf_steps=century_q(x$cvodes_steps_per_day),
    median_delta_KGE=century_q(x$delta_KGE),median_abs_delta_KGE=century_q(abs(x$delta_KGE)),
    p95_abs_delta_KGE=century_q(abs(x$delta_KGE),.95),
    median_upper_rmse_mm=century_q(x$watr_1_rmse),median_lower_rmse_mm=century_q(x$watr_2_rmse),
    median_instant_rmse=century_q(x$q_instnt_rmse),median_routed_rmse=century_q(x$q_routed_rmse),
    p95_routed_rmse=century_q(x$q_routed_rmse,.95))
}

four_outputs <- function(groups,runs,routing,comparison,variables,days) {
  pairs <- solver_pairs(groups,runs,routing,comparison,variables,days)
  ans <- list(solver_pairs=pairs,failed_quartets=subset(groups,status!="QUARTET" | !routing_passed))
  if(nrow(pairs)) {
    clean <- subset(pairs,euler_fallback_intervals==0)
    ans$solver_summary <- rbind(cbind(scope="all_verified",solver_summary(pairs)),
                                cbind(scope="no_euler_fallback",solver_summary(clean)))
    ans$solver_basins <- do.call(rbind,lapply(split(pairs,pairs$basin),function(x)
      cbind(basin=x$basin[1],solver_summary(x))))
    ans$solver_worst <- head(pairs[order(-pairs$q_routed_rmse),],50)
    print(ans$solver_summary,row.names=FALSE)
  } else {
    ans$solver_summary <- ans$solver_basins <- ans$solver_worst <- data.frame()
  }
  ans
}
