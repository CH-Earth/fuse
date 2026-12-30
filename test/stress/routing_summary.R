# RT3: diagnostics use the evaluation window, except explicitly marked
# full-record balance, routing storage and solver quantities.
route_metrics <- function(m,mask) {
  d <- m$daily
  q <- d$q_routed[mask]
  w <- m$balance$kernel$weights
  lag <- (seq_along(w)-1)*d$dt_days[1]
  mu <- sum(lag*w)
  s <- m$balance$summary
  wb <- function(key) s$residual_mm[s$component==key & s$scope=="available"]
  # Isolate the horizon change using identical upstream runoff, including
  # warmup. Compare two double-precision convolutions to avoid output rounding.
  dt <- d$dt_days[1]
  old <- routing_kernel(m$parameters[["TIMEDELAY"]],"modern",dt,m$route)
  adaptive <- gamma_convolution(d$q_instnt*dt,old$weights)$routed/dt
  fixed <- m$balance$routing$routed/dt
  change <- (fixed-adaptive)[mask]
  c(scores(d$q_routed,d$q_obs,mask),
    adaptive_bins=old$bins,adaptive_peak_mm_day=max(adaptive[mask]),
    horizon_rmse_mm_day=sqrt(mean(change^2)),horizon_max_abs_mm_day=max(abs(change)),
    elapsed_s=m$elapsed,
    peak_mm_day=max(q),peak_day=which.max(q),
    setNames(quantile(q,c(.01,.05,.95,.99),names=FALSE),c("Q01","Q05","Q95","Q99")),
    bins=length(w),lag_mean_d=mu,lag_variance_d2=sum((lag-mu)^2*w),
    omitted_mass=m$balance$kernel$omitted_mass,pending_mm=m$audit$pending_mm,
    routing_residual_mm=wb("routing"),catchment_residual_mm=wb("catchment"),
    max_convolution_error=m$audit$error_max_abs,scaled_error=m$audit$scaled_error)
}

summarize_routes <- function(m,b,id,eval_time) {
  g <- m$gamma
  d <- g$daily
  mask <- d$time %in% eval_time
  stopifnot(sum(mask)==length(eval_time))
  delta <- m$lognormal$daily$q_routed[mask]-d$q_routed[mask]
  x <- route_metrics(g,mask)
  y <- route_metrics(m$lognormal,mask)
  label <- function(z,prefix) setNames(z,paste0(prefix,names(z)))
  s <- g$balance$summary
  land <- s[s$component=="land" & s$scope=="available",]
  delay <- g$parameters[["TIMEDELAY"]]
  data.frame(basin=b,parameter_set=id,upstream_identical=TRUE,
             delay_d=delay,delay_over_dt=delay/d$dt_days[1],
             observed_days=sum(mask & is.finite(d$q_obs)),evaluation_days=sum(mask),
             fallback_count=length(g$warnings),as.list(g$solver),
             land_residual_mm=land$residual_mm,land_max_abs_mm=land$max_abs_residual_mm,
             hydrograph_rmse_mm_day=sqrt(mean(delta^2)),max_abs_delta_mm_day=max(abs(delta)),
             as.list(label(x,"gamma_")),as.list(label(y,"lognormal_")),
             as.list(label(y-x,"delta_")),check.names=FALSE)
}

report_pairs <- function(basins,ids,out,stage) {
  jobs <- expand.grid(parameter_set=ids,basin=basins,stringsAsFactors=FALSE)
  paths <- file.path(out,"pairs",jobs$basin,sprintf("p%04d",jobs$parameter_set),"result.rds")
  if(!all(file.exists(paths))) stop("Incomplete run: ",sum(!file.exists(paths))," missing pairs")
  x <- do.call(rbind,lapply(paths,readRDS))
  stopifnot(all(c("basin","parameter_set","upstream_identical","gamma_scaled_error","lognormal_scaled_error") %in% names(x)),
            nrow(x)==nrow(jobs),all(x$parameter_set==jobs$parameter_set),all(x$basin==jobs$basin),
            all(x$upstream_identical),all(x$gamma_scaled_error<=1),all(x$lognormal_scaled_error<=1))
  dest <- make_dir(file.path(out,stage))
  write.csv(x,file.path(dest,"pairs.csv"),row.names=FALSE)
  horizon <- do.call(rbind,lapply(c("gamma","lognormal"),function(law) {
    v <- function(key) x[[paste0(law,"_",key)]]
    data.frame(law=law,pairs=nrow(x),min_bins=min(v("bins")),max_bins=max(v("bins")),
               median_rmse=median(v("horizon_rmse_mm_day")),
               max_change=max(v("horizon_max_abs_mm_day")),median_runtime_s=median(v("elapsed_s")))
  }))
  write.csv(horizon,file.path(dest,"horizon.csv"),row.names=FALSE)
  fields <- c("delta_KGE","delta_NSE","delta_peak_mm_day","delta_peak_day",
              "delta_Q01","delta_Q05","delta_Q95","delta_Q99","hydrograph_rmse_mm_day",
              "delta_pending_mm","delta_lag_mean_d","delta_lag_variance_d2")
  summarize <- function(z) {
    vals <- lapply(z[fields],function(v) {
      v <- v[is.finite(v)]
      c(n=length(v),median=median(v),p05=quantile(v,.05,names=FALSE),p95=quantile(v,.95,names=FALSE))
    })
    data.frame(pairs=nrow(z),fallback_pairs=sum(z$fallback_count>0),
               max_scaled_error=max(z$gamma_scaled_error,z$lognormal_scaled_error),
               as.list(unlist(vals)),check.names=FALSE)
  }
  by_group <- function(group,key) {
    rows <- split(x,group,drop=TRUE)
    data.frame(setNames(list(names(rows)),key),do.call(rbind,lapply(rows,summarize)),row.names=NULL)
  }
  write.csv(summarize(x),file.path(dest,"overall.csv"),row.names=FALSE)
  write.csv(by_group(x$basin,"basin"),file.path(dest,"basins.csv"),row.names=FALSE)
  ratio <- cut(x$delay_over_dt,c(0,.25,.5,1,2,3,4,5,Inf),include.lowest=TRUE)
  write.csv(by_group(ratio,"delay_over_dt"),file.path(dest,"delay.csv"),row.names=FALSE)
  pdf(file.path(dest,"routing.pdf"),width=10,height=7)
  on.exit(dev.off())
  par(mfrow=c(2,2),mar=c(4,4,3,1))
  for(key in fields) {
    v <- x[[key]]
    if(!any(is.finite(v))) {
      plot.new(); title(main=paste(key,"undefined"))
      next
    }
    boxplot(v~ratio,outline=FALSE,las=1,col="#88C6D5",border="#204864",
            xlab="Mean travel time / interval",ylab=key,cex.axis=.75,
            main=if(startsWith(key,"delta_")) "Lognormal minus gamma" else "Paired outlet rates")
    abline(h=0,lty=3)
  }
  cat("PASS:",nrow(x),"pairs,",2*nrow(x),"simulations. Report:",dest,"\n")
}
