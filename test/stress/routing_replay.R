# RT4 optional diagnostic. Use retained RT2 paired outputs, not new hillslope
# simulations. All delay perturbations hold the generated runoff series fixed.
replay_one <- function(d,mu,gamma,eval) {
  q <- d$q_instnt
  stopifnot(length(q)==length(eval),length(d$q_routed)==length(q),
            all(is.finite(q)),all(d$dt_days==1),sum(eval)>0)
  flow <- function(w) {
    # Causal convolution on the entire record, then select evaluation days.
    n <- length(w)
    as.numeric(stats::filter(c(numeric(n-1L),q),w,sides=1))[n-1L+seq_along(q)]
  }
  q999 <- quantile_rt(gamma)
  n <- ceiling(mu*q999)
  fixed_n <- ceiling(5*(1+max(steps))*max(quantile_rt(TRUE),quantile_rt(FALSE)))
  a <- kernel_rt(mu,seq_len(n),gamma,TRUE)
  f <- kernel_rt(mu,seq_len(fixed_n),gamma,TRUE)
  qa <- flow(a$w)
  scaled <- peak((qa-d$q_routed)/(5e-7+5e-7*abs(qa)))
  if(!is.finite(scaled) || scaled>1) stop("Saved RT2 outlet fails independent convolution")
  diff_q <- (flow(f$w)-qa)[eval]
  # Nearest support transition in the calibration domain. Both limits
  # correspond to the same hypothetical mean, not to separate catchments.
  k <- max(1L,min(floor(5*q999),round(mu*q999)))
  center <- k/q999
  left <- kernel_rt(center,seq_len(k),gamma)
  right <- kernel_rt(center,seq_len(k+1L),gamma)
  jump <- flow(right$w-c(left$w,0))[eval]
  data.frame(delay_d=mu,bins=n,fixed_bins=fixed_n,scaled_error=scaled,
             fixed_minus_adaptive_rmse=sqrt(mean(diff_q^2)),
             fixed_minus_adaptive_max_abs=peak(diff_q),
             adaptive_max_abs_dq=peak(flow(a$dw)[eval]),
             fixed_max_abs_dq=peak(flow(f$dw)[eval]),
             nearest_cutoff_d=center,distance_d=abs(mu-center),
             jump_max_abs=peak(jump),jump_rmse=sqrt(mean(jump^2)))
}

replay_rt <- function(rt2,basins,out) {
  sig <- readRDS(file.path(rt2,"routing_experiment.rds"))
  stopifnot(identical(sig$basins,basins),sig$ensemble$parameter_set[1]==1,
            identical(sig$routes,c(gamma="rout_gamma",lognormal="rout_lognm")))
  mu <- sig$ensemble$TIMEDELAY[1]
  stopifnot(is.finite(mu),mu>=.01,mu<=5)
  axis <- function(first,last) as.numeric(seq(as.Date(first),as.Date(last),by="day")-
                                           as.Date("1950-01-01"))+.5
  times <- axis(sig$dates[1],sig$dates[2])
  eval <- times %in% axis(sig$dates[3],sig$dates[4])
  rows <- lapply(basins,function(b) {
    path <- file.path(rt2,"pairs",b,"p0001")
    pair <- readRDS(file.path(path,"result.rds"))
    d <- readRDS(file.path(path,"daily.rds"))$daily
    stopifnot(pair$basin==b,pair$parameter_set==1,pair$upstream_identical,pair$delay_d==mu,
              identical(d$gamma$q_instnt,d$lognormal$q_instnt),
              identical(times,d$gamma$time),identical(times,d$lognormal$time))
    do.call(rbind,lapply(names(sig$routes),function(law)
      data.frame(basin=b,parameter_set=1L,law=law,replay_one(d[[law]],mu,law=="gamma",eval))))
  })
  x <- do.call(rbind,rows)
  stopifnot(nrow(x)==2*length(basins),all(is.finite(as.matrix(x[,-c(1,3)]))))
  save_table(x,out,"replay")
  summary <- do.call(rbind,lapply(split(x,x$law),function(z) {
    data.frame(law=z$law[1],basins=nrow(z),delay_d=mu,nearest_cutoff_d=z$nearest_cutoff_d[1],
               median_fixed_rmse=median(z$fixed_minus_adaptive_rmse),
               max_fixed_change=max(z$fixed_minus_adaptive_max_abs),
               median_max_jump=median(z$jump_max_abs),max_jump=max(z$jump_max_abs))
  }))
  save_table(summary,out,"summary")
  print(summary,row.names=FALSE)
  cat("PASS:",nrow(x),"retained RT2 member replays. Results in",out,"\n")
}
