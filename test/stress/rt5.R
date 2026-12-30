#!/usr/bin/env Rscript
# Exercise native differentiable routing on both the RT4 grid and its former jumps.
here <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])))
source(file.path(here,"routing_sensitivity.R"))
build <- Sys.getenv("FUSE_BUILD",file.path(dirname(dirname(here)),"cmake-build"))
exe <- normalizePath(file.path(build,"rt-bin","routing_audit"),mustWork=TRUE)
args <- commandArgs(TRUE)
if(length(args)!=1 || !args %in% c("smoke","full")) stop("Usage: Rscript test/stress/rt5.R smoke|full")
quick <- args=="smoke"
out <- file.path(build,if(quick) "rt5-smoke" else "rt5")
dir.create(out,recursive=TRUE,showWarnings=FALSE)

probe <- function(mu,gamma,dt,upper,rel) {
  probes <- as.vector(outer(c(1,as.vector(rbind(1-rel,1+rel))),mu))
  with_native(exe,gamma,dt,probes,function(take) {
    rows <- lapply(mu,function(m) {
      center <- take()
      ref <- kernel_rt(m,dt*seq_len(center$n),gamma,TRUE)
      a <- t(vapply(rel,function(h) {
        left <- take()
        right <- take()
        c(max(center$forward,left$forward,right$forward),fd_stats(left,right,m*h,ref),
          left$n,right$n)
      },numeric(7)))
      data.frame(delay_d=m,bins=center$n,relative_step=rel,forward=a[,1],
                 fd_dw=a[,2],fd_dq=a[,3],error_dw=a[,4],error_dq=a[,5],crossed=a[,6]!=a[,7])
    })
    z <- do.call(rbind,rows)
    stopifnot(!any(z$crossed))
    check_fd(z)
    z
  },upper=upper)
}

results <- list()
for(gamma in c(TRUE,FALSE)) for(dt in c(1,1/2,1/4,1/8,1/24,1/96)) {
  law <- if(gamma) "gamma" else "lognormal"
  q <- quantile_rt(gamma)
  cuts <- seq.int(ceiling(.01*q/dt),floor(5*q/dt))*dt/q
  if(quick) cuts <- cuts[c(1,ceiling(length(cuts)/2),length(cuts))]
  grid <- exp(seq(log(.01),log(5),length.out=if(quick) 15 else 1000))
  for(group in c("grid","cutoff","changed_bound")) {
    mu <- switch(group,grid=grid,cutoff=cuts,changed_bound=c(.01,1,2.5))
    upper <- if(group=="changed_bound") 2.5 else 5
    rel <- if(group=="cutoff") 1e-5 else steps
    pieces <- split(mu,ceiling(seq_along(mu)/120))
    z <- do.call(rbind,lapply(pieces,probe,gamma=gamma,dt=dt,upper=upper,rel=rel))
    stopifnot(length(unique(z$bins))==1,nrow(z)==length(mu)*length(rel))
    results[[length(results)+1]] <- data.frame(law=law,dt_minutes=round(dt*1440),
                                               group=group,upper_d=upper,z)
    cat("PASS",law,dt*1440,"min",group,length(mu),"means",z$bins[1],"bins\n")
  }
}
x <- do.call(rbind,results)
s <- aggregate(cbind(forward,error_dw,error_dq)~law+dt_minutes+group+bins+relative_step,x,max)
write.csv(x,file.path(out,"probes.csv"),row.names=FALSE)
write.csv(s,file.path(out,"summary.csv"),row.names=FALSE)
cat("PASS",nrow(x),"fixed-support derivative checks in",out,"\n")
