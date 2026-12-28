#!/usr/bin/env Rscript
# WB3b.4. Compare soil integrators at unchanged daily forcing boundaries.
here <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])))
source(file.path(here,"io.R"))
root <- dirname(dirname(here))
data_dir <- path(root,"test",basin,"lumped")
args <- commandArgs(TRUE)
stopifnot(length(args) %in% 3:4,args[2]=="--exe")
quick <- length(args)==4
if(quick) stopifnot(args[4]=="--quick")
exe <- normalizePath(args[3],mustWork=TRUE)
stopifnot(file.access(exe,1)==0)
if(!dir.create(args[1],recursive=TRUE)) stop("Specify a new output directory")
out <- normalizePath(args[1])
Sys.setenv(OMP_NUM_THREADS="1")
writeLines(c(exe,unname(tools::md5sum(exe)),system2(exe,"--version",stdout=TRUE),
             capture.output(sessionInfo())),path(out,"environment.txt"))
cases <- json(path(here,"cases.json"))
models <- list(storm=cases$power,pulse=cases$pulse,field=cases$field_power)
for(k in c("storm","field"))
  models[[k]]$tuple <- sub("no_routing","rout_gamma",models[[k]]$tuple,fixed=TRUE)
if(quick) models <- models["storm"]
steps <- 2^(0:if(quick) 3 else 6)
exponents <- if(quick) c(8,10,11) else c(5,6,7,8,9,10,11)
plan <- rbind(data.frame(id=paste0("BDF",exponents),n=NA,rtol=10^(-exponents),merit=NA),
              data.frame(id="native",n=1,rtol=NA,merit=1e-12),
              data.frame(id=paste0("BE",steps),n=steps,rtol=NA,merit=1e-20))
plan$atol <- plan$qatol <- plan$rtol*.01
write.csv(plan,path(out,"plan.csv"),row.names=FALSE)
targets <- words("watr_1 watr_2 qperc_12 qsurf evap_1 evap_2 qintf_1 qbase_2 oflow_1 oflow_2 q_instnt q_routed satarea")
run <- function(label,model,s) {
  w <- path(out,label,s$id)
  stopifnot(dir.create(w,recursive=TRUE))
  cat(label,s$id,"\n")
  prev <- setwd(w)
  on.exit(setwd(prev))
  on.exit(unlink(list.files(w,"_daymet_qobs_merged.*[.]nc$",full.names=TRUE)),add=TRUE)
  prepare(model,FALSE)
  ctl <- configure(model,FALSE)
  set_physics_mode(ctl,1L)
  cv <- is.na(s$n)
  backend <- if(cv) "cvodes" else "implicit_euler"
  settings <- if(cv) sprintf("cvodes_%s = %.1e",c("rtol","atol","qatol"),c(s$rtol,s$atol,s$qatol)) else
    c(sprintf("euler_substeps = %d",s$n),sprintf("err_iter_func = %.1e",s$merit),"err_iter_dx = 1.0e-12")
  writeLines(c(lines(ctl),"","[differentiable_solver]",sprintf('backend = "%s"',backend),settings),ctl)
  start <- proc.time()[3]
  status <- system2(exe,c("-d",basin,"-c",ctl,"-m","def"),stdout="log",stderr="log",timeout=600)
  sec <- unname(proc.time()[3]-start)
  log <- lines("log")
  if(status!=0 || !any(trimws(log)=="Done") || any(grepl("conservative fallback",log,fixed=TRUE)))
    stop("Failed or recovered solve. Inspect ",path(w,"log"))
  params <- read_params(w)
  v <- with_nc(one(w,"runs_def[.]nc$"),function(d) {
    attr0 <- function(k) ncatt_get(d,0,k)$value
    stopifnot(attr0("soil_solver")==backend,identical(getvar(d,"time"),times(model)))
    if(cv) {
      observed <- c(attr0("cvodes_rtol"),attr0("cvodes_atol_mm"),attr0("cvodes_qatol_mm"))
      stopifnot(length(observed)==3,all(abs(observed/c(s$rtol,s$atol,s$qatol)-1)<1e-12))
    } else stopifnot(attr0("euler_substeps")==s$n,params$mean_noconv==0,params$mean_accept==s$n)
    keys <- c(targets,"eff_ppt","ppt","pet","temp","swe_z","sub_accept")
    setNames(lapply(keys,function(k) getvar(d,k)),keys)
  })
  stopifnot(all(is.finite(unlist(v))),all(v$watr_1>=0),all(v$watr_2>=0),all(v$sub_accept>0))
  if(!cv) stopifnot(all(v$sub_accept==s$n))
  # Daily rates integrated over one day. Only endpoint pairs are observable.
  upper <- with(v,diff(watr_1)-(eff_ppt-qsurf-evap_1-qperc_12-qintf_1-oflow_1)[-1])
  lower <- with(v,diff(watr_2)-(qperc_12-evap_2-qbase_2-oflow_2)[-1])
  stats <- data.frame(scenario=label,s,days=length(v$watr_1),elapsed_s=sec,
    upper_max_mm=max(abs(upper)),lower_max_mm=max(abs(lower)),
    upper_sum_mm=sum(upper),lower_sum_mm=sum(lower),
    mean_rhs=params$mean_nfuncs,mean_jac=params$mean_njacob,mean_steps=params$mean_accept,
    mean_reject=params$mean_reject,mean_noconv=params$mean_noconv,max_iter=params$maxnum_iter)
  list(v=v,stats=stats,inputs=lines("inputs.md5"),theta=params[seq_len(match("AF",names(params)))])
}
all_runs <- list()
for(label in names(models)) {
  runs <- lapply(seq_len(nrow(plan)),function(i) run(label,models[[label]],plan[i,]))
  names(runs) <- plan$id
  all_runs[[label]] <- runs
  write.csv(do.call(rbind,lapply(runs,"[[","stats")),path(out,label,"runs.csv"),row.names=FALSE)
}

# Compare to the tightest BDF run only after checking its inputs. The
# penultimate run measures reference movement at the available precision.
metrics <- checks <- list()
primary <- c("watr_1","watr_2","q_instnt","q_routed","qperc_12")
for(label in names(all_runs)) {
  runs <- all_runs[[label]]
  ref <- runs$BDF11
  keep <- c("ppt","pet","temp","eff_ppt","swe_z")
  for(id in names(runs)) {
    r <- runs[[id]]
    stopifnot(identical(r$inputs,ref$inputs),identical(r$theta,ref$theta),
              identical(r$v[keep],ref$v[keep]))
  }
  for(k in targets) {
    x <- ref$v[[k]]
    delta <- vapply(runs,function(r) r$v[[k]]-x,numeric(length(x)))
    rmse <- sqrt(colMeans(delta^2))
    be <- paste0("BE",steps)
    ord <- rep(NA_real_,length(runs))
    names(ord) <- names(runs)
    e <- rmse[be]
    ratio <- head(e,-1)/tail(e,-1)
    ratio[!is.finite(ratio) | ratio<=0] <- NA_real_
    ord[be[-1]] <- log2(ratio)
    units <- if(k=="satarea") "fraction" else if(k %in% c("watr_1","watr_2")) "mm" else "mm/day"
    key <- paste(label,k)
    metrics[[key]] <- data.frame(scenario=label,variable=k,unit=units,id=names(runs),
      rmse=rmse,mean_error=colMeans(delta),max_abs=apply(abs(delta),2,max),
      order=ord,reference="BDF11",row.names=NULL)
    if(k %in% primary) {
      fine <- tail(be,1)
      p <- unname(ord[fine])
      shift <- unname(rmse["BDF10"])
      tight <- unname(rmse[fine])
      nonlinear <- sqrt(mean((runs$native$v[[k]]-runs$BE1$v[[k]])^2))
      checks[[key]] <- data.frame(scenario=label,variable=k,unit=units,
        daily_rmse=unname(e[1]),finest_n=max(steps),finest_rmse=tight,order=p,
        reference_shift=shift,default_bdf_rmse=unname(rmse["BDF8"]),newton_shift=nonlinear,
        pass=all(diff(e)<0) && is.finite(p) && p>.8 && p<1.2 && shift<.01*tight &&
          rmse["BDF8"]<.05*tight && nonlinear<.05*tight,row.names=NULL)
    }
  }
}
summary_table <- do.call(rbind,checks)
errors <- do.call(rbind,metrics)
work <- do.call(rbind,lapply(all_runs,function(z) do.call(rbind,lapply(z,"[[","stats"))))
write.csv(summary_table,path(out,"summary.csv"),row.names=FALSE)
write.csv(errors,path(out,"errors.csv"),row.names=FALSE)
write.csv(work,path(out,"work_balance.csv"),row.names=FALSE)
print(summary_table,digits=5,row.names=FALSE)
if(!quick) {
  # One row per fixture. Use a common first-order guide, anchored at BE1.
  pdf(path(out,"convergence.pdf"),width=11,height=8.5,useDingbats=FALSE)
  par(mfrow=c(length(models),3),mar=c(3.4,5.9,2.4,1),oma=c(2.5,1.7,5,1.7),
      mgp=c(2.1,.65,0),tcl=-.28,las=1,fg="#23394B",col.axis="#405566",col.main="#163950")
  titles <- c(storm="Storm and snowmelt",pulse="Rain pulse",field="Field forcing")
  labels <- c(watr_1="Upper storage",watr_2="Groundwater",q_routed="Routed runoff")
  for(label in names(models)) for(k in names(labels)) {
    a <- errors[errors$scenario==label & errors$variable==k & grepl("^BE",errors$id),]
    y <- a$rmse
    guide <- y[1]/steps
    plot(log2(steps),log2(y),type="n",axes=FALSE,ylim=range(log2(c(y,guide))),
      xlab="Soil steps per day",ylab="",
      main=paste(titles[label],labels[k],sep="  /  "),cex.main=1)
    mtext(paste0("RMSE (",a$unit[1],")"),side=2,line=4.1,las=0,cex=.75)
    axis(1,log2(steps),steps,cex.axis=.9)
    ticks <- seq(ceiling(min(log2(c(y,guide)))),floor(max(log2(y))),by=2)
    axis(2,ticks,format(signif(2^ticks,2),trim=TRUE),cex.axis=.85)
    abline(h=ticks,col="#E4EBEF")
    graphics::lines(log2(steps),log2(guide),col="#CC632B",lty=2,lwd=2)
    graphics::lines(log2(steps),log2(y),type="b",pch=16,col="#007675",lwd=2)
    legend("topright",legend=sprintf("Order %.3f",tail(a$order,1)),bty="n",text.col="#007675")
  }
  mtext("FUSE   /   Backward Euler convergence",outer=TRUE,side=3,line=1.9,cex=1.5,font=2,adj=0)
  mtext("Teal points show error relative to CVODES at rtol 1e-11. The dashed line shows first-order decay.",
        outer=TRUE,side=3,line=.25,adj=0)
  mtext("CAN_05BB001    |    Daily forcing    |    Order uses 32 and 64 steps per day    |    Both axes use base-2 logs",
        outer=TRUE,side=1,line=0,adj=0,cex=.85)
  dev.off()
}
# Bounds apply only to these daily Float32 fixtures. Preserve failed evidence.
if(!all(summary_table$pass) || any(work$upper_max_mm>1e-3 | work$lower_max_mm>1e-3))
  stop("Convergence or balance check failed. Inspect summary.csv and work_balance.csv")
writeLines("PASS",path(out,"status.txt"))
cat("PASS: WB3b.4 soil convergence\n")
