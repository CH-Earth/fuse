#!/usr/bin/env Rscript
# Independent score oracle and end-to-end objective/replay tests, Task 2.6.
# Usage: Rscript test/regression/objective_metrics.R NEW_OUTPUT [--exe PATH]
here <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])))
source(file.path(here,"io.R"))
root <- dirname(dirname(here)); data_dir <- path(root,"test",basin,"lumped")
args <- commandArgs(TRUE)
stopifnot(length(args)==1L || (length(args)==3L && args[2]=="--exe"))
exe <- if(length(args)==3L) normalizePath(args[3],mustWork=TRUE) else path(root,"bin","fuse.exe")
out <- path.expand(args[1])
if(!dir.create(out,recursive=TRUE,showWarnings=FALSE)) stop("Need a NEW output directory")
out <- normalizePath(out)
cfg <- json(path(here,"cases.json"))$snowoff
near <- function(a,b) is.finite(a)&&is.finite(b)&&abs(a-b)<=2e-6*max(1,abs(b))
oracle <- function(o,s,t="1") {
  ok <- is.finite(o)&o!=-9999
  o <- o[ok]; s <- s[ok]
  eps <- mean(o)/100
  xform <- function(x) {
    if(t=="log") return(log(x+eps))
    if(t=="boxcox") return(4*(x^.25-1))
    p <- as.numeric(t)
    if(p<0) (x+eps)^p else x^p
  }
  o <- xform(o); s <- xform(s)
  d <- s-o
  r <- cor(o,s); beta <- mean(s)/mean(o)
  c(KGE=1-sqrt((r-1)^2+(sd(s)/sd(o)-1)^2+(beta-1)^2),
    KGEP=1-sqrt((r-1)^2+((sd(s)/mean(s))/(sd(o)/mean(o))-1)^2+(beta-1)^2),
    NSE=1-sum(d^2)/sum((o-mean(o))^2), MAE=mean(abs(d)), RMSE=sqrt(mean(d^2)))
}
run <- function(id,mode=0,t="1",metric="KGE",obs="normal",runmode="def",n=1,extra=character(),reject=NULL) {
  w <- path(out,id); dir.create(w); prev <- setwd(w); on.exit(setwd(prev))
  on.exit(unlink(list.files(w,"_daymet_qobs_merged.*[.]nc$",full.names=TRUE)),add=TRUE)
  prepare(cfg,FALSE); ctl <- configure(cfg,FALSE)
  if(obs!="normal") with_nc(one(w,"_daymet_qobs_merged[.]nc$"),function(d) {
    ix <- match(times(cfg),getvar(d,"time")); stopifnot(!anyNA(ix))
    z <- getvar(d,"runoff_obs")[ix]
    z <- switch(obs, missing=rep(-9999,180), constant=rep(2,180), single=c(2,rep(-9999,179)),
      zero=rep(0,180), gaps=replace(z,c(4,7,10),c(-9999,NaN,-9999)),
      infinity=replace(z,7,Inf), negative=replace(z,7,-2))
    if(obs=="infinity") {
      # R/ncdf4 rejects conversion of Inf to float. Use a double qobs
      # variable with the same axes and units to exercise the actual reader.
      allobs <- getvar(d,"runoff_obs"); allobs[ix] <- z
      v <- ncvar_def("qobs_double","mm day-1",d$var$runoff_obs$dim,-9999,prec="double")
      d <- ncvar_add(d,v); ncvar_put(d,"qobs_double",allobs)
    } else ncvar_put(d,"runoff_obs",z,c(1,ix[1]),c(1,180))
  },TRUE)
  a <- lines(ctl); if(obs=="infinity") a <- sub('qobs[[:space:]]*=.*','qobs = "qobs_double"',a)
  a <- sub("^transfo[[:space:]]*=.*",paste0('transfo = "',t,'"'),a)
  a <- sub("^metric[[:space:]]*=.*",paste0('metric = "',metric,'"'),a)
  if(runmode=="sce") a <- sub("^maxn[[:space:]]*=.*",paste("maxn =",n),a)
  writeLines(a,ctl)
  nu <- one(w,"Numerix.*[.]txt$"); writeLines(c(lines(nu),as.character(mode)),nu)
  st <- system2(exe,c("-d",basin,"-c",ctl,"-m",runmode,extra),stdout="log",stderr="log",timeout=120)
  log <- lines("log")
  if(!is.null(reject)) {
    if(st==0 || any(trimws(log)=="Done") || !any(grepl(reject,log,ignore.case=TRUE)))
      stop("Expected nonzero rejection: ",reject)
    return(NULL)
  }
  if(st!=0 || !any(trimws(log)=="Done")) stop("Run did not complete: ",id)
  f <- one(w,paste0("para_",runmode,"[.]nc$"))
  p <- with_nc(f,function(d) setNames(lapply(names(d$var),function(k)getvar(d,k)),names(d$var)))
  a <- if(runmode=="sce") NULL else with_nc(one(w,paste0("runs_",runmode,"[.]nc$")),function(d) {
    keys <- unique(c(names(d$var),names(Filter(function(x)isTRUE(x$create_dimvar),d$dim))))
    setNames(lapply(keys,function(k)ncvar_get(d,k,collapse_degen=FALSE,raw_datavals=TRUE)),keys)
  })
  saveRDS(list(output=a,parameters=p),"arrays.rds")
  list(output=a,parameters=p,file=f,log=log)
}
rows <- list()
check <- function(id,expr) {
  rows[[id]] <<- tryCatch({force(expr);data.frame(test=id,status="PASS",detail="")},
    error=function(e)data.frame(test=id,status="FAIL",detail=conditionMessage(e)))
  cat(rows[[id]]$status,id,rows[[id]]$detail,"\n")
}
for(mode in 0:1) {
  reference <- NULL
  for(m in c("KGE","KGEP","NSE","MAE","RMSE")) for(t in c("1","log","boxcox","0.5","-1")) {
    id <- paste(mode,m,t,sep="_")
    check(id,{
      x <- run(id,mode,t,m)
      if(is.null(reference)) reference <- x$output else stopifnot(identical(reference,x$output,num.eq=FALSE))
      o <- as.numeric(x$output$q_obs); s <- as.numeric(x$output$q_routed)
      raw <- oracle(o,s)
      want <- oracle(o,s,t)[[m]]
      p <- x$parameters
      stopifnot(near(p$metric_val,want),near(p$kge,raw["KGE"]),near(p$kgep,raw["KGEP"]),
        near(p$nash_sutt,raw["NSE"]),near(p$mae,raw["MAE"]),near(p$raw_rmse,raw["RMSE"]),
        near(p$log_rmse,oracle(o,s,"log")["RMSE"]))
      with_nc(x$file,function(d) {
        stopifnot(ncatt_get(d,0,"objective_version")$value=="fuse-v2-standard-1",
                  ncatt_get(d,0,"objective_metric")$value==m,ncatt_get(d,0,"objective_transform")$value==t)
      })
    })
  }
}
check("missing_mask",{
  x <- run("missing_mask",t="log",metric="RMSE",obs="gaps")
  o<-as.numeric(x$output$q_obs); s<-as.numeric(x$output$q_routed)
  stopifnot(sum(o==-9999)==3L,near(x$parameters$metric_val,oracle(o,s,"log")["RMSE"]))
})
check("no_observations_forward",{
  x<-run("no_observations_forward",metric="RMSE",obs="missing")
  stopifnot(all(is.nan(unlist(x$parameters[c("raw_rmse","log_rmse","mae","kge","kgep","nash_sutt","metric_val","qobs_mean","qsim_mean")]))))
})
check("constant_nse",{
  x<-run("constant_nse",metric="NSE",obs="constant")
  stopifnot(is.nan(x$parameters$metric_val),is.finite(x$parameters$raw_rmse))
})
check("single_mae",{
  x<-run("single_mae",metric="MAE",obs="single")
  stopifnot(near(x$parameters$metric_val,abs(as.numeric(x$output$q_routed)[1]-2)),is.nan(x$parameters$kge))
})
check("zero_log",{
  x<-run("zero_log",metric="RMSE",t="log",obs="zero")
  stopifnot(is.nan(x$parameters$metric_val),is.finite(x$parameters$raw_rmse))
})
for(m in c("MAE","RMSE")) check(paste0("no_obs_sce_",m),
  run(paste0("no_obs_sce_",m),metric=m,obs="missing",runmode="sce",reject="undefined calibration objective"))
check("constant_sce",run("constant_sce",metric="NSE",obs="constant",runmode="sce",reject="undefined calibration objective"))
check("negative_obs",run("negative_obs",obs="negative",reject="negative observed flow"))
check("infinity_obs",run("infinity_obs",obs="infinity",reject="nonfinite observed flow"))
check("bad_transform",run("bad_transform",t="not-a-transform",reject="invalid calibration.transfo"))
check("trailing_transform",run("trailing_transform",t="1 2",reject="invalid calibration.transfo"))
check("bad_metric",run("bad_metric",metric="foo",reject="invalid calibration.metric"))
check("sce_replay",{
  x<-run("sce_replay",mode=1,metric="RMSE",t="0.5",runmode="sce",n=4)
  stopifnot(sum(grepl("OBJ FUNC =",x$log,fixed=TRUE))==4L,all(is.finite(x$parameters$metric_val[1:4])))
  y<-run("sce_opt",mode=1,metric="RMSE",t="0.5",runmode="opt",extra=c("--sets",x$file))
  stopifnot(near(y$parameters$metric_val,min(x$parameters$metric_val[1:4])))
  # A saved missing or unwritten objective can never win minimization.
  f<-path(out,"modified_sce.nc"); copy_file(x$file,f)
  with_nc(f,function(d)ncvar_put(d,"metric_val",c(NaN,9.969209968386869e36,5,2,9.969209968386869e36)),TRUE)
  z<-run("filtered_opt",mode=1,metric="RMSE",t="0.5",runmode="opt",extra=c("--sets",f))
  stopifnot(any(grepl("Index of parameter set with best metric value = +4",z$log)))
  run("mismatched_opt",mode=1,metric="RMSE",t="1",runmode="opt",extra=c("--sets",f),reject="stored objective definition")
  with_nc(f,function(d)ncvar_put(d,"metric_val",rep(NaN,d$dim$par$len)),TRUE)
  run("invalid_opt",mode=1,metric="RMSE",t="0.5",runmode="opt",extra=c("--sets",f),reject="no valid stored objective")
})
tab<-do.call(rbind,rows); write.csv(tab,path(out,"status.csv"),row.names=FALSE)
if(any(tab$status=="FAIL")) quit(status=1)
