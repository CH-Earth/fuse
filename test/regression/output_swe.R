#!/usr/bin/env Rscript
# Direct SWE and independent area-weighted band output, on the same time axis.
# Usage: Rscript test/regression/output_swe.R NEW_OUTPUT [--exe PATH]
here <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])))
source(file.path(here,"io.R"))
root <- dirname(dirname(here)); data_dir <- path(root,"test",basin,"lumped")
args <- commandArgs(TRUE)
stopifnot(length(args)==1L || (length(args)==3L && args[2]=="--exe"))
exe <- if(length(args)==3L) normalizePath(args[3],mustWork=TRUE) else path(root,"bin","fuse.exe")
out <- path.expand(args[1])
if(!dir.create(out,recursive=TRUE,showWarnings=FALSE)) stop("Need a NEW output directory")
out <- normalizePath(out)
cases <- json(path(here,"cases.json"))
run <- function(id,cfg,mode=0L,nosnow=FALSE) {
  w <- path(out,id); dir.create(w); prev <- setwd(w); on.exit(setwd(prev))
  on.exit(unlink(list.files(w,"_daymet_qobs_merged.*[.]nc$",full.names=TRUE)),add=TRUE)
  prepare(cfg,FALSE); ctl <- configure(cfg,FALSE)
  a <- lines(ctl)
  # Request both variables, not just a derived quantity from a different run.
  a <- sub('"swe_z"','"swe_tot",\n  "swe_z",\n  "snwacml_z",\n  "snwmelt_z"',a,fixed=TRUE)
  writeLines(a,ctl)
  set_physics_mode(ctl,mode)
  status <- system2(exe,c("-d",basin,"-c",ctl,"-m","def"),stdout="log",stderr="log",timeout=120)
  stopifnot(status==0,any(trimws(lines("log"))=="Done"))
  af <- with_nc(elev,function(d) getvar(d,"area_frac"))
  a <- with_nc(one(w,"runs_def[.]nc$"),function(d) {
    stopifnot(identical(vapply(d$var$swe_tot$dim,function(x)x$name,""),c("x","y","time")),
              identical(vapply(d$var$swe_z$dim,function(x)x$name,""),c("x","y","band","time")),
              d$var$swe_tot$units=="mm",d$var$swe_z$units=="mm",
              nc_state_timing(d)=="end_of_interval",
              identical(getvar(d,"time"),times(cfg)),
              identical(getvar(d,"time_bnds"),as.numeric(rbind(times(cfg)-.5,times(cfg)+.5))))
    direct <- getvar(d,"swe_tot"); band <- matrix(getvar(d,"swe_z"),nrow=length(af))
    list(time=getvar(d,"time"),direct=direct,band=band,weighted=as.numeric(crossprod(af,band)),
         accumulation=getvar(d,"snwacml_z"),melt=getvar(d,"snwmelt_z"))
  })
  stopifnot(all(is.finite(a$direct)),all(a$direct>=0))
  # Disabled snow has zero basin and band output, not undefined memory.
  if(nosnow) {
    stopifnot(all(a$direct==0),all(a$band==0),all(a$accumulation==0),all(a$melt==0))
    err <- 0
  } else {
    stopifnot(all(is.finite(a$band)),all(a$band>=0),max(a$direct)>1,
              any(diff(a$direct)>0),any(diff(a$direct)<0))
    err <- max(abs(a$direct-a$weighted))
    stopifnot(all(abs(a$direct-a$weighted)<=2^-23*pmax(1,abs(a$direct),abs(a$weighted))))
  }
  write.csv(data.frame(time=a$time,direct=a$direct,weighted=a$weighted),"swe.csv",row.names=FALSE)
  saveRDS(a,"daily.rds")
  data.frame(test=id,status="PASS",max_swe_mm=max(a$direct),max_abs_mm=err,detail="")
}
spec <- list(original=list(cfg=cases$anchor),differentiable=list(cfg=cases$power,mode=1L),
             no_snow_original=list(cfg=cases$pulse,nosnow=TRUE),
             no_snow_differentiable=list(cfg=cases$pulse,mode=1L,nosnow=TRUE))
rows <- lapply(names(spec),function(id) {
  row <- tryCatch(do.call(run,c(list(id=id),spec[[id]])),error=function(e)
    data.frame(test=id,status="FAIL",max_swe_mm=NA,max_abs_mm=NA,detail=conditionMessage(e)))
  cat(row$status,id,row$detail,"\n"); row
})
tab <- do.call(rbind,rows); write.csv(tab,path(out,"status.csv"),row.names=FALSE)
if(any(tab$status=="FAIL")) quit(status=1)
