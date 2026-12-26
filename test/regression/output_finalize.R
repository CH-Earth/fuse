#!/usr/bin/env Rscript
# Time-series ownership: enabled/disabled trajectories, single and multiple
# SCE calls with the time-series request forced off by the existing policy.
# Usage: Rscript test/regression/output_finalize.R NEW_OUTPUT [--exe PATH]
here <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])))
source(file.path(here,"io.R"))
root <- dirname(dirname(here)); data_dir <- path(root,"test",basin,"lumped")
args <- commandArgs(TRUE)
stopifnot(length(args)==1L || (length(args)==3L && args[2]=="--exe"))
exe <- if(length(args)==3L) normalizePath(args[3],mustWork=TRUE) else path(root,"bin","fuse.exe")
out <- path.expand(args[1])
if(!dir.create(out,recursive=TRUE,showWarnings=FALSE)) stop("Need a NEW output directory")
out <- normalizePath(out)
cfg <- json(path(here,"cases.json"))$power
cfg$chunk <- 7
rows <- list()
run <- function(id,mode,runmode,write,n=1) {
  w <- path(out,id); dir.create(w); prev <- setwd(w); on.exit(setwd(prev))
  on.exit(unlink(list.files(w,"_daymet_qobs_merged.*[.]nc$",full.names=TRUE)),add=TRUE)
  prepare(cfg,FALSE); ctl <- configure(cfg,FALSE)
  a <- lines(ctl); a <- append(a,paste("write_timeseries =",tolower(as.character(write))),after=match("[output]",a))
  if(runmode=="sce") a <- sub("^maxn[[:space:]]*=.*",paste("maxn =",n),a)
  writeLines(a,ctl)
  nu <- one(w,"Numerix.*[.]txt$"); writeLines(c(lines(nu),as.character(mode)),nu)
  status <- system2(exe,c("-d",basin,"-c",ctl,"-m",runmode),stdout="log",stderr="log",timeout=120)
  log <- lines("log")
  done <- sum(trimws(log)=="Done"); callbacks <- sum(grepl("OBJ FUNC =",log,fixed=TRUE))
  f <- list.files(w,"_runs_.*[.]nc$",full.names=TRUE)
  write.csv(data.frame(exit_status=status,done=done,callbacks=callbacks,run_files=length(f)),"lifecycle.csv",row.names=FALSE)
  stopifnot(status==0,done==1L,callbacks==n)
  stopifnot(length(f)==as.integer(write && runmode=="def"))
  if(length(f)) with_nc(f,function(d) {
    stopifnot(identical(getvar(d,"time"),times(cfg)),
              identical(getvar(d,"time_bnds"),as.numeric(rbind(times(cfg)-.5,times(cfg)+.5))))
  })
  p <- with_nc(one(w,paste0("para_",runmode,"[.]nc$")),function(d) {
    x <- setNames(lapply(names(d$var),function(k) getvar(d,k)),names(d$var))
    stopifnot(length(x$metric_val)>=n,all(is.finite(x$metric_val[1:n])),
              all(abs(x$metric_val[1:n])<1e30),all(x$metric_val[1:n]!=-9999))
    x
  })
  saveRDS(p,"parameters.rds"); p
}
for(mode in 0:1) {
  label <- if(mode==0) "original" else "differentiable"
  result <- list()
  for(key in c("def_on","def_off","sce_one","sce_three")) {
    id <- paste(label,key,sep="_")
    result[[key]] <- tryCatch(run(id,mode,if(startsWith(key,"def")) "def" else "sce",
                                 key!="def_off",if(key=="sce_three") 3 else 1),error=function(e)e)
    rows[[id]] <- tryCatch({
      x <- result[[key]]
      if(inherits(x,"error")) stop(conditionMessage(x))
      if(key=="def_off") stopifnot(!inherits(result$def_on,"error"),identical(x,result$def_on,num.eq=FALSE))
      if(key=="sce_three") stopifnot(!inherits(result$sce_one,"error"),
        identical(x$metric_val[1],result$sce_one$metric_val[1],num.eq=FALSE))
      data.frame(test=id,status="PASS",detail=if(key=="def_off") "exact parameters and metrics; no trajectory" else "Done; expected file inventory and callbacks")
    },error=function(e)data.frame(test=id,status="FAIL",detail=conditionMessage(e)))
    cat(rows[[id]]$status,id,rows[[id]]$detail,"\n")
  }
}
# Inject an invalid forcing record after a successful first chunk.
# The driver must return nonzero, and the trajectory owner must close
# the partial output so the seven completed records remain readable.
for(mode in 0:1) {
  id <- paste(if(mode==0) "original" else "differentiable","invalid_forcing",sep="_")
  invalid <- function() {
    w <- path(out,id); dir.create(w); prev <- setwd(w); on.exit(setwd(prev))
    on.exit(unlink(list.files(w,"_daymet_qobs_merged.*[.]nc$",full.names=TRUE)),add=TRUE)
    prepare(cfg,FALSE); ctl <- configure(cfg,FALSE)
    nu <- one(w,"Numerix.*[.]txt$"); writeLines(c(lines(nu),as.character(mode)),nu)
    f <- one(w,"_daymet_qobs_merged[.]nc$")
    with_nc(f,function(d) {
      ix <- match(times(cfg)[9],getvar(d,"time")); stopifnot(!is.na(ix))
      ncvar_put(d,"prcp",-1,c(1,ix),c(1,1))
    },TRUE)
    st <- system2(exe,c("-d",basin,"-c",ctl,"-m","def"),stdout="log",stderr="log",timeout=120)
    log <- lines("log")
    write.csv(data.frame(exit_status=st,done=sum(trimws(log)=="Done")),"lifecycle.csv",row.names=FALSE)
    stopifnot(st!=0,!any(trimws(log)=="Done"),any(grepl("Negative precipitation",log,fixed=TRUE)))
    with_nc(one(w,"runs_def[.]nc$"),function(d) {
      stopifnot(identical(getvar(d,"time"),head(times(cfg),7)),
                identical(getvar(d,"time_bnds"),as.numeric(rbind(head(times(cfg),7)-.5,head(times(cfg),7)+.5))))
    })
    data.frame(test=id,status="PASS",detail="nonzero exit; completed chunk retained and readable")
  }
  rows[[id]] <- tryCatch(invalid(),error=function(e)data.frame(test=id,status="FAIL",detail=conditionMessage(e)))
  cat(rows[[id]]$status,id,rows[[id]]$detail,"\n")
}
tab <- do.call(rbind,rows); write.csv(tab,path(out,"status.csv"),row.names=FALSE)
if(any(tab$status=="FAIL")) quit(status=1)
