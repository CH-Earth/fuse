#!/usr/bin/env Rscript
# Compare complete raw NetCDF arrays and parameter/statistic records for
# unchunked and chunked trajectories, including time bounds and snow/routing.
# Usage: Rscript test/regression/output_chunks.R NEW_OUTPUT [--exe PATH]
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
diagnostics <- words("num_funcs numjacobian sub_accept sub_reject sub_noconv max_iterns")
arrays <- function(f) with_nc(f,function(d) {
  keys <- unique(c(names(d$var),names(Filter(function(x) isTRUE(x$create_dimvar),d$dim))))
  setNames(lapply(keys,function(k) ncvar_get(d,k,collapse_degen=FALSE,raw_datavals=TRUE)),keys)
})
run <- function(id,cfg,mode,n) {
  w <- path(out,id); dir.create(w); prev <- setwd(w); on.exit(setwd(prev))
  on.exit(unlink(list.files(w,"_daymet_qobs_merged.*[.]nc$",full.names=TRUE)),add=TRUE)
  cfg$chunk <- if(n>0) n else NULL
  prepare(cfg,FALSE); ctl <- configure(cfg,FALSE)
  a <- lines(ctl); a <- sub('"swe_z"','"swe_tot",\n  "swe_z"',a,fixed=TRUE)
  writeLines(a,ctl)
  nu <- one(w,"Numerix.*[.]txt$"); writeLines(c(lines(nu),as.character(mode)),nu)
  status <- system2(exe,c("-d",basin,"-c",ctl,"-m","def"),stdout="log",stderr="log",timeout=120)
  stopifnot(status==0,any(trimws(lines("log"))=="Done"))
  f <- one(w,"runs_def[.]nc$")
  a <- arrays(f); p <- arrays(one(w,"para_def[.]nc$"))
  valid <- sum(is.finite(a$time)&abs(a$time)<1e30)
  write.csv(data.frame(records=length(a$time),valid_dates=valid),"records.csv",row.names=FALSE)
  stopifnot(identical(as.numeric(a$time),times(cfg)),
            identical(as.numeric(a$time_bnds),as.numeric(rbind(times(cfg)-.5,times(cfg)+.5))))
  stopifnot(max(a$swe_tot)>1,any(diff(as.numeric(a$swe_tot))>0),any(diff(as.numeric(a$swe_tot))<0),
            !identical(a$q_instnt,a$q_routed))
  saveRDS(list(output=a,parameters=p),"arrays.rds")
  list(output=a,parameters=p)
}
rows <- list()
for(mode in 0:1) {
  # Exercise hillslope routing in both modes.
  cfg <- if(mode==0) cases$anchor else cases$power
  cfg$tuple <- sub("no_routing","rout_gamma",cfg$tuple,fixed=TRUE)
  result <- list()
  for(n in c(0,1,7,31)) {
    id <- paste(if(mode==0) "original" else "differentiable",if(n==0) "full" else n,sep="_")
    result[[as.character(n)]] <- tryCatch(run(id,cfg,mode,n),error=function(e)e)
  }
  for(n in c(0,1,7,31)) {
    id <- paste(if(mode==0) "original" else "differentiable",if(n==0) "full" else n,sep="_")
    cur <- result[[as.character(n)]]; ref <- result[["0"]]; single <- result[["1"]]
    rows[[id]] <- tryCatch({
      if(inherits(cur,"error")) stop(conditionMessage(cur))
      if(n>0) {
        if(inherits(ref,"error")||inherits(single,"error")) stop("missing full or one-step control")
        stopifnot(identical(names(cur$output),names(ref$output)),
                  identical(cur$parameters,ref$parameters,num.eq=FALSE))
        keys <- setdiff(names(ref$output),diagnostics)
        for(k in keys) if(!identical(cur$output[[k]],ref$output[[k]],num.eq=FALSE)) stop("changed ",k)
        nt <- length(times(cfg)); ix <- pmin(ceiling(seq_len(nt)/n)*n,nt)
        for(k in diagnostics) {
          stopifnot(identical(as.numeric(cur$output[[k]]),as.numeric(single$output[[k]])[ix],num.eq=FALSE),
                    identical(as.numeric(ref$output[[k]]),rep(tail(as.numeric(single$output[[k]]),1),nt),num.eq=FALSE))
        }
      }
      data.frame(test=id,status="PASS",records=length(cur$output$time),detail=if(n>0) "exact physical arrays and parameter/statistics; verified diagnostic broadcast" else "complete reference")
    },error=function(e)data.frame(test=id,status="FAIL",records=NA_integer_,detail=conditionMessage(e)))
    cat(rows[[id]]$status,id,rows[[id]]$detail,"\n")
  }
}
tab <- do.call(rbind,rows); write.csv(tab,path(out,"status.csv"),row.names=FALSE)
if(any(tab$status=="FAIL")) quit(status=1)
