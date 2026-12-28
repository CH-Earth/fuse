#!/usr/bin/env Rscript
# Task 2.6 transition gate: compare a native pre-2.6 paired run to a
# candidate paired run. Never replace the historical reference. The
# only allowed modern differences are KGE, KGEP and the selected KGE.
# Usage: Rscript test/regression/compare_objectives.R BEFORE AFTER NEW_CSV
here <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])))
source(file.path(here,"io.R"))
args <- commandArgs(TRUE); stopifnot(length(args)==3L,!file.exists(args[3]))
before <- normalizePath(args[1],mustWork=TRUE); after <- normalizePath(args[2],mustWork=TRUE)
cases <- json(path(before,"cases.json"))
stopifnot(identical(cases,json(path(after,"cases.json"))))
a <- read.csv(path(before,"status.csv"),stringsAsFactors=FALSE)
b <- read.csv(path(after,"status.csv"),stringsAsFactors=FALSE)
stopifnot(identical(a$run,b$run),!any(b$status=="FAIL"),
          identical(a$run[a$status=="XFAIL"],b$run[b$status=="XFAIL"]))
allparams <- function(w) with_nc(one(w,"para_def[.]nc$"),function(d) {
  setNames(lapply(names(d$var),function(k)ncvar_get(d,k,collapse_degen=FALSE,raw_datavals=TRUE)),names(d$var))
})
rows <- lapply(b$run,function(id) {
  wa <- path(before,id); wb <- path(after,id)
  old <- daily(wa); cur <- daily(wb)
  if(!identical(old,cur,num.eq=FALSE)) stop("Changed trajectory: ",id)
  pa <- allparams(wa); pb <- allparams(wb)
  stopifnot(identical(names(pa),names(pb)))
  diff <- names(pa)[!vapply(names(pa),function(k)identical(pa[[k]],pb[[k]],num.eq=FALSE),logical(1))]
  modern <- startsWith(id,"modern/")
  if(!modern && length(diff)) stop("Changed legacy parameters/statistics: ",id)
  if(modern) {
    if(any(!diff %in% c("kge","kgep","metric_val"))) stop("Unexpected parameter/statistic difference in ",id,": ",paste(diff,collapse=", "))
    k <- sub("_repeat$","",basename(id)); cfg <- cases[[k]]
    ix <- if(isTRUE(cfg$real)) 731:4413 else seq_along(cur$time)
    o <- cur$q_obs[ix]; s <- cur$q_routed[ix]
    ok <- o!=-9999 & is.finite(o)
    o<-o[ok]; s<-s[ok]
    stopifnot(length(o)>1,all(is.finite(s)))
    r<-cor(o,s); beta<-mean(s)/mean(o)
    kge<-1-sqrt((r-1)^2+(sd(s)/sd(o)-1)^2+(beta-1)^2)
    kgep<-1-sqrt((r-1)^2+((sd(s)/mean(s))/(sd(o)/mean(o))-1)^2+(beta-1)^2)
    nse<-1-sum((o-s)^2)/sum((o-mean(o))^2)
    near <- function(x,y) is.finite(x)&&is.finite(y)&&abs(x-y)<=2e-6*max(1,abs(y))
    stopifnot(near(pb$kge,kge),near(pb$kgep,kgep),near(pb$metric_val,kge),near(pb$nash_sutt,nse),
              near(pb$raw_rmse,sqrt(mean((o-s)^2))),near(pb$mae,mean(abs(o-s))))
  }
  data.frame(run=id,trajectory_exact=TRUE,changed=paste(diff,collapse=";"),status="PASS")
})
write.csv(do.call(rbind,rows),args[3],row.names=FALSE)
cat(length(rows),"pair comparisons passed; only explicitly verified modern score changes permitted\n")
