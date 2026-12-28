#!/usr/bin/env Rscript
# WB1: end-of-interval output, independently verify snow conservation and
# chunking. Optional pre-WB1 executable provides exact trajectory parity,
# including the last boundary via a one-interval-longer old trajectory.
# Usage: Rscript test/regression/output_timing.R NEW_OUTPUT --exe PATH [--before PATH]
here <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])))
source(file.path(here,"io.R"))
root <- dirname(dirname(here)); data_dir <- path(root,"test",basin,"lumped")
args <- commandArgs(TRUE)
stopifnot(length(args) %in% c(3L,5L),args[2]=="--exe")
exe <- normalizePath(args[3],mustWork=TRUE)
before <- NULL
if(length(args)==5L) {
  stopifnot(args[4]=="--before")
  before <- normalizePath(args[5],mustWork=TRUE)
  stopifnot(!identical(exe,before))
}
Sys.setenv(OMP_NUM_THREADS="1")
out <- path.expand(args[1])
if(!dir.create(out,recursive=TRUE,showWarnings=FALSE)) stop("Need a NEW output directory")
out <- normalizePath(out)
cases <- json(path(here,"cases.json"))
# Check alignment helpers independently of any solver or archive.
start <- "start_of_interval"; end <- "end_of_interval"
stopifnot(identical(state_overlap(4L,start,start),list(a=1:4,b=1:4)),
          identical(state_overlap(4L,end,end),list(a=1:4,b=1:4)),
          identical(state_overlap(4L,end,start),list(a=1:3,b=2:4)),
          identical(state_overlap(4L,start,end),list(a=2:4,b=1:3)),
          identical(balance_records(4L,end),2:4),
          identical(balance_records(4L,start),1:3))
diagnostics <- words("num_funcs numjacobian sub_accept sub_reject sub_noconv max_iterns")
shifted <- c(state_outputs,band_rates)
rate_vars <- words("ppt pet eff_ppt qsurf evap_1a evap_1b evap_1 evap_2 rchr2excs tens2free_1 oflow_1 tens2free_2 qintf_1 qperc_12 qbase_2 qbase_2a qbase_2b oflow_2 oflow_2a oflow_2b q_instnt q_routed q_obs snwacml_z snwmelt_z")
vars <- unique(c(fields,shifted,rate_vars))
all_arrays <- function(f) with_nc(f,function(d) {
  keys <- unique(c(names(d$var),names(Filter(function(x) isTRUE(x$create_dimvar),d$dim))))
  setNames(lapply(keys,function(k) ncvar_get(d,k,collapse_degen=FALSE,raw_datavals=TRUE)),keys)
})
# All requested state and rate variables have time as the last R dimension.
slice_time <- function(a,i) {
  d <- dim(a)
  stopifnot(length(d)>=1L,max(i)<=tail(d,1L))
  do.call("[",c(list(a),lapply(head(d,-1L),seq_len),list(i,drop=FALSE)))
}
exact <- function(a,b,label) {
  if(!identical(a,b,num.eq=FALSE)) stop("Not exactly equal: ",label)
}
run <- function(id,cfg,mode,n=0L,binary=exe,old=FALSE,extend=FALSE) {
  w <- path(out,id); dir.create(w); prev <- setwd(w); on.exit(setwd(prev))
  on.exit(unlink(list.files(w,"_daymet_qobs_merged.*[.]nc$",full.names=TRUE)),add=TRUE)
  cfg$chunk <- if(n>0L) n else NULL
  prepare(cfg,FALSE); ctl <- configure(cfg,FALSE)
  # Cold precipitation in first AND last simulated intervals. This means
  # neither an initial zero nor a missing final state can pass unnoticed.
  f <- one(".","_daymet_qobs_merged[.]nc$")
  with_nc(f,function(d) {
    ix <- match(times(cfg),getvar(d,"time")); stopifnot(!anyNA(ix))
    for(j in c(1L,180L)) {
      ncvar_put(d,"prcp",if(j==1L) 12 else 9,c(1,ix[j]),c(1,1))
      ncvar_put(d,"temp",-30,c(1,ix[j]),c(1,1))
    }
  },TRUE)
  a <- lines(ctl)
  i <- grep("^variables =",a); j <- min(which(a=="]" & seq_along(a)>i))
  a <- c(a[seq_len(i)],paste0('  "',vars,'"',c(rep(",",length(vars)-1L),"")),a[j:length(a)])
  if(extend) {
    # Keep evaluation period and all first 180 forcing records identical.
    stopifnot(sum(grepl('^date_end_sim.*"1987-06-30"$',a))==1L)
    a <- sub('^(date_end_sim[[:space:]]*=[[:space:]]*)"1987-06-30"$','\\1"1987-07-01"',a)
  }
  writeLines(a,ctl); set_physics_mode(ctl,mode)
  st <- system2(binary,c("-d",basin,"-c",ctl,"-m","def"),stdout="log",stderr="log",timeout=120)
  stopifnot(st==0,any(trimws(lines("log"))=="Done"))
  f <- one(".","runs_def[.]nc$")
  with_nc(f,function(d) {
    stopifnot(all(vars %in% names(d$var)),nc_state_timing(d)==
      (if(old) "start_of_interval" else "end_of_interval"))
    if(!old) for(k in rate_vars)
      stopifnot(identical(ncatt_get(d,k,"time_sampling")$value,"interval_rate"))
  })
  a <- all_arrays(f); p <- all_arrays(one(".","para_def[.]nc$"))
  nt <- 180L+as.integer(extend)
  when <- times(cfg)[1]+seq_len(nt)-1L
  exact(as.numeric(a$time),when,"time")
  exact(as.numeric(a$time_bnds),as.numeric(rbind(when-.5,when+.5)),"bounds")
  if(!old) {
    swe <- matrix(a$swe_z,ncol=nt)
    acc <- matrix(a$snwacml_z,ncol=nt)
    melt <- matrix(a$snwmelt_z,ncol=nt)
    stopifnot(all(is.finite(c(swe,acc,melt))),all(swe>=0),all(acc>=0),all(melt>=0),
              max(acc[,1])>0,max(acc[,nt])>0,max(melt)>0)
    # Known zero initial SWE and a daily interval. Float32 quantization
    # allowance scaled to the four terms in each independent band ledger.
    prev_swe <- cbind(0,swe[,-nt,drop=FALSE])
    residual <- swe-prev_swe-acc+melt
    bound <- 2^-23*pmax(1,abs(swe)+abs(prev_swe)+abs(acc)+abs(melt))
    stopifnot(all(abs(residual)<=bound))
    af <- with_nc(elev,function(d) getvar(d,"area_frac"))
    weighted <- as.numeric(crossprod(af,swe))
    direct <- as.numeric(a$swe_tot)
    stopifnot(all(abs(weighted-direct)<=2^-23*pmax(1,abs(weighted),abs(direct))))
    write.csv(data.frame(record=seq_len(nt),max_band_residual_mm=apply(abs(residual),2,max),
                         direct_swe_mm=direct,weighted_swe_mm=weighted),
              "snow_timing.csv",row.names=FALSE)
  }
  list(output=a,parameters=p)
}
spec <- list(original=list(cfg=cases$anchor,mode=0L),
             original_prms=list(cfg=cases$prms,mode=0L),
             differentiable=list(cfg=cases$power,mode=1L))
# Also test routing in the differentiable case, using established fixture.
spec$differentiable$cfg$tuple <- sub("no_routing","rout_gamma",spec$differentiable$cfg$tuple,fixed=TRUE)
rows <- list()
for(id in names(spec)) {
  rows[[id]] <- tryCatch({
    cfg <- spec[[id]]$cfg; mode <- spec[[id]]$mode
    ref <- run(paste0(id,"_full"),cfg,mode)
    # Check physical arrays and every parameter/statistic, including partial
    # final chunks. The six existing chunk-broadcast counters are not
    # per-interval quantities (see output_chunks.R).
    for(n in c(1L,7L,31L)) {
      cur <- run(paste0(id,"_chunk",n),cfg,mode,n)
      exact(names(cur$output),names(ref$output),"chunk inventory")
      for(k in setdiff(names(ref$output),diagnostics))
        exact(cur$output[[k]],ref$output[[k]],paste(id,n,k))
      exact(cur$parameters,ref$parameters,paste(id,n,"parameters/statistics"))
    }
    if(!is.null(before)) {
      old <- run(paste0(id,"_before"),cfg,mode,binary=before,old=TRUE)
      long <- run(paste0(id,"_before_extended"),cfg,mode,binary=before,old=TRUE,extend=TRUE)
      exact(names(old$output),names(ref$output),"old inventory")
      for(k in setdiff(names(ref$output),shifted))
        exact(ref$output[[k]],old$output[[k]],paste(id,"unshifted",k))
      exact(ref$parameters,old$parameters,paste(id,"parameters/statistics"))
      for(k in shifted) {
        # The extended old run supplies all 180 end states/rates. Verify
        # it agrees with the normal old run on its first 180 records too.
        exact(old$output[[k]],slice_time(long$output[[k]],1:180),paste(id,"extended prefix",k))
        exact(ref$output[[k]],slice_time(long$output[[k]],2:181),paste(id,"corrected",k))
      }
    }
    data.frame(test=id,status="PASS",before_checked=!is.null(before),detail="")
  },error=function(e) data.frame(test=id,status="FAIL",before_checked=!is.null(before),detail=conditionMessage(e)))
  cat(rows[[id]]$status,id,rows[[id]]$detail,"\n")
}
tab <- do.call(rbind,rows)
write.csv(tab,path(out,"status.csv"),row.names=FALSE)
if(any(tab$status=="FAIL")) quit(status=1)
