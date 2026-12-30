#!/usr/bin/env Rscript
# Exercise WB2 against real modern WB1 NetCDF outputs. Conservation defects
# are reported, not used to reject a successful land simulation. The tests
# assert independent bookkeeping, timing, runoff assembly and snow identities.
# Usage: Rscript test/regression/water_balance.R NEW_OUTPUT --exe PATH
here <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])))
source(file.path(here,"io.R"))
source(file.path(dirname(here),"stress","stress_helpers.R"))
source(file.path(dirname(here),"stress","diagnostics.R"))
root <- dirname(dirname(here)); data_dir <- path(root,"test",basin,"lumped")
args <- commandArgs(TRUE)
stopifnot(length(args)==3L,args[2]=="--exe")
exe <- normalizePath(args[3],mustWork=TRUE)
out <- path.expand(args[1])
if(!dir.create(out,recursive=TRUE,showWarnings=FALSE)) stop("Need a NEW output directory")
out <- normalizePath(out)
Sys.setenv(OMP_NUM_THREADS="1")
cases <- json(path(here,"cases.json"))
vars <- c("ppt","eff_ppt","watr_1","watr_2","swe_tot","evap_1","evap_2",
          "qsurf","oflow_1","qintf_1","qperc_12","qbase_2","oflow_2",
          "q_instnt","q_routed","swe_z","snwacml_z","snwmelt_z")
near <- function(a,b,tol=1e-9) stopifnot(length(a)==length(b),all(abs(a-b)<=tol))
run <- function(id,cfg,mode) {
  w <- path(out,id); dir.create(w); prev <- setwd(w); on.exit(setwd(prev))
  on.exit(unlink(list.files(w,"_daymet_qobs_merged.*[.]nc$",full.names=TRUE)),add=TRUE)
  prepare(cfg,FALSE); ctl <- configure(cfg,FALSE)
  a <- lines(ctl); i <- grep("^variables =",a); j <- min(which(a=="]" & seq_along(a)>i))
  a <- c(a[seq_len(i)],paste0('  "',vars,'"',c(rep(",",length(vars)-1L),"")),a[j:length(a)])
  writeLines(a,ctl); set_physics_mode(ctl,mode)
  st <- system2(exe,c("-d",basin,"-c",ctl,"-m","def"),stdout="log",stderr="log",timeout=120)
  stopifnot(st==0,any(trimws(lines("log"))=="Done"))
  bands <- with_nc(elev,function(d) list(w=getvar(d,"area_frac"),z=getvar(d,"mean_elev")))
  theta <- read_params(".")
  x <- with_nc(one(".","runs_def[.]nc$"),function(d) {
    n <- length(getvar(d,"time")); time <- getvar(d,"time")
    td <- matrix(getvar(d,"time_bnds"),nrow=2)
    stopifnot(identical(time,times(cfg)),identical(as.numeric(td),as.numeric(rbind(time-.5,time+.5))))
    vals <- setNames(lapply(setdiff(vars,c("swe_z","snwacml_z","snwmelt_z")),
                             function(k) getvar(d,k)),setdiff(vars,c("swe_z","snwacml_z","snwmelt_z")))
    vals$time <- time; vals$dt_days <- td[2,]-td[1,]
    vals$state_timing <- wb_timing(d,"modern",c("watr_1","watr_2","swe_tot","swe_z"))
    for(k in setdiff(vars,c("watr_1","watr_2","swe_tot","swe_z")))
      stopifnot(identical(ncatt_get(d,k,"time_sampling")$value,"interval_rate"))
    for(k in c("swe_z","snwacml_z","snwmelt_z"))
      vals[[k]] <- wb_bands(d,k,length(bands$w),n)
    vals
  })
  snow <- !grepl("no_snowmod",cfg$tuple,fixed=TRUE)
  routing <- strsplit(cfg$tuple," +")[[1]][7]
  b <- water_balance(x,theta,bands$w,bands$z,"modern",snow=snow,routing=routing,keep_steps=TRUE,
                     fixed_upper=if(mode==1) 5 else NULL)
  write.csv(b$summary,"water_balance.csv",row.names=FALSE)
  saveRDS(b$steps,"water_balance_steps.rds")
  ledger <- function(k) subset(b$steps,component==k)
  i <- ledger("soil")$record
  stopifnot(identical(i,2:length(x$time)),
            all(b$summary$intervals>0),all(is.finite(b$summary$residual_mm)))
  near(ledger("soil")$residual_mm,
       ledger("upper_soil")$residual_mm+ledger("lower_soil")$residual_mm+
       ledger("runoff_assembly")$residual_mm[i])
  near(ledger("land")$residual_mm,ledger("snow")$residual_mm+ledger("soil")$residual_mm)
  near(ledger("catchment")$residual_mm,ledger("land")$residual_mm+ledger("routing")$residual_mm[i])
  # Integration test values are Float32 outputs. These are fixture-specific
  # checks, not solver tolerance or acceptance thresholds for Century runs.
  stopifnot(max(abs(ledger("runoff_assembly")$residual_mm))<2e-4,
            max(abs(ledger("snow_band_weighted")$residual_mm))<2e-4,
            max(abs(ledger("swe_aggregation")$residual_mm))<2e-4)
  # Snow/soil/land/catchment residuals are intentionally not clamped or
  # forced to zero. Preserve any actual discrepancies for WB3.
  if(routing=="no_routing") stopifnot(all(b$routing$storage_mm==0),all(x$q_instnt==x$q_routed))
  else stopifnot(max(abs(x$q_routed-b$routing$routed))<=2e-5*max(1,max(abs(b$routing$routed))))
  data.frame(test=id,status="PASS",max_soil_mm=max(abs(ledger("soil")$residual_mm)),
             max_land_mm=max(abs(ledger("land")$residual_mm)),
             max_catchment_mm=max(abs(ledger("catchment")$residual_mm)),detail="")
}
spec <- list(original=list(cfg=cases$anchor,mode=0L),
             differentiable=list(cfg=cases$power,mode=1L),
             original_no_snow=list(cfg=cases$pulse,mode=0L),
             differentiable_no_snow=list(cfg=cases$pulse,mode=1L))
spec$differentiable$cfg$tuple <- sub("no_routing","rout_gamma",spec$differentiable$cfg$tuple,fixed=TRUE)
for (id in c("original","differentiable")) {
  model <- spec[[id]]
  model$cfg$tuple <- sub("rout_gamma","rout_lognm",model$cfg$tuple,fixed=TRUE)
  spec[[paste0(id,"_lognormal")]] <- model
}
rows <- lapply(names(spec),function(id) {
  row <- tryCatch(do.call(run,c(list(id=id),spec[[id]])),error=function(e)
    data.frame(test=id,status="FAIL",max_soil_mm=NA_real_,max_land_mm=NA_real_,
               max_catchment_mm=NA_real_,detail=conditionMessage(e)))
  cat(row$status,id,row$detail,"\n"); row
})
tab <- do.call(rbind,rows); write.csv(tab,path(out,"status.csv"),row.names=FALSE)
if(any(tab$status=="FAIL")) quit(status=1)
