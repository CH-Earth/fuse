#!/usr/bin/env Rscript
# WB3a: real FUSE dry-down, no forcing input, no snow or routing.
# Default verifies the historical defect; --require-conservation verifies
# the same physical ledgers against zero instead (expected to fail on WB3a).
# Usage: Rscript test/regression/storage_floor.R NEW_OUTPUT --exe PATH [--require-conservation]
here <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])))
source(file.path(here,"io.R"))
source(file.path(dirname(here),"stress","stress_helpers.R"))
source(file.path(dirname(here),"stress","diagnostics.R"))
root <- dirname(dirname(here)); data_dir <- path(root,"test",basin,"lumped")
args <- commandArgs(TRUE)
stopifnot(length(args) %in% c(3L,4L),args[2]=="--exe")
strict <- length(args)==4L
if(strict) stopifnot(args[4]=="--require-conservation")
exe <- normalizePath(args[3],mustWork=TRUE)
out <- path.expand(args[1])
if(!dir.create(out,recursive=TRUE,showWarnings=FALSE)) stop("Need a NEW output directory")
out <- normalizePath(out)
Sys.setenv(OMP_NUM_THREADS="1")

cases <- json(path(here,"cases.json"))
base <- c(MAXWATR_1=200,MAXWATR_2=4000,FRACTEN=.2,PERCRTE=.1,PERCEXP=20,RFERR_MLT=1)
parallel <- cases$anchor
parallel$tuple <- sub("rout_gamma","no_routing",parallel$tuple,fixed=TRUE)
parallel$tuple <- sub("temp_index","no_snowmod",parallel$tuple,fixed=TRUE)
parallel$params <- as.list(c(base,FPRIMQB=.4,PERCFRAC=.2,QBRATE_2A=.2,QBRATE_2B=.24))
single <- cases$power
single$tuple <- sub("unlimpow_2","unlimfrc_2",single$tuple,fixed=TRUE)
single$tuple <- sub("temp_index","no_snowmod",single$tuple,fixed=TRUE)
single$params <- as.list(c(base,QB_PRMS=.24))
parallel$dry <- single$dry <- TRUE

common_vars <- c("ppt","pet","eff_ppt","watr_1","watr_2","swe_tot","evap_1","evap_2",
                 "qsurf","oflow_1","qintf_1","qperc_12","qbase_2","oflow_2",
                 "q_instnt","q_routed")
parallel_vars <- c("tens_2","free_2a","free_2b","tens2free_2",
                   "qbase_2a","qbase_2b","oflow_2a","oflow_2b")
fmin <- 1e-6  # historical full-step floor, not a proposed physical bound

check <- function(ok,msg) if(!isTRUE(ok)) stop(msg,call.=FALSE)
run <- function(id,cfg,is_parallel) {
  w <- path(out,id); dir.create(w); prev <- setwd(w); on.exit(setwd(prev))
  on.exit(unlink(list.files(w,"_daymet_qobs_merged.*[.]nc$",full.names=TRUE)),add=TRUE)
  vars <- c(common_vars,if(is_parallel) parallel_vars)
  prepare(cfg,FALSE); ctl <- configure(cfg,FALSE)
  a <- lines(ctl); i <- grep("^variables =",a); j <- min(which(a=="]" & seq_along(a)>i))
  a <- c(a[seq_len(i)],paste0('  "',vars,'"',c(rep(",",length(vars)-1L),"")),a[j:length(a)])
  writeLines(a,ctl); set_physics_mode(ctl,0L)
  st <- system2(exe,c("-d",basin,"-c",ctl,"-m","def"),stdout="log",stderr="log",timeout=120)
  check(st==0 && any(trimws(lines("log"))=="Done"),"FUSE did not complete")
  theta <- read_params(".")
  for(k in names(cfg$params))
    check(length(theta[[k]])==1L && abs(theta[[k]]-cfg$params[[k]])<=1e-7*max(1,abs(cfg$params[[k]])),
          paste("Unexpected effective parameter",k))
  x <- with_nc(one(".","runs_def[.]nc$"),function(d) {
    check(identical(ncatt_get(d,0,"physics_mode")$value,"original"),"Not original physics")
    time <- getvar(d,"time"); nt <- length(time)
    td <- matrix(getvar(d,"time_bnds"),nrow=2)
    check(nt==180L && identical(time,times(cfg)) &&
          identical(as.numeric(td),as.numeric(rbind(time-.5,time+.5))),"Wrong daily time axis")
    state <- intersect(vars,state_outputs)
    timing <- wb_timing(d,"modern",state)
    for(k in setdiff(vars,state))
      check(identical(ncatt_get(d,k,"time_sampling")$value,"interval_rate"),paste("Rate metadata",k))
    z <- setNames(lapply(vars,function(k) as.numeric(ncvar_get(d,k))),vars)
    for(k in vars) check(length(z[[k]])==nt && all(is.finite(z[[k]]) & z[[k]]>=0),
                        paste("Invalid output",k))
    z$time <- time; z$state_timing <- timing; z$dt_days <- td[2,]-td[1,]
    z
  })
  check(all(x$ppt==0 & x$pet==0 & x$eff_ppt==0 & x$evap_1==0 & x$evap_2==0 &
            x$qsurf==0 & x$swe_tot==0 & x$qintf_1==0),"Dry-down forcing/flux contract failed")
  check(max(x$qperc_12)<1e-8,"Percolation too large to isolate reservoir dry-down")
  check(identical(x$q_instnt,x$q_routed),"Unexpected routing")
  saveRDS(x,"daily.rds")

  # Reuse WB2's independent soil/land/catchment ledger for context.
  b <- water_balance(x,theta,NULL,NULL,"modern",snow=FALSE,routing="no_routing",keep_steps=TRUE)
  write.csv(b$summary,"water_balance.csv",row.names=FALSE)
  saveRDS(b$steps,"water_balance_steps.rds")

  # Separate per-reservoir ledger avoids cancellation/quantization in the
  # aggregate lower store (the tension reservoir remains relatively wet).
  # After the first record, all physical state boundaries are observed.
  ledger <- function(k,s,in_rate,out_rate,cap,rate) {
    i <- 2:length(s); dt <- x$dt_days[i]
    si <- s[i-1L]; sf <- s[i]; input <- in_rate[i]*dt; output <- out_rate[i]*dt
    r <- sf-si-input+output
    # Conservative binary32 export allowance; no tolerance proportional
    # to the arbitrary storage floor or accumulated model imbalance.
    roundoff <- 2^-22*pmax(1,abs(si)+abs(sf)+abs(input)+abs(output))
    floor <- fmin*cap; q_floor <- rate*floor/(1+rate*dt)
    data.frame(reservoir=k,record=i,time_days=x$time[i],dt_days=dt,
      before_mm=si,after_mm=sf,input_mm=input,output_mm=output,residual_mm=r,
      cumulative_residual_mm=cumsum(r),roundoff_bound_mm=roundoff,
      floor_mm=floor,expected_dry_out_mm=q_floor*dt)
  }
  if(is_parallel) {
    inflow <- (theta$PERCFRAC*x$qperc_12+x$tens2free_2)/2
    cap <- (1-theta$FRACTEN)*theta$MAXWATR_2
    a <- ledger("free_2a",x$free_2a,inflow,x$qbase_2a+x$oflow_2a,cap*theta$FPRIMQB,theta$QBRATE_2A)
    z <- ledger("free_2b",x$free_2b,inflow,x$qbase_2b+x$oflow_2b,cap*(1-theta$FPRIMQB),theta$QBRATE_2B)
    # Tension storage should also close, without being driven to a floor.
    t <- ledger("tens_2",x$tens_2,(1-theta$PERCFRAC)*x$qperc_12,x$evap_2+x$tens2free_2,
                theta$FRACTEN*theta$MAXWATR_2,0)
    ledgers <- rbind(a,z,t)
  } else {
    ledgers <- ledger("watr_2",x$watr_2,x$qperc_12,x$evap_2+x$qbase_2+x$oflow_2,
                      theta$MAXWATR_2,theta$QB_PRMS)
  }
  write.csv(ledgers,"reservoir_ledger.csv",row.names=FALSE)
  # Evaluate 60 intervals long after free storage has drained to the floor.
  # The first 10 intervals provide a control where the floor is inactive.
  wet <- subset(ledgers,record<=11L)
  check(all(wet$before_mm>100*wet$floor_mm),"Wet control never left storage floor")
  check(all(abs(wet$residual_mm)<=wet$roundoff_bound_mm),"Wet control does not conserve")
  if(is_parallel) check(all(abs(t$residual_mm)<=t$roundoff_bound_mm),"Tension reservoir does not conserve")
  drain <- subset(ledgers,reservoir!="tens_2")
  dry <- subset(drain,record>=121L)
  summaries <- lapply(split(dry,dry$reservoir),function(d) {
    data.frame(test=id,reservoir=d$reservoir[1],intervals=nrow(d),
      floor_mm=d$floor_mm[1],final_storage_mm=tail(d$after_mm,1),
      cumulative_input_mm=sum(d$input_mm),cumulative_output_mm=sum(d$output_mm),
      signed_residual_mm=sum(d$residual_mm),absolute_residual_mm=sum(abs(d$residual_mm)),
      expected_historical_gain_mm=sum(d$expected_dry_out_mm),
      max_daily_residual_mm=max(abs(d$residual_mm)))
  })
  tab <- do.call(rbind,summaries)
  write.csv(tab,"tail_summary.csv",row.names=FALSE)
  print(tab,row.names=FALSE)
  if(strict) {
    check(all(abs(ledgers$residual_mm)<=ledgers$roundoff_bound_mm),
          "Nonconservative reservoir update (strict full-record check)")
    check(all(abs(dry$residual_mm)<=dry$roundoff_bound_mm),
          "Nonconservative dry-down tail")
    check(all(abs(tab$signed_residual_mm)<=
              vapply(split(dry,dry$reservoir),function(d) sum(d$roundoff_bound_mm),numeric(1))),
          "Cumulative dry-down residual exceeds export precision")
    label <- "CONSERVES"
  } else {
    # Characterization: require the specific floor signature, not merely
    # that a test failed. A bad run, wrong output or another defect fails.
    check(all(abs(dry$after_mm-dry$floor_mm)<=1e-8 & abs(dry$before_mm-dry$floor_mm)<=1e-8),
          "Historical dry tail not at documented storage floor")
    check(all(dry$input_mm<1e-8 & dry$expected_dry_out_mm>1e-5),"Dry tail is not isolated")
    check(all(abs(dry$output_mm-dry$expected_dry_out_mm)<=1e-7),
          "Baseflow does not match implicit-Euler floor prediction")
    check(all(abs(dry$residual_mm-dry$expected_dry_out_mm)<=1e-7),
          "Water gain does not match historical storage-floor prediction")
    check(all(tab$signed_residual_mm>100*1e-6),"Water gain not resolved above output precision")
    label <- "REPRODUCED_KNOWN_DEFECT"
  }
  cat("PASS",id,label,"\n")
  data.frame(test=id,status="PASS",classification=label,detail="")
}

status <- lapply(c("parallel","single"),function(id) {
  tryCatch(run(id,if(id=="parallel") parallel else single,id=="parallel"),
           error=function(e) {
             cat("FAIL",id,conditionMessage(e),"\n")
             data.frame(test=id,status="FAIL",classification="",detail=conditionMessage(e))
           })
})
status <- do.call(rbind,status)
write.csv(status,path(out,"status.csv"),row.names=FALSE)
if(any(status$status=="FAIL")) quit(status=1)
