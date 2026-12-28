#!/usr/bin/env Rscript
# Targeted Stage 2.1 tests, using the same fixtures as run.R.
# Usage: Rscript test/regression/physics_mode.R NEW_OUTPUT [--exe PATH]
here <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])))
source(file.path(here,"io.R"))
root <- dirname(dirname(here))
data_dir <- path(root,"test",basin,"lumped")
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) %in% c(1,3))
exe <- if (length(args)==3 && args[2]=="--exe") normalizePath(args[3],mustWork=TRUE) else path(root,"bin","fuse.exe")
stopifnot(file.access(exe,1)==0)
out <- path.expand(args[1])
if (!dir.create(out,recursive=TRUE,showWarnings=FALSE)) stop("Need a NEW output directory")
out <- normalizePath(out)
cases <- json(path(here,"cases.json"))
rows <- list()
record <- function(id, status, detail) {
  rows[[id]] <<- data.frame(test=id,status=status,detail=detail)
  cat(status,id,detail,"\n")
}

run <- function(id, cfg, mode=NULL, reject=NULL, runmode="def", extra=character(), sce_once=FALSE, toml_mode=NULL, numerix_extra=NULL, rain_error=NULL, numerics="normal", solver=NULL) {
  w <- path(out,id)
  dir.create(w)
  prev <- setwd(w); on.exit(setwd(prev))
  on.exit(unlink(list.files(w,"_daymet_qobs_merged.*[.]nc$",full.names=TRUE)),add=TRUE)
  prepare(cfg,FALSE)
  ctl <- configure(cfg,FALSE)
  if (!is.null(rain_error)) {
    f <- one(w,"Decisions")
    a <- lines(f)
    a[2] <- sub("multiplc_e",rain_error,a[2],fixed=TRUE)
    writeLines(a,f)
  }
  numerix <- one(w,"Numerix.*[.]txt$")
  stopifnot(length(lines(numerix))==18L)
  # Remove the explicit default from the example for omission tests.
  a <- lines(ctl)
  a <- a[!grepl("^physics_mode[[:space:]]*=",a)]
  writeLines(a,ctl)
  if (!is.null(mode)) set_physics_mode(ctl,mode)
  if (!is.null(toml_mode)) {
    a <- lines(ctl)
    writeLines(append(a,toml_mode,after=match("[model]",a)),ctl)
  }
  if (!is.null(numerix_extra)) writeLines(c(lines(numerix),numerix_extra),numerix)
  if (!is.null(solver)) cat("\n[differentiable_solver]\n",paste(solver,collapse="\n"),"\n",file=ctl,append=TRUE,sep="")
  if (numerics == "poison") writeLines("not a numerics file",numerix)
  if (numerics %in% c("missing_file","omit")) unlink(numerix)
  if (numerics == "omit") writeLines(lines(ctl)[!grepl("^numerics_file[[:space:]]*=",lines(ctl))],ctl)
  if (sce_once) writeLines(sub("^maxn[[:space:]]*=.*","maxn = 1",lines(ctl)),ctl)
  status <- system2(exe,c("-d",basin,"-c",ctl,"-m",runmode,extra),stdout="log",stderr="log",timeout=120)
  log <- lines("log")
  if (!is.null(reject)) {
    stopifnot(status!=0,any(grepl(reject,log,fixed=TRUE)),!any(trimws(log)=="Done"),
              !length(list.files(w,"_(runs|para)_.*[.]nc$")),
              !length(list.files(w,"sce_output[.]txt$")))
    record(id,"PASS",reject)
    return(invisible(NULL))
  }
  selected <- if (identical(mode,1L)) "differentiable" else "original"
  stopifnot(status==0,sum(trimws(log)==paste("Physics mode =",selected))==1)
  params <- one(w,paste0("para_",runmode,"[.]nc$"))
  output <- if (sce_once) character() else one(w,paste0("runs_",runmode,"[.]nc$"))
  for (f in c(output,params)) with_nc(f,function(d) {
    att <- ncatt_get(d,0,"physics_mode")
    stopifnot(att$hasatt,identical(att$value,selected))
  })
  if (sce_once) {
    stopifnot(sum(grepl("OBJ FUNC =",log,fixed=TRUE))==1)
    metric <- with_nc(params,function(d) getvar(d,"metric_val"))
    stopifnot(any(is.finite(metric) & abs(metric)<1e30 & metric != -9999))
    record(id,"PASS","one SCE callback, differentiable mode and finite objective")
    stopifnot(sum(trimws(log)=="Done")==1L,
              !length(list.files(w,"_runs_.*[.]nc$")))
    record(paste0(id,"_finalize"),"PASS","Done; no time-series file opened")
    return(invisible(metric[1]))
  }
  stopifnot(any(trimws(log)=="Done"))
  vals <- with_nc(output,function(d) {
    keys <- intersect(c(fields,"swe_z","time"),c(names(d$var),names(d$dim)))
    setNames(lapply(keys,function(k) getvar(d,k)),keys)
  })
  stopifnot(identical(vals$time,times(cfg)))
  for (k in c("watr_1","watr_2","q_instnt","q_routed","eff_ppt"))
    stopifnot(all(is.finite(vals[[k]]) & abs(vals[[k]])<1e30))
  saveRDS(vals,"daily.rds")
  record(id,"PASS",paste("effective mode",selected))
  invisible(list(vals=vals,params=params))
}
# No hydrological equivalence between physics families is assumed.
# Test deterministic selection, actual execution, and reproducibility within a family.
try_test <- function(id,expr) tryCatch(force(expr),error=function(e) {
  record(id,"FAIL",conditionMessage(e)); NULL
})
p <- cases$power
o <- try_test("default_original",run("default_original",p))
e <- try_test("explicit_original",run("explicit_original",p,0L))
d <- try_test("differentiable",run("differentiable",p,1L))
r <- try_test("differentiable_repeat",run("differentiable_repeat",p,1L))
try_test("original_parity", {
  stopifnot(!is.null(o),!is.null(e),identical(o$vals,e$vals),
            identical(read_params(dirname(o$params)),read_params(dirname(e$params))))
  record("original_parity","PASS","omitted and explicit original: exact arrays and parameters")
})
try_test("differentiable_dispatch", {
  stopifnot(!is.null(d),!is.null(r),!is.null(e),identical(d$vals,r$vals),
            !identical(d$vals$watr_1,e$vals$watr_1))
  record("differentiable_dispatch","PASS","repeat exact; upper store differs from original")
})
# F02: the no-snow work flux must receive the full precipitation pulse.
pulse <- try_test("differentiable_pulse",run("differentiable_pulse",cases$pulse,1L))
try_test("differentiable_rain_transfer", {
  stopifnot(!is.null(pulse),sum(pulse$vals$ppt)==45,
            identical(pulse$vals$ppt,pulse$vals$eff_ppt),
            pulse$vals$watr_1[22]>pulse$vals$watr_1[20],
            pulse$vals$q_instnt[21]>0)
  record("differentiable_rain_transfer","PASS","45 mm rainfall delivered to effective precipitation, soil and runoff")
})
# A manufactured two-store dry-down with a rain pulse after the upper store
# has drained below the obsolete positive bound. Use default solver tolerances
# and the actual executable/NetCDF output, not the native test harness.
dry2 <- modifyList(cases$pulse,list(params=as.list(c(
  MAXWATR_1=200,MAXWATR_2=400,FRACTEN=.25,PERCRTE=500,PERCEXP=1,
  QB_POWR=1,BASERTE=1000,LOGLAMB=5,TISHAPE=2,RFERR_MLT=1,AXV_BEXP=.25))))
dry <- try_test("zero_storage_pulse",run("zero_storage_pulse",dry2,1L))
try_test("zero_storage_pulse_balance", {
  stopifnot(!is.null(dry))
  z <- dry$vals
  u <- z$watr_1; l <- z$watr_2
  # No rain until the pulse. Earlier default floor was 2e-6 mm here.
  stopifnot(all(u>=0),all(l>=0),sum(z$ppt)==45,
            u[20]<1e-9,u[21]>u[20],tail(u,1)<1e-12)
  # Compare each observed storage change with the matching interval fluxes.
  ru <- diff(u)-(z$eff_ppt-z$qsurf-z$evap_1-z$qperc_12-z$qintf_1-z$oflow_1)[-1]
  rl <- diff(l)-(z$qperc_12-z$qbase_2-z$evap_2-z$oflow_2)[-1]
  stopifnot(max(abs(c(ru,rl)))<1e-4,abs(sum(ru))<1e-4,abs(sum(rl))<1e-4)
  with_nc(dry$params,function(nc) {
    stopifnot(all(getvar(nc,"FSTATE_MIN")==0),all(getvar(nc,"mean_noconv")==0))
  })
  record("zero_storage_pulse_balance","PASS","dry-down below former floor, rewetting and two-store balance")
})
# Native run summaries must reflect the differentiable fixed-step solver.
# The time-series solver fields broadcast globals at output time; do not
# interpret those fields as independent per-interval counters.
try_test("differentiable_solver_statistics", {
  counters <- c("mean_nfuncs","mean_njacob","mean_accept","mean_reject",
                "mean_noconv","maxnum_iter")
  for (z in list(d,r,pulse)) {
    stopifnot(!is.null(z))
    stats <- with_nc(z$params,function(nc) {
      setNames(vapply(counters,function(k) getvar(nc,k),numeric(1)),counters)
    })
    stopifnot(all(is.finite(stats)),stats[["mean_accept"]]==1,
              stats[["mean_reject"]]==0,stats[["mean_njacob"]]>=1,
              stats[["mean_nfuncs"]]>=stats[["mean_njacob"]],
              stats[["maxnum_iter"]]>=1,stats[["maxnum_iter"]]<=100,
              stats[["maxnum_iter"]]==floor(stats[["maxnum_iter"]]),
              stats[["mean_njacob"]]<=1+stats[["maxnum_iter"]],
              stats[["mean_noconv"]]==0,
              !any(grepl("; conservative fallback.",lines(path(dirname(z$params),"log")),fixed=TRUE)))
  }
  record("differentiable_solver_statistics","PASS",
         "native NetCDF counts, accepted intervals converged; no fallback")
})
# Force an unusually strict tolerance to trigger production fallback,
# but retain a complete, mass-conserving dry/rewet trajectory.
forced <- try_test("implicit_fallback",run("implicit_fallback",dry2,1L,
  solver="err_iter_func = 1.0e-100"))
try_test("implicit_fallback_accounting", {
  stopifnot(!is.null(forced))
  z <- forced$vals
  u <- z$watr_1; l <- z$watr_2
  ru <- diff(u)-(z$eff_ppt-z$qsurf-z$evap_1-z$qperc_12-z$qintf_1-z$oflow_1)[-1]
  rl <- diff(l)-(z$qperc_12-z$qbase_2-z$evap_2-z$oflow_2)[-1]
  stopifnot(all(u>=0),all(l>=0),max(u)<=dry2$params$MAXWATR_1,
            max(abs(c(ru,rl)))<1e-4,abs(sum(ru))<1e-4,abs(sum(rl))<1e-4)
  warnings <- sum(grepl("; conservative fallback.",
                        lines(path(dirname(forced$params),"log")),fixed=TRUE))
  with_nc(forced$params,function(nc) {
    frac <- getvar(nc,"mean_noconv")
    stopifnot(warnings>0,frac>0,frac<=1,abs(frac-warnings/length(z$time))<=1e-7,
              getvar(nc,"mean_accept")==1,getvar(nc,"mean_reject")==0)
  })
  record("implicit_fallback_accounting","PASS",
         paste(warnings,"logged fallback intervals; complete trajectory and component water balance"))
})
# Exercise omitted and explicit mode with trailing harmless numerics comments;
# comments in TOML do not change the selected value either.
c0 <- try_test("comments_only",run("comments_only",p,numerix_extra=c("","! trailing comment","   ")))
c1 <- try_test("comments_and_selector",run("comments_and_selector",p,1L,numerix_extra=c("","  ! trailing comment"," ")))
try_test("comment_parity", {
  stopifnot(!is.null(c0),!is.null(c1),identical(c0$vals,o$vals),identical(c1$vals,d$vals))
  record("comment_parity","PASS","numerics comments preserve omitted and explicit TOML mode trajectories")
})
# Invalid values are rejected without output or callback; strings are not
# truncated into a valid value. Duplicate TOML keys are parser errors.
invalid <- list(invalid_number='physics_mode = 1', invalid_name='physics_mode = "other"',
                invalid_real='physics_mode = 1.0', invalid_boolean='physics_mode = true',
                invalid_array='physics_mode = ["original"]',
                invalid_suffix='physics_mode = "differentiable_extra"',
                invalid_empty='physics_mode = ""', invalid_case='physics_mode = "Differentiable"',
                invalid_space='physics_mode = "original "')
for (id in names(invalid)) try_test(id,run(id,p,toml_mode=invalid[[id]],reject="physics_mode"))
try_test("duplicate",run("duplicate",p,toml_mode=c('physics_mode = "original"','physics_mode = "differentiable"'),reject="problem loading toml"))
# The unchanged original reader ignores trailing records; the old selector
# no longer selects anything. Differentiable does not open the file at all.
for (v in 0:1) {
  for (m in list(NULL,0L,1L)) {
    id <- paste0("obsolete_",v,"_",if(is.null(m)) "omitted" else m)
    try_test(id,{
      z <- run(id,p,m,numerix_extra=paste(v,"! old physics selector"))
      stopifnot(identical(z$vals,if(identical(m,1L)) d$vals else o$vals))
    })
  }
}
for (n in c("missing_file","omit","poison")) {
  id <- paste0("independent_",n)
  try_test(id,{
    z <- run(id,p,1L,numerics=n)
    stopifnot(identical(z$vals,d$vals),identical(read_params(dirname(z$params)),read_params(dirname(d$params))))
  })
}
try_test("original_missing_key",run("original_missing_key",p,0L,numerics="omit",reject="model.numerics_file is required"))
try_test("original_missing_file",run("original_missing_file",p,0L,numerics="missing_file",reject="model numerix file"))
defaults <- c("err_iter_func = 1.0e-12","err_iter_dx = 1.0e-12","max_timestep_minutes = 1440.0")
try_test("explicit_solver_defaults",{
  z <- run("explicit_solver_defaults",p,1L,numerics="omit",solver=defaults)
  stopifnot(identical(z$vals,d$vals),identical(read_params(dirname(z$params)),read_params(dirname(d$params))))
})
custom <- c("err_iter_func = 1.0e-5","err_iter_dx = 1.0e-7","max_timestep_minutes = 2880.0")
try_test("custom_solver",{
  z <- run("custom_solver",p,1L,numerics="omit",solver=custom)
  stopifnot(!identical(z$vals$watr_1,d$vals$watr_1))
  with_nc(z$params,function(f) {
    stopifnot(identical(ncatt_get(f,"ERRITERFUNC","units")$value,"mm2"),
              identical(ncatt_get(f,"SOLUTION","long_name")$value,"2=implicit Euler (differentiable)"))
    expected <- c(SOLUTION=2,TIMSTEP_TYP=0,ERRITERFUNC=1e-5,ERR_ITER_DX=1e-7,FSTATE_MIN=0,MAX_TSTEP=2,NITER_TOTAL=100)
    for(k in names(expected)) stopifnot(isTRUE(all.equal(as.numeric(getvar(f,k)),unname(expected[k]),tolerance=1e-6)))
    for(k in c("INITL_GUESS","JAC_RECOMPT","CK_OVRSHOOT","SMALL_ESTEP","ERRTRUNCABS","ERRTRUNCREL","THRESH_FRZE","STEP_SAFETY","RMIN","RMAX","MIN_TSTEP"))
      stopifnot(all(getvar(f,k)==-9999))
  })
  record("custom_solver_metadata","PASS","active settings exported; unused original controls missing")
})
try_test("original_ignores_solver",{
  z <- run("original_ignores_solver",p,0L,solver=c(custom,"fracstate_min = 1.0e-4"))
  stopifnot(identical(z$vals,o$vals),identical(read_params(dirname(z$params)),read_params(dirname(o$params))))
})
invalid_solver <- list(bad_func="err_iter_func = 0.0",bad_dx="err_iter_dx = -1.0",
                       bad_max="max_timestep_minutes = -1.0",bad_type='err_iter_dx = "bad"',
                       bad_nan="err_iter_func = nan",bad_inf="max_timestep_minutes = inf")
for(id in names(invalid_solver)) try_test(id,run(id,p,1L,numerics="omit",solver=invalid_solver[[id]],reject="differentiable_solver"))
for (value in c("0.0","1.0e-8","1.0e-4")) {
  id <- paste0("obsolete_floor_",value)
  try_test(id,run(id,p,1L,numerics="omit",solver=paste("fracstate_min =",value),
                  reject="remove differentiable_solver.fracstate_min"))
}
try_test("unknown_solver_key",run("unknown_solver_key",p,1L,solver="method = 2",reject="unexpected entry"))
try_test("invalid_toml_key",run("invalid_toml_key",p,toml_mode='unknown_physics_mode = "differentiable"',reject="unexpected entry"))
try_test("reference_control_equivalence",{
  a <- c("[model]",'physics_mode = "original"',"numerics_file = 'n'","[output]")
  stopifnot(identical(equivalent_reference_physics(a),a[-2]))
  for (v in c('physics_mode = "differentiable"','physics_mode = "original "')) {
    b <- a; b[2] <- v; stopifnot(identical(equivalent_reference_physics(b),b))
  }
  b <- append(a,'physics_mode = "original"',after=2)
  stopifnot(identical(equivalent_reference_physics(b),b))
  record("reference_control_equivalence","PASS","only exact canonical original can be normalized")
})
try_test("unsupported_store",run("unsupported_store",cases$anchor,1L,reject="requires onestate_1"))
# WB3b.2a: SAC demand must have a finite lower-zone capacity. Check the
# common compatibility rule before the differentiable allowlist, and
# before parameter/output files or optimizer callbacks are created.
for (arch in c("unlimfrc_2","unlimpow_2")) {
  cfg <- modifyList(cases$sac,list(tuple=sub("tens2pll_2",arch,cases$sac$tuple,fixed=TRUE)))
  for (mode in 0:1) {
    id <- paste0("sac_reject_",arch,"_",mode)
    try_test(id,run(id,cfg,mode,reject=paste0(
      "SAC percolation (perc_lower) requires a finite-capacity groundwater reservoir (tens2pll_2 or fixedsiz_2); got ",arch)))
  }
}
try_test("ignore_legacy_integrator",{
  z <- run("ignore_legacy_integrator",modifyList(p,list(method=3,adaptive=1,minutes=90)),1L)
  stopifnot(identical(z$vals,d$vals),identical(read_params(dirname(z$params)),read_params(dirname(d$params))))
})
try_test("unsupported_substep",run("unsupported_substep",p,1L,solver="max_timestep_minutes = 90.0",reject="requires max timestep"))
try_test("unsupported_interception",run("unsupported_interception",
  modifyList(p,list(tuple=sub("no_intrcep","gr5h_intrc",p$tuple,fixed=TRUE))),
  1L,reject="requires no_intrcep"))
try_test("unsupported_rain_error",run("unsupported_rain_error",cases$pulse,1L,
  reject="requires multiplc_e",rain_error="additive_e"))
# Parameter-replay interfaces use the same resolved config and evaluator.
if (!is.null(d)) {
  i <- try_test("idx",run("idx",p,1L,runmode="idx",numerics="omit",extra=c("--sets",d$params,"--index","1")))
  b <- try_test("opt",run("opt",p,1L,runmode="opt",numerics="omit",extra=c("--sets",d$params)))
  try_test("parameter_replay", {
    stopifnot(!is.null(i),!is.null(b),identical(i$vals,b$vals))
    record("parameter_replay","PASS","idx and opt select the same parameter vector and trajectory")
  })
}
sce <- try_test("sce_once",run("sce_once",p,1L,runmode="sce",sce_once=TRUE,numerics="omit"))
try_test("sce_objective", {
  stopifnot(!is.null(sce),!is.null(b))
  opt_metric <- with_nc(b$params,function(d) getvar(d,"metric_val"))
  # SCE uses single-precision transformed parameters; compare objectives
  # at their exported precision after parameter replay.
  stopifnot(abs(sce-opt_metric[1]) < 1e-5)
  record("sce_objective","PASS","SCE callback objective agrees with opt replay")
})
# Reject unsupported physics before entering any optimization callback.
try_test("sce_reject",run("sce_reject",cases$anchor,1L,runmode="sce",reject="requires onestate_1"))
try_test("sce_invalid_toml",run("sce_invalid_toml",p,runmode="sce",
  toml_mode='physics_mode = "wrong"',reject="physics_mode"))
write.csv(do.call(rbind,rows),path(out,"status.csv"),row.names=FALSE)
if (any(vapply(rows,function(x) x$status=="FAIL",logical(1)))) quit(status=1)
