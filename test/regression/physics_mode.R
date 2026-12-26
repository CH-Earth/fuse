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

run <- function(id, cfg, mode=NULL, reject=NULL, runmode="def", extra=character(), sce_once=FALSE, toml_mode=NULL, rain_error=NULL) {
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
  # Literal records to exercise malformed, missing, and duplicate selectors.
  if (!is.null(mode)) writeLines(c(lines(numerix),mode),numerix)
  if (!is.null(toml_mode)) {
    a <- lines(ctl)
    writeLines(append(a,paste0("physics_mode = ",toml_mode),after=match("[model]",a)),ctl)
  }
  if (sce_once) writeLines(sub("^maxn[[:space:]]*=.*","maxn = 1",lines(ctl)),ctl)
  status <- system2(exe,c("-d",basin,"-c",ctl,"-m",runmode,extra),stdout="log",stderr="log",timeout=120)
  log <- lines("log")
  if (!is.null(reject)) {
    stopifnot(status!=0,any(grepl(reject,log,fixed=TRUE)),!any(trimws(log)=="Done"),
              !length(list.files(w,"_(runs|para)_.*[.]nc$")))
    record(id,"PASS",reject)
    return(invisible(NULL))
  }
  selected <- if (any(trimws(sub("!.*","",mode))=="1")) "differentiable" else "original"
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
    # With time series disabled, the existing driver closes an already closed
    # output handle and returns before printing Done. Track this independently.
    if (!any(trimws(log)=="Done")) {
      stopifnot(tail(trimws(log),1)=="Closing output file")
      record(paste0(id,"_finalize"),"XFAIL","pre-existing SCE output-handle finalization")
    } else record(paste0(id,"_finalize"),"PASS","Done")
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
e <- try_test("explicit_original",run("explicit_original",p,"0 ! Physics mode (0=original; 1=differentiable)"))
d <- try_test("differentiable",run("differentiable",p,"1"))
r <- try_test("differentiable_repeat",run("differentiable_repeat",p,"1"))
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
pulse <- try_test("differentiable_pulse",run("differentiable_pulse",cases$pulse,"1"))
try_test("differentiable_rain_transfer", {
  stopifnot(!is.null(pulse),sum(pulse$vals$ppt)==45,
            identical(pulse$vals$ppt,pulse$vals$eff_ppt),
            pulse$vals$watr_1[22]>pulse$vals$watr_1[21],
            pulse$vals$q_instnt[21]>0)
  record("differentiable_rain_transfer","PASS","45 mm rainfall delivered to effective precipitation, soil and runoff")
})
# Existing 18-line files may also have blank/comment-only trailing records.
c0 <- try_test("comments_only",run("comments_only",p,c("","! trailing comment","   ")))
c1 <- try_test("comments_and_selector",run("comments_and_selector",p,c("! before selector","", "   \t1  ! differentiable", "! after selector","")))
try_test("comment_parity", {
  stopifnot(!is.null(c0),!is.null(c1),identical(c0$vals,o$vals),identical(c1$vals,d$vals))
  record("comment_parity","PASS","blank/comment records preserve omitted and explicit mode trajectories")
})
try_test("invalid_number",run("invalid_number",p,"2",reject="invalid physics mode"))
try_test("invalid_name",run("invalid_name",p,"differentiable",reject="invalid physics mode"))
try_test("invalid_real",run("invalid_real",p,"1.0",reject="invalid physics mode"))
try_test("invalid_suffix",run("invalid_suffix",p,"1 extra",reject="invalid physics mode"))
try_test("invalid_null",run("invalid_null",p,"/",reject="invalid physics mode"))
try_test("duplicate",run("duplicate",p,c("0","1"),reject="duplicate or unexpected record"))
try_test("invalid_toml_key",run("invalid_toml_key",p,toml_mode='"differentiable"',reject="unexpected entry"))
try_test("unsupported_store",run("unsupported_store",cases$anchor,"1",reject="requires onestate_1"))
try_test("unsupported_integrator",run("unsupported_integrator",cases$method1,"1",reject="requires fixed implicit Euler"))
try_test("unsupported_adaptive",run("unsupported_adaptive",modifyList(p,list(method=3,adaptive=1)),"1",reject="requires fixed implicit Euler"))
try_test("unsupported_substep",run("unsupported_substep",modifyList(p,list(minutes=90)),"1",reject="requires max timestep"))
try_test("unsupported_interception",run("unsupported_interception",
  modifyList(p,list(tuple=sub("no_intrcep","gr5h_intrc",p$tuple,fixed=TRUE))),
  "1",reject="requires no_intrcep"))
try_test("unsupported_rain_error",run("unsupported_rain_error",cases$pulse,"1",
  reject="requires multiplc_e",rain_error="additive_e"))
# Parameter-replay interfaces use the same resolved config and evaluator.
if (!is.null(d)) {
  i <- try_test("idx",run("idx",p,"1",runmode="idx",extra=c("--sets",d$params,"--index","1")))
  b <- try_test("opt",run("opt",p,"1",runmode="opt",extra=c("--sets",d$params)))
  try_test("parameter_replay", {
    stopifnot(!is.null(i),!is.null(b),identical(i$vals,b$vals))
    record("parameter_replay","PASS","idx and opt select the same parameter vector and trajectory")
  })
}
sce <- try_test("sce_once",run("sce_once",p,"1",runmode="sce",sce_once=TRUE))
try_test("sce_objective", {
  stopifnot(!is.null(sce),!is.null(b))
  opt_metric <- with_nc(b$params,function(d) getvar(d,"metric_val"))
  # SCE uses single-precision transformed parameters; compare objectives
  # at their exported precision after parameter replay.
  stopifnot(abs(sce-opt_metric[1]) < 1e-5)
  record("sce_objective","PASS","SCE callback objective agrees with opt replay")
})
# Reject unsupported physics before entering any optimization callback.
try_test("sce_reject",run("sce_reject",cases$anchor,"1",runmode="sce",reject="requires onestate_1"))
write.csv(do.call(rbind,rows),path(out,"status.csv"),row.names=FALSE)
if (any(vapply(rows,function(x) x$status=="FAIL",logical(1)))) quit(status=1)
