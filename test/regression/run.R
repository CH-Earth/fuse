#!/usr/bin/env Rscript
# Usage: Rscript test/regression/run.R OUTPUT [--build | --exe FILE_OR_DIR] [--full]
#        [--legacy TREE] [--reference DIR | --compare DIR]
here <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])))
source(file.path(here,"io.R"))
root <- dirname(dirname(here))
data_dir <- path(root,"test",basin,"lumped")
args <- commandArgs(trailingOnly=TRUE)
if (!length(args) || startsWith(args[1],"--"))
  stop("Supply a new output directory as the first argument. See README.md")
out <- path.expand(args[1])
args <- args[-1]
build <- full <- strict <- FALSE
legacy_dir <- ref <- selected <- NULL
while (length(args)) {
  flag <- args[1]
  args <- args[-1]
  if (flag=="--build") build <- TRUE else if (flag=="--full") full <- TRUE else {
    if (!flag %in% c("--exe","--legacy","--reference","--compare") || !length(args)) stop("Invalid option ",flag)
    loc <- normalizePath(args[1],mustWork=TRUE)
    args <- args[-1]
    if (flag=="--exe") {
      if (!is.null(selected)) stop("Supply --exe only once")
      selected <- if (dir.exists(loc)) path(loc,"fuse.exe") else loc
    } else if (flag=="--legacy") legacy_dir <- loc else {
      if (!is.null(ref)) stop("Choose one comparison mode")
      ref <- loc
      strict <- flag=="--reference"
    }
  }
}
if (build && !is.null(selected)) stop("Choose --build or --exe")
Sys.setenv(OMP_NUM_THREADS="1")
cases <- json(path(here,"cases.json"))
if (!full) cases <- Filter(function(x) isTRUE(x$fast),cases)
stopifnot(length(cases)>0,all(grepl("^[a-z0-9_]+$",names(cases))))
if (!is.null(ref)) {
  old <- json(path(ref,"cases.json"))
  for (k in names(cases)) if (!identical(old[[k]],cases[[k]])) stop("Case definition changed for ",k)
}
if (!dir.create(out,recursive=TRUE,showWarnings=FALSE)) stop("Need a NEW writable directory: ",out)
out <- normalizePath(out)
save_json(cases,path(out,"cases.json"))
writeLines(capture.output(sessionInfo()),path(out,"session.txt"))

setup <- function(repo,base,exe=NULL,legacy=FALSE) {
  prev <- setwd(repo)
  on.exit(setwd(prev))
  if (build) {
    log <- path(base,"build.log")
    if (legacy) {
      # Historical FUSE retains its original Make build system.
      if (system2("make",c("-C","build","all"),stdout=log,stderr=log)!=0)
        stop("Legacy build failed. See ",log)
    } else {
      # Configure and compile modern FUSE using CMake.
      # Keep configuration and compilation messages in separate logs.
      configure_log <- path(base,"configure.log")
      if (system2("cmake",c("-S",".","-B","cmake-build","-DCMAKE_BUILD_TYPE=Release"),
                  stdout=configure_log,stderr=configure_log)!=0)
        stop("CMake configuration failed. See ",configure_log)
      if (system2("cmake",c("--build","cmake-build","--parallel","8"),
                  stdout=log,stderr=log)!=0)
        stop("CMake build failed. See ",log)
    }
  }
  if (is.null(exe)) exe <- path(repo,"bin","fuse.exe")
  if (dir.exists(exe) || file.access(exe,1)!=0) stop("Missing executable ",exe)
  git <- function(...) system2("git",c(...),stdout=TRUE)
  save_json(list(commit=git("rev-parse","HEAD"),branch=git("branch","--show-current"),
                 status=git("status","--short"),modules=git("submodule","status"),
                 compiler=if(nzchar(Sys.which("gfortran"))) system2("gfortran","--version",stdout=TRUE)[1] else "unknown",
                 built_here=build,executable=exe,exe_md5=unname(tools::md5sum(exe)),netcdf=nc_version(),
                 platform=R.version$platform,threads=1),path(base,"build.json"))
  exe
}
simulate <- function(w,exe,cfg,legacy) {
  dir.create(w)
  prev <- setwd(w)
  on.exit(setwd(prev))
  forcing <- prepare(cfg,legacy)
  ctl <- configure(cfg,legacy)
  cmd <- if (legacy) c(ctl,basin,"run_def") else c("-d",basin,"-c",ctl,"-m","def")
  status <- system2(exe,cmd,stdout="log",stderr="log",timeout=120)
  log <- lines("log")
  if (isTRUE(cfg$direct) && any(grepl("unknown band var:swe_tot",log,fixed=TRUE)))
    return("SWE writer stopped")
  if (status!=0 || !any(trimws(log)=="Done")) stop("Incomplete FUSE run. See ",w,"/log")
  if (!legacy && sum(trimws(log)=="Physics mode = original")!=1)
    stop("Expected one effective original physics mode in the log")
  f <- one(".","runs_def[.]nc$")
  if (!legacy) for (file in c(f,one(".","para_def[.]nc$"))) with_nc(file,function(d) {
    att <- ncatt_get(d,0,"physics_mode")
    stopifnot(att$hasatt,identical(att$value,"original"))
  })
  x <- with_nc(f,function(d) {
    keys <- intersect(c(fields,"swe_tot","obsq","time"),c(names(d$var),names(d$dim)))
    a <- setNames(lapply(keys,function(k) getvar(d,k)),keys)
    names(a)[names(a)=="obsq"] <- "q_obs"
    if (!legacy && !isTRUE(cfg$direct)) {
      af <- with_nc(elev,function(e) getvar(e,"area_frac"))
      bands <- matrix(getvar(d,"swe_z"),nrow=length(af))
      a$swe_tot <- as.numeric(crossprod(af,bands))
    }
    a
  })
  when <- times(cfg)
  if (!is.null(cfg$chunk)) {
    n <- (length(when)-1) %% cfg$chunk + 1
    if (length(x$time)==length(when) && all(abs(head(x$time,-n))>1e30) &&
        identical(tail(x$time,n),tail(when,n))) return(paste("Only",n,"valid dates"))
    stop("Chunk output changed. Review the time axis and state carryover.")
  }
  if (isTRUE(cfg$direct)) stop("Direct SWE output changed. Review before promotion.")
  stopifnot(identical(x$time,when),all(lengths(x)==length(when)))
  for (k in names(forcing)) if (!identical(x[[k]],forcing[[k]])) stop("Input mismatch ",k)
  for (k in c(states(cfg),flux)) {
    v <- x[[k]]
    if (is.null(v) || any(!is.finite(v) | v<0 | v>1e30)) stop("Invalid or missing ",k)
  }
  if (grepl("no_routing",cfg$tuple)) stopifnot(identical(x$q_instnt,x$q_routed))
  if (isTRUE(cfg$pulse)) stopifnot(sum(x$ppt)==45,identical(x$ppt,x$eff_ppt))
  if (isTRUE(cfg$phase)) {
    stopifnot(x$ppt[21]==45,all(x$swe_tot==0))
    if (legacy) stopifnot(all(x$eff_ppt==0)) else stopifnot(identical(x$ppt,x$eff_ppt))
  }
  saveRDS(x,"daily.rds")
  unlink(f)
  NULL
}

compare_run <- function(w,baseline,exact,phase_fix=FALSE) {
  for (pattern in c("Decisions","Numerix","Constraints","control","input_info")) {
    a <- list.files(w,pattern)
    b <- list.files(baseline,pattern)
    if (!identical(a,b) || (length(a) && !identical(lines(path(w,a)),lines(path(baseline,b)))))
      stop("Configuration changed: ",pattern)
  }
  a <- daily(w)
  b <- daily(baseline)
  pa <- read_params(w)
  pb <- read_params(baseline)
  if (!setequal(names(a),names(b)) || !setequal(names(pa),names(pb))) stop("Variable inventory changed")
  # A historical phase-loss baseline is deliberately retained. Only the
  # corrected modern phase fixture may differ, and only downstream of the
  # event. Inputs, physical parameters, time axis, and pre-event hydrology
  # must still agree exactly. The new physical check is enforced in simulate().
  if (phase_fix) {
    stopifnot(b$ppt[21]==45,all(b$eff_ppt==0),all(b$swe_tot==0),
              identical(a$ppt,a$eff_ppt),all(a$swe_tot==0))
    pars <- grep("^[A-Z]",names(pa),value=TRUE)
    stopifnot(all(vapply(pars,function(k) identical(pa[[k]],pb[[k]],num.eq=FALSE),logical(1))))
    diagnostics <- words("num_funcs numjacobian sub_accept sub_reject sub_noconv max_iterns")
    for (k in setdiff(names(a),diagnostics))
      if (!identical(a[[k]][1:20],b[[k]][1:20],num.eq=FALSE)) stop("Pre-event phase difference: ",k)
  }
  names(pa) <- paste0("meta.",names(pa))
  names(pb) <- paste0("meta.",names(pb))
  a <- c(a,pa)
  b <- c(b,pb)
  delta <- lapply(names(a),function(k) {
    v <- a[[k]]
    u <- b[[k]]
    if (length(v)!=length(u) || !identical(is.finite(v),is.finite(u))) stop("Mask/shape changed: ",k)
    if (identical(v,u,num.eq=FALSE)) return(NULL)
    d <- v-u
    if (!any(is.finite(d))) stop("Nonfinite mismatch: ",k)
    i <- which.max(abs(d))
    data.frame(variable=k,index=i,reference=u[i],candidate=v[i],max_abs=abs(d[i]),
               rmse=sqrt(mean(d^2,na.rm=TRUE)))
  })
  tab <- do.call(rbind,delta)
  if (is.null(tab)) return(0L)
  write.csv(tab,path(w,"differences.csv"),row.names=FALSE)
  if ((exact && !phase_fix) || any(tab$variable %in% c("time","q_obs","temp","pet","ppt")))
    stop("Changed ",paste(tab$variable,collapse=", "))
  nrow(tab)
}
errors <- expected <- list()
summary_rows <- list()
trees <- list(modern=root)
if (!is.null(legacy_dir)) trees$legacy <- legacy_dir
for (label in names(trees)) {
  base <- path(out,label)
  dir.create(base)
  exe <- setup(trees[[label]],base,if (label=="modern") selected else NULL,
               legacy=label=="legacy")
  legacy <- label=="legacy"
  for (k in names(cases)) {
    cfg <- cases[[k]]
    if (legacy && isTRUE(cfg$modern)) next
    for (suffix in if (legacy) "" else c("","_repeat")) {
      id <- path(label,paste0(k,suffix))
      w <- path(out,id)
      changed <- 0L
      phase_fix <- FALSE
      result <- tryCatch({
        reason <- simulate(w,exe,cfg,legacy)
        if (is.null(reason)) {
          if (suffix!="") changed <- compare_run(w,path(base,k),TRUE) else if (!is.null(ref)) {
            baseline <- path(ref,label,k)
            if (!legacy && isTRUE(cfg$phase)) {
              archived <- daily(baseline)
              phase_fix <- archived$ppt[21]==45 && all(archived$eff_ppt==0) && all(archived$swe_tot==0)
            }
            changed <- compare_run(w,baseline,strict,phase_fix)
          }
          if (legacy && isTRUE(cfg$phase)) reason <- "45 mm lost at phase equality"
        }
        if (!is.null(reason)) {
          expected[[id]] <- reason
          "XFAIL"
        } else if (phase_fix) "FIXED" else if (changed>0) "DIFF" else "PASS"
      },error=function(e) {
        errors[[id]] <<- conditionMessage(e)
        "FAIL"
      })
      unlink(list.files(w,"_daymet_qobs_merged.*[.]nc$",full.names=TRUE))
      if (!isTRUE(cfg$phase)) unlink(path(w,elev))
      cat(sprintf("%-7s %-34s %s\n",result,id,if (result=="FAIL") errors[[id]] else
        if (result=="XFAIL") expected[[id]] else if (changed) paste(changed,"variables") else ""))
      summary_rows[[id]] <- data.frame(run=id,status=result,changed=changed)
    }
  }
}
save_json(errors,path(out,"errors.json"))
save_json(expected,path(out,"expected.json"))
write.csv(do.call(rbind,summary_rows),path(out,"status.csv"),row.names=FALSE)
cat("Output:",out,"\n")
if (length(errors)) quit(status=1)
