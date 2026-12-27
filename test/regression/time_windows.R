#!/usr/bin/env Rscript
# Task 2.4a: use physical bounds, not coordinate labels or nearest midpoints.
# Usage: Rscript test/regression/time_windows.R NEW_OUTPUT [--exe PATH]
here <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])))
source(file.path(here,"io.R"))
root <- dirname(dirname(here)); data_dir <- path(root,"test",basin,"lumped")
args <- commandArgs(TRUE)
stopifnot(length(args)==1L || (length(args)==3L && args[2]=="--exe"))
exe <- if(length(args)==3L) normalizePath(args[3],mustWork=TRUE) else path(root,"bin","fuse.exe")
out <- path.expand(args[1])
if(!dir.create(out,recursive=TRUE,showWarnings=FALSE)) stop("Need a NEW output directory")
out <- normalizePath(out)
cfg0 <- json(path(here,"cases.json"))$snowoff

# Numeric seconds in a common local time basis; UTC is used solely for
# deterministic Gregorian arithmetic in R, not to change the data time basis.
stamp <- function(x) format(as.POSIXct(x,origin="1970-01-01",tz="UTC"),"%Y-%m-%d %H:%M:%S",tz="UTC")
seconds <- function(x) as.numeric(as.POSIXct(x,tz="UTC"))
edges <- function(start,dt,n) seconds(start)+seq.int(0,n)*dt
daily_edges <- edges("1999-12-28 00:00:00",86400,9)
hourly_edges <- edges("2000-02-28 20:00:00",3600,12)
half_edges <- edges("2000-02-29 23:30:15",1800,10)

# Create tiny independent NetCDF forcing and observation axes. Coordinates
# deliberately differ from interval midpoints. Bounds can have a different
# reference, units and dimension ordering, and are the only time oracle.
make_input <- function(f, e, oe, alternate=FALSE, gap=FALSE, missing=FALSE, bad_calendar=FALSE, nonfinite=FALSE) {
  n <- length(e)-1L; no <- length(oe)-1L
  origin <- if(alternate) e[1] else seconds("1950-01-01 00:00:00")
  scale <- if(alternate) 60 else 86400
  units <- paste(if(alternate) "minutes" else "days","since",stamp(origin))
  x <- (e-origin)/scale
  ox <- (oe-origin)/scale
  h <- ncdim_def("hru","",1L,create_dimvar=FALSE)
  obs <- ncdim_def("nobs","",1L,create_dimvar=FALSE)
  b <- ncdim_def("nbnds","",1:2,create_dimvar=FALSE)
  t <- ncdim_def("time",units,head(x,-1),calendar="proleptic_gregorian")
  ot <- ncdim_def("obs_time",units,head(ox,-1),calendar="proleptic_gregorian")
  var <- function(name,unit,dims,prec="float") ncvar_def(name,unit,dims,-9999,prec=prec)
  bunit <- if(alternate) paste("seconds since",stamp(origin-3600)) else units
  bval <- if(alternate) e-origin+3600 else x
  obval <- if(alternate) oe-origin+3600 else ox
  bounds <- rbind(head(bval,-1),tail(bval,-1))
  if(gap) bounds[1,4] <- bounds[1,4]+(bval[2]-bval[1])/4
  if(nonfinite) bounds[1,4] <- NaN
  obounds <- rbind(head(obval,-1),tail(obval,-1))
  vars <- list(var("latitude","degrees_north",list(h)),var("longitude","degrees_east",list(h)),
      var("cell_area_in_basin","m2",list(h)),var("prcp","mm/day",list(h,t)),
      var("temp","degrees C",list(h,t)),var("pet_oudin","mm/day",list(h,t)),
      var("runoff_obs","mm/day",list(obs,ot)),
      var("time_bnds",bunit,if(alternate) list(t,b) else list(b,t),"double"),
      var("obs_bnds",bunit,list(b,ot),"double"))
  d <- nc_create(f,vars); on.exit(nc_close(d))
  if(!missing) ncatt_put(d,"time","bounds","time_bnds")
  ncatt_put(d,"obs_time","bounds","obs_bnds")
  if(bad_calendar) ncatt_put(d,"time","calendar","360_day")
  ncvar_put(d,"latitude",51); ncvar_put(d,"longitude",-115)
  ncvar_put(d,"cell_area_in_basin",1e6)
  ncvar_put(d,"prcp",seq_len(n)); ncvar_put(d,"temp",rep(15,n))
  ncvar_put(d,"pet_oudin",rep(0,n)); ncvar_put(d,"runoff_obs",10+seq_len(no))
  ncvar_put(d,"time_bnds",if(alternate) t(bounds) else bounds)
  ncvar_put(d,"obs_bnds",obounds)
  list(bounds=rbind(head(x,-1),tail(x,-1)),obs=10+seq_len(no))
}

run <- function(id,e=daily_edges,oe=e,sim=c(1,length(e)),ev=sim,
                start=NULL,end=NULL,eval_start=NULL,eval_end=NULL,
                alternate=FALSE,chunk=NULL,mode=0L,reject=NULL,gap=FALSE,missing=FALSE,bad_calendar=FALSE,nonfinite=FALSE) {
  w <- path(out,id); dir.create(w); prev <- setwd(w); on.exit(setwd(prev))
  cfg <- cfg0; cfg$minutes <- (e[2]-e[1])/60; cfg$chunk <- chunk
  # The diff solver requires max step >= forcing interval. Use a larger
  # allowed max for subdaily tests, isolating the selection from the old
  # exact floating-point timestep/solver compatibility check.
  if(mode==1L && cfg$minutes<1440) cfg$minutes <- 2*cfg$minutes
  ctl <- configure(cfg,FALSE)
  copy_file(path(data_dir,"input",elev),elev)
  f <- paste0(basin,"_daymet_qobs_merged.nc")
  expected <- make_input(f,e,oe,alternate,gap,missing,bad_calendar,nonfinite)
  a <- lines(ctl)
  periods <- c(date_start_sim=if(is.null(start)) stamp(e[sim[1]]) else start,
              date_end_sim=if(is.null(end)) stamp(e[sim[2]]) else end,
              date_start_eval=if(is.null(eval_start)) stamp(e[ev[1]]) else eval_start,
              date_end_eval=if(is.null(eval_end)) stamp(e[ev[2]]) else eval_end)
  for(k in names(periods)) a <- sub(paste0("^",k,"[[:space:]]*=.*$"),paste0(k,' = "',periods[[k]],'"'),a)
  # Exercise date-only and ISO T syntax as well as space-separated times.
  if(id=="daily_full") a <- sub(' 00:00:00"$','"',a)
  if(id=="minute_reference") a <- sub('([0-9]{4}-[0-9]{2}-[0-9]{2}) ([0-9]{2}:)','\\1T\\2',a)
  writeLines(a,ctl)
  set_physics_mode(ctl,mode)
  if(mode==1L) cat("\n[differentiable_solver]\nmax_timestep_minutes = ",sprintf("%.17e",cfg$minutes),"\n",file=ctl,append=TRUE,sep="")
  st <- system2(exe,c("-d",basin,"-c",ctl,"-m","def"),stdout="log",stderr="log",timeout=120)
  log <- lines("log")
  if(!is.null(reject)) {
    if(st==0 || !any(grepl(reject,log,ignore.case=TRUE)) ||
       length(list.files(".","(runs|para)_def[.]nc$")))
      stop("Expected setup rejection (",reject,"); exit=",st,"; see log")
    return("rejected before outputs")
  }
  if(st!=0 || !any(trimws(log)=="Done")) stop("Incomplete simulation; exit=",st,"; see log")
  z <- with_nc(one(".","runs_def[.]nc$"),function(d) {
    keys <- c("time","time_bnds","ppt","q_obs","q_routed","watr_1","watr_2")
    setNames(lapply(keys,function(k) getvar(d,k)),keys)
  })
  ix <- seq.int(sim[1],sim[2]-1L)
  want <- expected$bounds[,ix,drop=FALSE]
  if(length(z$time)!=length(ix) || any(abs(z$time-colMeans(want))>1e-9) ||
     length(z$time_bnds)!=length(want) || any(abs(z$time_bnds-as.numeric(want))>1e-9) ||
     !identical(z$ppt,as.numeric(ix))) stop("Selected wrong forcing records or midpoint/bounds")
  # Complete observation intervals only; independently aggregate q_routed.
  ob <- which(head(oe,-1)>=e[ev[1]] & tail(oe,-1)<=e[ev[2]])
  stopifnot(length(ob)>0)
  same_dt <- oe[2]-oe[1]==e[2]-e[1]
  want_obs <- rep(-9999,length(ix))
  if(same_dt) {
    j <- match(e[ix],head(oe,-1)); hit <- !is.na(j)
    want_obs[hit] <- expected$obs[j[hit]]
  }
  if(!identical(z$q_obs,want_obs)) stop("Exported observations not physically aligned")
  q <- vapply(ob,function(j) {
    hit <- which(e[ix]>=oe[j] & e[ix+1]<=oe[j+1L])
    stopifnot(length(hit)>0)
    mean(z$q_routed[hit])
  },numeric(1))
  read_stat <- function(key) {
    v <- grep(paste0("^ *",key," *="),log,value=TRUE)
    stopifnot(length(v)==1L)
    as.numeric(sub(".*=","",v))
  }
  if(read_stat("Number of time steps in evaluation period \\(EP\\)")!=length(ob))
    stop("Wrong observation evaluation sample count")
  # Use RMSE rather than KGE: the latter's historical normalization is Task 2.6.
  rmse <- sqrt(mean((q-expected$obs[ob])^2))
  if(abs(read_stat("RAW_RMSE")-rmse)>1e-5) stop("Evaluation RMSE does not use the expected complete intervals")
  saveRDS(z,"arrays.rds")
  sprintf("%d forcing records, %d complete observation intervals; RMSE verified",length(ix),length(ob))
}
tests <- list(
  daily_full=list(),
  daily_interior=list(sim=c(2,8),ev=c(4,7)),
  daily_late_eval=list(ev=c(5,9)),
  daily_chunk=list(chunk=4),
  daily_one_interval=list(sim=c(4,5)),
  single_record_axis=list(e=daily_edges[4:5],oe=daily_edges[4:5]),
  leap_daily=list(e=edges("2000-02-27 00:00:00",86400,5),oe=edges("2000-02-27 00:00:00",86400,5)),
  leap_hourly=list(e=hourly_edges,oe=hourly_edges,sim=c(2,12),ev=c(4,10),chunk=3),
  minute_reference=list(e=half_edges,oe=half_edges,alternate=TRUE,chunk=4),
  diff_hourly=list(e=hourly_edges,oe=hourly_edges,mode=1L,chunk=4),
  coarse_obs=list(e=hourly_edges,oe=hourly_edges[seq(1,13,by=2)],ev=c(2,12),chunk=3),
  offset_obs=list(oe=daily_edges[3:8],chunk=4),
  offset_interior=list(oe=daily_edges[3:9],sim=c(2,8),ev=c(3,7),chunk=4),
  offset_earlier=list(oe=c(daily_edges[1]-86400,daily_edges),chunk=4),
  interior_start=list(sim=c(2,8),ev=c(3,7),start=stamp(daily_edges[2]+43200),reject="simulation.*start.*boundar"),
  interior_end=list(sim=c(2,8),ev=c(3,7),end=stamp(daily_edges[8]+43200),reject="simulation.*end.*boundar"),
  off_by_minute=list(e=hourly_edges,oe=hourly_edges,sim=c(2,12),ev=c(3,11),start=stamp(hourly_edges[2]+60),reject="simulation.*start.*boundar"),
  off_by_second=list(e=half_edges,oe=half_edges,alternate=TRUE,end=stamp(tail(half_edges,1)-1),reject="simulation.*end.*boundar"),
  empty=list(sim=c(4,4),ev=c(4,4),reject="simulation.*start.*before.*end"),
  reversed=list(sim=c(5,3),ev=c(5,3),reject="simulation.*start.*before.*end"),
  outside=list(start=stamp(daily_edges[1]-86400),reject="simulation.*outside"),
  end_outside=list(end=stamp(tail(daily_edges,1)+86400),reject="simulation.*outside"),
  eval_empty=list(ev=c(4,4),reject="evaluation.*start.*before.*end"),
  eval_outside=list(sim=c(2,8),ev=c(1,7),reject="eval start < sim start"),
  eval_misaligned=list(sim=c(2,8),ev=c(3,7),eval_end=stamp(daily_edges[7]+3600),reject="evaluation.*end.*boundar"),
  invalid_date=list(start="2000-02-30",reject="invalid.*date"),
  malformed=list(start="1999-12-29 00:01junk",reject="invalid.*date"),
  no_complete_obs=list(e=hourly_edges,oe=hourly_edges[c(1,5,9,13)],ev=c(2,4),reject="no complete q_obs intervals"),
  unaligned_obs=list(e=hourly_edges,oe=hourly_edges+1800,reject="q_obs interval boundaries do not align"),
  finer_obs=list(e=hourly_edges,oe=seq(hourly_edges[1],tail(hourly_edges,1),by=1800),reject="q_obs time step is finer"),
  missing_bounds=list(missing=TRUE,reject="must define a bounds attribute"),
  gap=list(gap=TRUE,reject="time steps are not equally spaced|time intervals are not contiguous"),
  bad_calendar=list(bad_calendar=TRUE,reject="unsupported time calendar"),
  nonfinite=list(nonfinite=TRUE,reject="time bounds must be nonempty and finite")
)
rows <- lapply(names(tests),function(id) {
  result <- tryCatch(do.call(run,c(list(id=id),tests[[id]])),error=function(e)e)
  ans <- data.frame(test=id,status=if(inherits(result,"error")) "FAIL" else "PASS",
                    detail=if(inherits(result,"error")) conditionMessage(result) else result)
  cat(ans$status,id,ans$detail,"\n"); ans
})
tab <- do.call(rbind,rows); write.csv(tab,path(out,"status.csv"),row.names=FALSE)
if(any(tab$status=="FAIL")) quit(status=1)
# Evaluation and chunk selection must not change physical simulation arrays.
for(id in c("daily_late_eval","daily_chunk")) {
  a <- readRDS(path(out,"daily_full","arrays.rds")); b <- readRDS(path(out,id,"arrays.rds"))
  stopifnot(identical(a,b,num.eq=FALSE))
}

# Two runs with different first forcing records nevertheless start from
# identical initial stores; the next row must respond to the first interval.
a <- readRDS(path(out,"daily_full","arrays.rds"))
b <- readRDS(path(out,"daily_interior","arrays.rds"))
stopifnot(a$ppt[1]!=b$ppt[1],identical(a$watr_1[1],b$watr_1[1],num.eq=FALSE),
          identical(a$watr_2[1],b$watr_2[1],num.eq=FALSE),
          a$watr_1[2]!=b$watr_1[2] || a$watr_2[2]!=b$watr_2[2])
