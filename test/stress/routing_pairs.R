# RT2: controlled comparison of two routing decisions with one executable.
routes <- c(gamma="rout_gamma",lognormal="rout_lognm")
state_fields <- three_states
flux_fields <- three_fluxes
output_fields <- c("ppt","temp","pet","q_obs",state_fields,flux_fields,solver_fields,
                   "swe_z","swe_tot","snwacml_z","snwmelt_z")

atomic_rds <- function(x,path) {
  tmp <- tempfile(tmpdir=dirname(path))
  on.exit(unlink(tmp))
  saveRDS(x,tmp)
  stopifnot(file.rename(tmp,path))
}

prepare_pairs <- function(refpath,base,exe,templates,out,basins,sources) {
  ref <- readRDS(refpath)
  e <- ref$ensemble
  rates <- ref$direct$rates
  require_that(!is.null(rates),"Expected the direct-QBSAT experiment.rds with direct$rates")
  stopifnot(identical(basins,ref$case_names),!anyDuplicated(basins),
            identical(ref$decisions,three_decisions),
            identical(names(e),c("parameter_set",three_parameters)),
            nrow(e)>0,all(e$parameter_set==seq_len(nrow(e))),
            all(is.finite(as.matrix(e))),length(rates)==nrow(e),
            all(is.finite(rates) & rates>0),all(e$TIMEDELAY>0),length(ref$dates)==4)
  # Reconstruct the archived double-precision direct vector without touching
  # the archive, even if the original direct.nc path has moved.
  stopifnot(identical(ref$decisions[8],"rout_gamma"))
  active <- e[direct_names(three_parameters)]
  active$BASERTE <- rates
  files <- setNames(lapply(basins,function(b) prepared_files(base,b)[c("modern","bands")]),basins)
  inputs <- unlist(files,use.names=FALSE)
  templates_v2 <- list.files(file.path(templates,"fuse_v2"),full.names=TRUE,pattern="[.](toml|txt)$")
  paths <- c(refpath,exe,sources,templates_v2,inputs)
  if(!all(file.exists(paths))) stop("Missing: ",paste(paths[!file.exists(paths)],collapse=", "))
  hashes <- tools::md5sum(paths)
  stopifnot(!anyNA(hashes))
  for(f in inputs) {
    h <- ref$hashes[basename(names(ref$hashes))==basename(f)]
    require_that(length(h)==1 && h==hashes[f],paste("Century input differs from archive:",f))
  }
  sig <- list(hashes=hashes,dates=ref$dates,basins=basins,ensemble=e,rates=rates,routes=routes)
  meta <- file.path(out,"routing_experiment.rds")
  if(file.exists(meta)) {
    require_that(identical(readRDS(meta),sig),"Experiment changed. Use a new RT5_OUT directory.")
  } else {
    require_that(!length(list.files(out,all.files=TRUE,no..=TRUE)),"Use a fresh RT5_OUT directory")
    atomic_rds(sig,meta)
  }
  nc <- file.path(out,"direct.nc")
  direct_file(nc,active)
  write.csv(data.frame(parameter_set=e$parameter_set,active),file.path(out,"parameters.csv"),row.names=FALSE)
  dates <- ref$dates
  time <- daily_axis(dates[1],dates[2])
  eval_time <- daily_axis(dates[3],dates[4])
  stopifnot(length(eval_time)>=2,all(eval_time %in% time))
  # four_way activates the existing backend writer and NetCDF verifier.
  # Only the differentiable implicit Euler member is launched here.
  lines <- read_lines(file.path(templates,"fuse_v2","fuse_zConstraints_snow.txt"))
  upper <- as.numeric(substr(lines[parameter_line(lines,"TIMEDELAY")],25,33))
  stopifnot(is.finite(upper),upper>0,all(e$TIMEDELAY<=upper))
  cfg <- list(delay_upper=upper,template_root=templates,modern_exe=exe,timeout_seconds=180L,
              decisions=three_decisions,direct=list(file=nc,rates=rates),
              start_date=dates[1],last_date=dates[2],eval_start=dates[3],eval_last=dates[4],
              eval_time=eval_time,four_way=TRUE,cvodes_tolerances=ref$cvodes_tolerances)
  list(cfg=cfg,e=e,files=files,time=time)
}

modern_input <- function(files,time,eval_time) {
  x <- read_forcing(files["modern"])
  i <- match(time,x$time)
  stopifnot(!anyNA(i),all(diff(i)==1))
  x <- lapply(x,function(v) v[i])
  require_that(sum(is.finite(x$q_obs[time %in% eval_time]))>=2,"Insufficient observations")
  nc <- ncdf4::nc_open(files["bands"])
  on.exit(ncdf4::nc_close(nc))
  list(directory=dirname(unname(files["modern"])),forcing=x,
       weights=nc_read(nc,"area_frac"),elevation=nc_read(nc,"mean_elev"))
}

same <- function(a,b,field) {
  require_that(identical(a,b,num.eq=FALSE),paste("Upstream mismatch:",field))
}

check_pair <- function(a,b) {
  for(field in c("parameters","solver","warnings","native_eval_count","native_obs_count"))
    same(a[[field]],b[[field]],field)
  same(names(a$daily),names(b$daily),"output fields")
  for(field in setdiff(names(a$daily),"q_routed"))
    same(a$daily[[field]],b$daily[[field]],field)
  land <- function(m) {
    x <- m$balance$summary
    x[!x$component %in% c("routing","catchment"),,drop=FALSE]
  }
  same(land(a),land(b),"hillslope water balance")
}

run_route <- function(path,route,b,id,theta,input,cfg) {
  cfg$decisions[8] <- route
  m <- run_member(path,"differentiable",b,id,theta,input,cfg,c(0,1))
  require_that(m$status=="OK",paste(route,m$status,m$message))
  log <- read_lines(file.path(path,"run.log"))
  for(token in c(route,"direct_qbs"))
    require_that(any(grepl(token,log,fixed=TRUE)),paste("Missing decision",token))
  # Check the exported counter arrays as well as the native scalar statistics.
  # Euler can broadcast counters, so never sum them as daily event counts.
  nc <- ncdf4::nc_open(one_file(path,"runs_idx[.]nc$"))
  tryCatch({
    for(k in solver_fields) {
      v <- nc_read(nc,k)
      require_that(length(v)==length(m$daily$time) && all(is.finite(v)),paste("Missing counter",k))
      m$daily[[k]] <- v
    }
  },finally=ncdf4::nc_close(nc))
  m$warnings <- grep("conservative fallback",log,value=TRUE,fixed=TRUE)
  m$route <- route
  m$balance <- water_balance(m$daily,m$parameters,input$weights,input$elevation,"modern",routing=route,
                             fixed_upper=cfg$delay_upper)
  m$audit <- three_routing(m$daily,m$balance,route,b,id)
  require_that(m$audit$status=="PASS",paste(route,"convolution error",m$audit$error_max_abs))
  m
}

one_pair <- function(b,id,ctx,input,out) {
  folder <- make_dir(file.path(out,"pairs",b,sprintf("p%04d",id)))
  checkpoint <- file.path(folder,"result.rds")
  if(file.exists(checkpoint)) return(invisible(NULL))
  attempt <- make_dir(tempfile("attempt-",tmpdir=folder))
  theta <- setNames(as.numeric(unlist(ctx$e[id,three_parameters],use.names=FALSE)),three_parameters)
  m <- lapply(routes,function(r) run_route(file.path(attempt,r),r,b,id,theta,input,ctx$cfg))
  check_pair(m$gamma,m$lognormal)
  row <- summarize_routes(m,b,id,ctx$cfg$eval_time)
  if(id==1 || row$fallback_count>0 || row$mean_noconv>0) {
    atomic_rds(list(daily=lapply(m,function(z) z$daily),warnings=m$gamma$warnings),
               file.path(folder,"daily.rds"))
  }
  atomic_rds(row,checkpoint)
  unlink(attempt,recursive=TRUE)
}

run_pairs <- function(ctx,ids,out,workers) {
  # One job per basin. Workers never share a NetCDF handle or an output path.
  basins <- names(ctx$files)
  job <- function(b) tryCatch({
    pending <- ids[!file.exists(file.path(out,"pairs",b,sprintf("p%04d",ids),"result.rds"))]
    if(!length(pending)) return(TRUE)
    input <- modern_input(ctx$files[[b]],ctx$time,ctx$cfg$eval_time)
    for(id in pending) one_pair(b,id,ctx,input,out)
    TRUE
  },error=function(e) paste(b,if(exists("id",inherits=FALSE)) id else "",conditionMessage(e)))
  for(batch in split(basins,ceiling(seq_along(basins)/workers))) {
    result <- parallel::mclapply(batch,job,mc.cores=workers,mc.set.seed=FALSE)
    bad <- !vapply(result,isTRUE,logical(1))
    if(any(bad)) stop("RT2 failed. Inspect retained attempts: ",paste(result[bad],collapse="; "))
    cat("Verified",length(ids),"pairs per basin:",paste(batch,collapse=" "),"\n")
  }
}
