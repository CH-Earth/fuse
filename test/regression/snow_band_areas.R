#!/usr/bin/env Rscript
# Task 2.10 (F22): differ only in when the existing differentiable snow
# area-sum rule is enforced. Original and no-snow behavior must not change.
# Usage: Rscript test/regression/snow_band_areas.R NEW_OUTPUT [--exe PATH]
here <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])))
source(file.path(here,"io.R"))
root <- dirname(dirname(here)); data_dir <- path(root,"test",basin,"lumped")
args <- commandArgs(TRUE)
stopifnot(length(args)==1L || (length(args)==3L && args[2]=="--exe"))
exe <- if(length(args)==3L) normalizePath(args[3],mustWork=TRUE) else path(root,"bin","fuse.exe")
out <- path.expand(args[1])
stopifnot(dir.create(out,recursive=TRUE,showWarnings=FALSE))
out <- normalizePath(out)
cfg0 <- json(path(here,"cases.json"))$power
nt <- 24L; tol <- 1e-6
ids <- c("A","B","C","M")
p <- matrix(0,4,nt,dimnames=list(ids,NULL))
p["A",c(2,8,14)] <- c(20,10,5)
p["B",c(3,9,16)] <- c(30,20,7)
p["C",c(4,10,18)] <- c(10,30,12)
p["M",c(2,9)] <- 99
temp <- matrix(rep(c(rep(-5,6),rep(15,nt-6)),each=4),4,nt)
area <- c(A=1e6,B=3e6,C=2e6,M=0)
obs <- 1+seq_len(nt)/10
fields <- c("ppt","temp","pet","watr_1","watr_2","eff_ppt","q_instnt","q_routed","q_obs")
var <- function(name,unit,dims,prec="float") ncvar_def(name,unit,dims,-9999,prec=prec)
exact <- function(a,b) identical(a,b,num.eq=FALSE)
raw_arrays <- function(f) with_nc(f,function(d) {
  keys <- unique(c(names(d$var),names(Filter(function(x)isTRUE(x$create_dimvar),d$dim))))
  setNames(lapply(keys,function(k) ncvar_get(d,k,collapse_degen=FALSE,raw_datavals=TRUE)),keys)
})
weights <- function(sums=c(1,1,1,0)) {
  # For the three active cells, .25+.25+(sum-.5)+0 gives the desired
  # represented sum in Fortran working precision. Zero-area bands are valid.
  a <- cbind(.25,.25,sums-.5,0)
  a[4,] <- 0
  a
}
# Adjacent representable double sums on each side of the intended boundary.
hi_in <- 1+tol; hi_out <- hi_in+.Machine$double.eps
lo_out <- 1-tol; lo_in <- lo_out+.Machine$double.eps/2
stopifnot(abs(hi_in-1)<=tol,abs(hi_out-1)>tol,
          abs(lo_in-1)<=tol,abs(lo_out-1)>tol)

make_input <- function(w,grid,prec) {
  n <- nrow(w); nb <- ncol(w)
  sp <- if(grid) list(ncdim_def("x","",1:2,create_dimvar=FALSE),
                       ncdim_def("y","",1:2,create_dimvar=FALSE)) else
                    list(ncdim_def("hru","",seq_len(n),create_dimvar=FALSE))
  spdim <- vapply(sp,function(x)x$len,integer(1))
  a <- function(x,tail=integer()) array(x,c(spdim,tail))
  t <- ncdim_def("time","days since 1987-01-01 00:00:00",seq_len(nt)-.5,
                 calendar="proleptic_gregorian")
  b <- ncdim_def("nbnds","",1:2,create_dimvar=FALSE)
  o <- ncdim_def("nobs","",1L,create_dimvar=FALSE)
  vars <- list(var("latitude","degrees_north",sp),var("longitude","degrees_east",sp),
               var("cell_area_in_basin","m2",sp),
               var("prcp","mm/day",c(sp,list(t))),var("temp","degrees C",c(sp,list(t))),
               var("pet_oudin","mm/day",c(sp,list(t))),var("runoff_obs","mm/day",list(o,t)),
               var("time_bnds",t$units,list(b,t),"double"))
  d <- nc_create(paste0(basin,"_daymet_qobs_merged.nc"),vars)
  ncatt_put(d,"time","bounds","time_bnds")
  ncvar_put(d,"latitude",a(50+seq_len(n)/10))
  ncvar_put(d,"longitude",a(-115+seq_len(n)/10))
  ncvar_put(d,"cell_area_in_basin",a(area[seq_len(n)]))
  ncvar_put(d,"prcp",a(p[seq_len(n),,drop=FALSE],nt))
  ncvar_put(d,"temp",a(temp[seq_len(n),,drop=FALSE],nt)); ncvar_put(d,"pet_oudin",a(0,nt))
  ncvar_put(d,"runoff_obs",obs)
  ncvar_put(d,"time_bnds",rbind(0:(nt-1L),seq_len(nt)))
  nc_close(d)
  eb <- ncdim_def("elevation_band","",seq_len(nb),create_dimvar=FALSE)
  d <- nc_create(elev,list(var("area_frac","1",c(sp,list(eb)),prec),
                            var("mean_elev","m",c(sp,list(eb)),"double")))
  z <- matrix(0,n,nb); if(n==4L) z[4,] <- -9999
  ncvar_put(d,"area_frac",a(w,nb))
  ncvar_put(d,"mean_elev",a(z,nb))
  nc_close(d)
  # Judge the actual stored values, including NetCDF float quantization.
  with_nc(elev,function(d) matrix(getvar(d,"area_frac"),n,nb))
}
rows <- list(); processes <- list(); ledgers <- list()
check <- function(id,expr) {
  rows[[id]] <<- tryCatch({force(expr);data.frame(test=id,status="PASS",detail="")},
    error=function(e)data.frame(test=id,status="FAIL",detail=conditionMessage(e)))
  cat(rows[[id]]$status,id,rows[[id]]$detail,"\n")
}
run <- function(id,w=weights(),mode=1L,snow=TRUE,grid=FALSE,prec="double",
                chunk=NULL,runmode="def",extra=character(),reject=NULL,cell=NULL) {
  workdir <- path(out,id); dir.create(workdir)
  prev <- setwd(workdir); on.exit(setwd(prev))
  on.exit(unlink(list.files(workdir,"_daymet_qobs_merged.*[.]nc$",full.names=TRUE)),add=TRUE)
  cfg <- cfg0; cfg$chunk <- chunk
  cfg$params <- list(RFERR_MLT=1,PXTEMP=1,MBASE=3,OPG=1,LAPSE=-5)
  if(!snow) cfg$tuple <- sub("temp_index","no_snowmod",cfg$tuple,fixed=TRUE)
  ctl <- configure(cfg,FALSE)
  w <- make_input(w,grid,prec)
  n <- nrow(w); nb <- ncol(w)
  active <- if(n==4L) 1:3 else seq_len(n)
  sums <- rowSums(w)
  if(identical(reject,"diff")) {
    stopifnot(mode==1L,snow,cell %in% active,abs(sums[cell]-1)>tol,all(abs(sums[active]-1)<=.01))
  } else if(identical(reject,"reader")) stopifnot(any(abs(sums[active]-1)>.01))
  else {
    allowed <- if(mode==1L&&snow) tol else .01
    stopifnot(all(abs(sums[active]-1)<=allowed))
  }
  write.csv(data.frame(cell=seq_len(n),sum=sums,active=seq_len(n)%in%active),
            "input_sums.csv",row.names=FALSE)
  a <- lines(ctl); i <- grep("^variables =",a); j <- min(which(a=="]" & seq_along(a)>i))
  vars <- c(fields,"swe_z","swe_tot",band_rates)
  a <- c(a[seq_len(i)],paste0('  "',vars,'"',c(rep(",",length(vars)-1),"")),a[j:length(a)])
  a <- sub("^date_start_(sim|eval)[[:space:]]*=.*",'date_start_\\1 = "1987-01-01"',a)
  a <- sub("^date_end_(sim|eval)[[:space:]]*=.*",'date_end_\\1 = "1987-01-25"',a)
  a <- sub("^metric[[:space:]]*=.*",'metric = "RMSE"',a)
  a <- sub("^transfo[[:space:]]*=.*",'transfo = "1"',a)
  if(runmode=="sce") a <- sub("^maxn[[:space:]]*=.*","maxn = 1",a)
  writeLines(a,ctl)
  set_physics_mode(ctl,mode)
  st <- suppressWarnings(system2(exe,c("-d",basin,"-c",ctl,"-m",runmode,extra),
                                  stdout="log",stderr="log",timeout=120))
  log <- lines("log"); done <- any(trimws(log)=="Done")
  files <- list.files(workdir,"_(runs|para)_.*[.]nc$")
  ascii <- list.files(workdir,"sce_output[.]txt$")
  diagnostic <- grep("AF sum != 1|Band area fractions do not sum to 1|differentiable snow area fractions",log,value=TRUE)
  processes[[id]] <<- data.frame(case=id,mode=mode,snow=snow,layout=if(grid)"grid" else "HRU",
    precision=prec,runmode=runmode,expected=if(is.null(reject))"success" else reject,
    exit=st,done=done,outputs=length(files),sce_ascii=length(ascii),
    diagnostic=paste(trimws(diagnostic),collapse=" | "))
  if(!is.null(reject)) {
    if(st==0 || done || length(files) || length(ascii))
      stop(sprintf("Expected early nonzero rejection, got exit=%d Done=%s outputs=%d SCE ASCII=%d; %s",
                   st,done,length(files),length(ascii),paste(diagnostic,collapse=" | ")))
    if(reject=="reader") {
      stopifnot(any(grepl("read_elevbands_arrays/AF sum != 1",log,fixed=TRUE)))
    } else {
      z <- grep("differentiable snow area fractions",log,value=TRUE,fixed=TRUE)
      ij <- if(grid)c((cell-1L)%%2L+1L,(cell-1L)%/%2L+1L) else c(1L,cell)
      stopifnot(length(z)==1L,grepl(sprintf("(i,j)=(%d,%d)",ij[1],ij[2]),z,fixed=TRUE))
      reported <- as.numeric(sub(".*sum= *([^ ]+).*","\\1",z))
      reported_tol <- as.numeric(sub(".*tol= *([^ ]+).*","\\1",z))
      stopifnot(is.finite(reported),abs(reported-sums[cell])<=2*.Machine$double.eps,
                reported_tol==tol)
    }
    return(invisible(NULL))
  }
  if(st!=0 || !done) stop("Expected completed simulation; see ",workdir,"/log")
  parfile <- one(workdir,paste0("para_",runmode,"[.]nc$"))
  par <- raw_arrays(parfile)
  if(runmode=="sce") {
    stopifnot(sum(grepl("OBJ FUNC =",log,fixed=TRUE))==1L,
              is.finite(par$metric_val[1]),par$metric_val[1]!=-9999,length(ascii)==1L)
    saveRDS(list(parameters=par),"arrays.rds")
    return(list(parameters=par,file=parfile))
  }
  a <- raw_arrays(one(workdir,paste0("runs_",runmode,"[.]nc$")))
  saveRDS(list(output=a,parameters=par),"arrays.rds")
  stopifnot(identical(as.numeric(a$time),seq_len(nt)-.5),
            identical(as.numeric(a$time_bnds),as.numeric(rbind(0:(nt-1L),seq_len(nt)))),
            all(is.finite(par$metric_val)))
  q <- matrix(a$q_instnt,n,nt)
  eff <- matrix(a$eff_ppt,n,nt)
  stopifnot(all(is.finite(q[active,])),all(q[active,]>=0),all(is.finite(eff[active,])))
  if(n==4L) stopifnot(all(q[4,]==-9999),all(matrix(a$q_routed,n,nt)[4,]==-9999))
  if(snow) {
    # Flat elevations: corrected precipitation is exactly the band-area sum
    # times rainfall (unit multiplier), before soil physics. No normalization.
    # Outputs store end-of-interval SWE; initial state is omitted.
    sw <- array(a$swe_z,c(n,nb,nt))
    swe <- matrix(a$swe_tot,n,nt)
    want <- matrix(0,n,nt)
    for(k in active) want[k,] <- colSums(matrix(sw[k,,],nb,nt)*w[k,])
    led <- p[active,-1L,drop=FALSE]*sums[active]-eff[active,-1L,drop=FALSE]-
           (swe[active,-1L,drop=FALSE]-swe[active,-nt,drop=FALSE])
    e <- max(abs(want[active,]-swe[active,])); r <- max(abs(led))
    ledgers[[id]] <<- data.frame(case=id,weighted_swe_error_mm=e,max_snow_residual_mm=r)
    stopifnot(all(swe[active,]>=0),max(swe[active,])>0,
              e<1e-4,r<1e-4)
  } else {
    stopifnot(exact(as.numeric(eff[active,]),as.numeric(p[active,])))
    for(k in c("swe_z","swe_tot",band_rates)) {
      z <- matrix(a[[k]],nrow=n)
      stopifnot(all(z[active,]==0))
      if(n==4L) stopifnot(all(z[4,]==-9999))
    }
  }
  list(output=a,parameters=par,file=parfile)
}
# Valid near-boundary inputs, full and chunked, both layouts. Masked
# cell deliberately has sum zero and must stay excluded from validation.
valid <- weights(c(hi_in,lo_in,1,0))
ok <- list()
for(grid in c(FALSE,TRUE)) {
  layout <- if(grid)"grid" else "hru"
  for(mode in 0:1) {
    id <- paste0("valid_",layout,"_mode",mode)
    check(id,ok[[id]]<-run(id,valid,mode=mode,grid=grid))
    chunk <- paste0(id,"_chunk")
    check(chunk,ok[[chunk]]<-run(chunk,valid,mode=mode,grid=grid,chunk=7))
    check(paste0(id,"_chunk_exact"), {
      # init_stats does not initialize MAXNUM_ITERNS (pre-existing).
      # Retain the diagnostic in saved arrays but do not make snow correctness
      # depend on its undefined value. Compare every other variable exactly.
      a <- ok[[id]]$parameters; b <- ok[[chunk]]$parameters
      a$maxnum_iter <- NULL; b$maxnum_iter <- NULL
      stopifnot(!is.null(ok[[id]]),!is.null(ok[[chunk]]),
                exact(ok[[id]]$output,ok[[chunk]]$output),
                exact(a,b))
    })
  }
}
check("one_band",run("one_band",matrix(1,1,1)))
check("float_valid",run("float_valid",weights(c(1+.9e-6,1-.9e-6,1,0)),prec="float"))
check("double_hi_out",run("double_hi_out",weights(c(1,hi_out,1,0)),reject="diff",cell=2))
check("double_lo_out",run("double_lo_out",weights(c(1,1,lo_out,0)),grid=TRUE,reject="diff",cell=3))
check("float_hi_out",run("float_hi_out",weights(c(1,1+1.1e-6,1,0)),prec="float",grid=TRUE,reject="diff",cell=2))
check("float_lo_out",run("float_lo_out",weights(c(1,1-1.1e-6,1,0)),prec="float",reject="diff",cell=2))
loose <- weights(c(1,.995,1.005,0))
check("diff_loose_low",run("diff_loose_low",loose,reject="diff",cell=2))
check("diff_loose_high",run("diff_loose_high",weights(c(1,1,1.005,0)),grid=TRUE,reject="diff",cell=3))
check("diff_sce_early",run("diff_sce_early",loose,grid=TRUE,runmode="sce",reject="diff",cell=2))
for(mode in 0:1) {
  check(paste0("no_snow_mode",mode),run(paste0("no_snow_mode",mode),loose,mode=mode,snow=FALSE,grid=TRUE))
  check(paste0("reader_hi_mode",mode),run(paste0("reader_hi_mode",mode),weights(c(1,1.02,1,0)),mode=mode,reject="reader"))
  check(paste0("reader_lo_mode",mode),run(paste0("reader_lo_mode",mode),weights(c(1,.98,1,0)),mode=mode,grid=TRUE,reject="reader"))
}
check("original_loose_hru",run("original_loose_hru",loose,mode=0))
check("original_loose_grid",run("original_loose_grid",loose,mode=0,grid=TRUE))
sce <- NULL; replay <- NULL
check("valid_sce",sce<-run("valid_sce",valid,runmode="sce",grid=TRUE))
check("valid_sce_replay", {
  stopifnot(!is.null(sce))
  replay <- run("valid_sce_replay",valid,runmode="idx",grid=TRUE,
                extra=c("--sets",sce$file,"--index",1))
  stopifnot(exact(sce$parameters$metric_val[1],replay$parameters$metric_val[1]))
})
tab <- do.call(rbind,rows)
write.csv(tab,path(out,"status.csv"),row.names=FALSE)
write.csv(do.call(rbind,processes),path(out,"process_status.csv"),row.names=FALSE)
if(length(ledgers)) write.csv(do.call(rbind,ledgers),path(out,"ledger_summary.csv"),row.names=FALSE)
cat(sum(tab$status=="PASS"),"PASS,",sum(tab$status=="FAIL"),"FAIL\n")
if(any(tab$status=="FAIL")) quit(status=1)
