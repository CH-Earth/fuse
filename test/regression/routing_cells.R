#!/usr/bin/env Rscript
# Task 2.8b: independent hillslope histories in HRU and gridded domains.
# Each cell must match its standalone simulation and an independent gamma
# convolution, regardless of traversal order, masking or output chunking.
here <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])))
source(file.path(here,"io.R"))
root <- dirname(dirname(here)); data_dir <- path(root,"test",basin,"lumped")
args <- commandArgs(TRUE)
stopifnot(length(args)==1L || (length(args)==3L && args[2]=="--exe"))
exe <- if(length(args)==3L) normalizePath(args[3],mustWork=TRUE) else path(root,"bin","fuse.exe")
out <- path.expand(args[1])
stopifnot(dir.create(out,recursive=TRUE,showWarnings=FALSE))
out <- normalizePath(out)
cfg0 <- json(path(here,"cases.json"))$snowoff
nt <- 24L
p <- matrix(0,4,nt,dimnames=list(c("A","B","C","M"),NULL))
p["A",c(2,10,24)] <- c(45,10,40)
p["B",c(6,15,24)] <- c(25,15,5)
p["C",c(3,19,24)] <- c(12,40,20)
p["M",c(2,10,24)] <- 99
areas <- c(A=1e6,B=3e6,C=2e6,M=0)
obs <- 1+seq_len(nt)/10
fields <- c("ppt","temp","pet","watr_1","watr_2","eff_ppt","qsurf","qbase_2",
            "qperc_12","oflow_1","oflow_2","evap_1","evap_2","q_instnt","q_routed")
var <- function(name,unit,dims,prec="float") ncvar_def(name,unit,dims,-9999,prec=prec)

make_input <- function(ids,grid) {
  n <- length(ids)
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
  ncvar_put(d,"latitude",a(50+match(ids,rownames(p))/10))
  ncvar_put(d,"longitude",a(-115+match(ids,rownames(p))/10))
  ncvar_put(d,"cell_area_in_basin",a(areas[ids]))
  ncvar_put(d,"prcp",a(p[ids,,drop=FALSE],nt))
  ncvar_put(d,"temp",a(15,nt)); ncvar_put(d,"pet_oudin",a(0,nt))
  ncvar_put(d,"runoff_obs",obs); ncvar_put(d,"time_bnds",rbind(0:(nt-1L),seq_len(nt)))
  nc_close(d)
  eb <- ncdim_def("elevation_band","",1L,create_dimvar=FALSE)
  d <- nc_create(paste0(basin,"_elev_bands.nc"),
                 list(var("area_frac","1",c(sp,list(eb))),var("mean_elev","m",c(sp,list(eb)))))
  ncvar_put(d,"area_frac",a(ifelse(ids=="M",0,1),1L))
  ncvar_put(d,"mean_elev",a(ifelse(ids=="M",-9999,1500),1L))
  nc_close(d)
}

run <- function(id,ids,mode,gamma,grid=FALSE,chunk=NULL,runmode="def",extra=character(),delay=NULL,reject=FALSE) {
  w <- path(out,id); dir.create(w); prev <- setwd(w); on.exit(setwd(prev))
  cfg <- cfg0; cfg$chunk <- chunk
  if(gamma) cfg$tuple <- sub("no_routing","rout_gamma",cfg$tuple,fixed=TRUE)
  if(!is.null(delay)) cfg$params <- list(TIMEDELAY=delay)
  ctl <- configure(cfg,FALSE)
  # Horizon tests use an explicitly extended upper bound in the isolated
  # fixture only, not the repository's standard constraints (0.01--5 days).
  if(!is.null(delay)) {
    f <- one(".","Constraints.*[.]txt$")
    a <- lines(f); i <- grep(" TIMEDELAY ",a,fixed=TRUE); stopifnot(length(i)==1)
    substr(a[i],25,33) <- sprintf("%9.3f",250)
    writeLines(a,f)
  }
  make_input(ids,grid)
  a <- lines(ctl); i <- grep("^variables =",a); j <- min(which(a=="]" & seq_along(a)>i))
  a <- c(a[seq_len(i)],paste0('  "',c(fields,"q_obs"),'"',c(rep(",",length(fields)),"")),a[j:length(a)])
  a <- sub("^date_start_(sim|eval)[[:space:]]*=.*",'date_start_\\1 = "1987-01-01"',a)
  a <- sub("^date_end_(sim|eval)[[:space:]]*=.*",'date_end_\\1 = "1987-01-25"',a)
  a <- sub("^metric[[:space:]]*=.*",'metric = "RMSE"',a)
  a <- sub("^transfo[[:space:]]*=.*",'transfo = "1"',a)
  if(runmode=="sce") a <- sub("^maxn[[:space:]]*=.*","maxn = 4",a)
  writeLines(a,ctl)
  set_physics_mode(ctl,mode)
  st <- system2(exe,c("-d",basin,"-c",ctl,"-m",runmode,extra),stdout="log",stderr="log",timeout=120)
  log <- lines("log")
  if(reject) {
    rawlog <- readBin("log","raw",n=file.info("log")$size)
    stopifnot(st!=0,!any(rawlog==as.raw(0)),all(validUTF8(log)),
              !any(trimws(log)=="Done"),
              any(endsWith(trimws(log),"initialize_run/QTIMEDELAY/not enough bins in dparam%frac_future")))
    return(invisible(NULL))
  }
  if(st!=0 || !any(trimws(log)=="Done")) stop("Incomplete simulation: ",id,"; see log")
  file <- one(w,paste0("para_",runmode,"[.]nc$"))
  par <- with_nc(file,function(d) list(delay=getvar(d,"TIMEDELAY"),score=getvar(d,"metric_val")))
  if(runmode=="sce") {
    stopifnot(sum(grepl("OBJ FUNC =",log,fixed=TRUE))==4L,all(is.finite(par$score[1:4])))
    return(list(par=par,file=file))
  }
  z <- with_nc(one(".",paste0("runs_",runmode,"[.]nc$")),function(d) {
    ans <- setNames(lapply(fields,function(k) {
      x <- getvar(d,k); stopifnot(length(x)==length(ids)*nt)
      matrix(x,length(ids),nt,dimnames=list(ids,NULL))
    }),fields)
    ans$time <- getvar(d,"time"); ans$time_bnds <- getvar(d,"time_bnds")
    ans$q_obs <- getvar(d,"q_obs"); ans
  })
  saveRDS(list(output=z,parameters=par),"arrays.rds")
  stopifnot(identical(z$time,seq_len(nt)-.5),
            identical(z$time_bnds,as.numeric(rbind(0:(nt-1L),seq_len(nt)))))
  list(z=z,par=par,ids=ids)
}
rows <- list(); details <- list()
check <- function(id,expr) {
  rows[[id]] <<- tryCatch({force(expr);data.frame(test=id,status="PASS",detail="")},
    error=function(e)data.frame(test=id,status="FAIL",detail=conditionMessage(e)))
  cat(rows[[id]]$status,id,rows[[id]]$detail,"\n")
}
exact <- function(x,y) identical(x,y,num.eq=FALSE)
near <- function(x,y) is.finite(x)&&is.finite(y)&&abs(x-y)<=2e-6*max(1,abs(y))
convolve <- function(q,td,mode,upper=5) {
  cdf <- pgamma(seq_len(500),shape=2.5,rate=2.5/td)
  n <- which(cdf>=.999)[1]
  if(mode==1) n <- min(500,ceiling(upper*1.01*max(qgamma(.999,2.5,rate=2.5),
                         qlnorm(.999,-log(1.4)/2,sqrt(log(1.4))))))
  if(is.na(n)) {
    stopifnot(tail(cdf,1)>=.99)
    n <- length(cdf)
  }
  k <- diff(c(0,cdf[seq_len(n)])); k <- k/sum(k)
  vapply(seq_along(q),function(j) {
    l <- seq_len(min(j,n))
    sum(q[j-l+1L]*k[l])
  },numeric(1))
}
cases <- list(A=list(ids="A"),B=list(ids="B"),C=list(ids="C"),
              AB=list(ids=c("A","B")),BA=list(ids=c("B","A")),
              AMB=list(ids=c("A","M","B")),
              grid=list(ids=c("A","M","B","C"),grid=TRUE),
              grid_permuted=list(ids=c("B","C","A","M"),grid=TRUE),
              AB_chunk=list(ids=c("A","B"),chunk=7),
              grid_chunk=list(ids=c("A","M","B","C"),grid=TRUE,chunk=7))
for(mode in 0:1) for(gamma in c(FALSE,TRUE)) {
  prefix <- paste0("mode",mode,"_",if(gamma)"gamma" else "bypass","_")
  runs <- lapply(names(cases),function(k) do.call(run,c(list(id=paste0(prefix,k),mode=mode,gamma=gamma),cases[[k]])))
  names(runs) <- names(cases)
  for(k in names(runs)) {
    r <- runs[[k]]; active <- setdiff(r$ids,"M"); id <- paste0(prefix,k)
    # Other land physics and forcing must not change, even where routing
    # historically contaminated the neighboring cell.
    check(paste0(id,"_land_exact"),{
      for(f in setdiff(fields,"q_routed")) for(cell in active)
        if(!exact(r$z[[f]][cell,],runs[[cell]]$z[[f]][cell,])) stop(f," changed for ",cell)
    })
    if("M" %in% r$ids) check(paste0(id,"_masked"),{
      stopifnot(all(r$z$q_instnt["M",]==-9999),all(r$z$q_routed["M",]==-9999))
    })
    want <- t(vapply(active,function(cell) {
      q <- r$z$q_instnt[cell,]
      if(gamma) convolve(q,r$par$delay,mode) else q
    },numeric(nt)))
    got <- r$z$q_routed[active,,drop=FALSE]
    solo <- t(vapply(active,function(cell) runs[[cell]]$z$q_routed[cell,],numeric(nt)))
    d <- max(abs(got-want)); ds <- max(abs(got-solo))
    basin_q <- colSums(got*areas[active])/sum(areas[active])
    solo_q <- colSums(solo*areas[active])/sum(areas[active])
    basin_score <- sqrt(mean((basin_q-obs)^2)); solo_score <- sqrt(mean((solo_q-obs)^2))
    details[[id]] <- data.frame(case=id,max_oracle_delta=d,max_solo_delta=ds,
                               score=r$par$score,score_from_output=basin_score,
                               score_from_singles=solo_score)
    check(paste0(id,"_convolution"),{
      if(d>2e-5*max(1,max(abs(want)))) stop("maximum per-cell oracle error = ",d)
      if(!gamma) stopifnot(exact(got,want))
      if(gamma) stopifnot(all(rowSums(r$z$q_instnt[active,,drop=FALSE])-rowSums(got)>0))
    })
    check(paste0(id,"_routing_exact"),{
      if(!exact(got,solo)) stop("maximum single vs multi-cell difference = ",ds)
    })
    check(paste0(id,"_objective"),{
      stopifnot(near(r$par$score,basin_score))
      if(!near(r$par$score,solo_score)) stop("score differs from independent cells: ",r$par$score," vs ",solo_score)
    })
  }
  for(k in c("AB","grid")) check(paste0(prefix,k,"_chunk_exact"),{
    stopifnot(exact(runs[[k]]$z,runs[[paste0(k,"_chunk")]]$z),
              exact(runs[[k]]$par,runs[[paste0(k,"_chunk")]]$par))
  })
}
# SCE exercises allocation reuse and changing retained support for several
# land units together. Scores must match fresh idx replays AND their
# independent multi-cell gamma convolutions.
replays <- list()
for(mode in 0:1) {
  prefix <- paste0("mode",mode,"_gamma_")
  ids <- c("A","M","B","C"); active <- setdiff(ids,"M")
  sce <- run(paste0(prefix,"sce"),ids,mode,TRUE,grid=TRUE,chunk=7,runmode="sce")
  for(i in 1:4) {
    id <- paste0(prefix,"replay",i)
    r <- run(id,ids,mode,TRUE,grid=TRUE,chunk=7,runmode="idx",
             extra=c("--sets",sce$file,"--index",i))
    want <- t(vapply(active,function(cell) convolve(r$z$q_instnt[cell,],r$par$delay,mode),numeric(nt)))
    got <- r$z$q_routed[active,,drop=FALSE]
    err <- max(abs(got-want))
    expected <- sqrt(mean((colSums(want*areas[active])/sum(areas[active])-obs)^2))
    replays[[id]] <- data.frame(case=id,sce=sce$par$score[i],fresh=r$par$score,
                                score_from_cell_convolutions=expected,max_oracle_delta=err)
    check(paste0(id,"_score_exact"),stopifnot(exact(sce$par$score[i],r$par$score)))
    check(paste0(id,"_independent_oracle"),{
      stopifnot(err<=2e-5*max(1,max(abs(want))),near(r$par$score,expected))
    })
  }
}
# Task 2.8c: use the full driver with an extended mean delay, retaining
# the 500 available daily bins if at least 99% mass is captured. Confirm
# rejection below 99% without changing either physics mode's land output.
horizon <- list()
for(mode in 0:1) {
  prefix <- paste0("mode",mode,"_horizon_")
  full <- NULL
  check(paste0(prefix,"accepted_oracle"),{
    full <- run(paste0(prefix,"full"),c("A","B"),mode,TRUE,delay=150)
    stopifnot(exact(full$par$delay,150),pgamma(500,2.5,rate=2.5/150)>=.99,
              pgamma(500,2.5,rate=2.5/150)<.999)
    normal <- readRDS(path(out,paste0("mode",mode,"_gamma_AB"),"arrays.rds"))$output
    for(f in setdiff(names(full$z),"q_routed")) stopifnot(exact(full$z[[f]],normal[[f]]))
    want <- t(vapply(c("A","B"),function(cell) convolve(full$z$q_instnt[cell,],150,mode,250),numeric(nt)))
    err <- max(abs(full$z$q_routed-want))
    score <- sqrt(mean((colSums(want*areas[c("A","B")])/sum(areas[c("A","B")])-obs)^2))
    horizon[[prefix]] <- data.frame(case=prefix,captured=pgamma(500,2.5,rate=2.5/150),
                                     max_oracle_delta=err,score=full$par$score,expected_score=score)
    stopifnot(err<=2e-5*max(1,max(abs(want))),near(full$par$score,score))
  })
  check(paste0(prefix,"chunk_exact"),{
    stopifnot(!is.null(full))
    chunk <- run(paste0(prefix,"chunk"),c("A","B"),mode,TRUE,chunk=7,delay=150)
    stopifnot(exact(full$z,chunk$z),exact(full$par,chunk$par))
  })
  check(paste0(prefix,"reject_below_minimum"),{
    stopifnot(pgamma(500,2.5,rate=2.5/200)<.99)
    run(paste0(prefix,"reject"),c("A","B"),mode,TRUE,delay=200,reject=TRUE)
  })
}
if(length(horizon)) write.csv(do.call(rbind,horizon),path(out,"horizon.csv"),row.names=FALSE)
write.csv(do.call(rbind,replays),path(out,"replays.csv"),row.names=FALSE)
tab <- do.call(rbind,rows)
write.csv(tab,path(out,"status.csv"),row.names=FALSE)
write.csv(do.call(rbind,details),path(out,"comparison.csv"),row.names=FALSE)
cat(sum(tab$status=="PASS"),"PASS,",sum(tab$status=="FAIL"),"FAIL\n")
if(any(tab$status=="FAIL")) quit(status=1)
