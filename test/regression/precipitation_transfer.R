#!/usr/bin/env Rscript
# Task 2.2b: no-snow effective rainfall plus unchanged smooth snow control.
# Usage: Rscript test/regression/precipitation_transfer.R NEW_OUTPUT [--exe PATH]
here <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])))
source(file.path(here,"io.R"))
root <- dirname(dirname(here))
data_dir <- path(root,"test",basin,"lumped")
args <- commandArgs(TRUE)
stopifnot(length(args)==1L || (length(args)==3L && args[2]=="--exe"))
exe <- if(length(args)==3L) normalizePath(args[3],mustWork=TRUE) else path(root,"bin","fuse.exe")
out <- path.expand(args[1])
if(!dir.create(out,recursive=TRUE,showWarnings=FALSE)) stop("Need a NEW output directory")
out <- normalizePath(out)
cfg0 <- json(path(here,"cases.json"))$pulse
tol <- 1e-4 # mm: rounding allowance for exported precipitation/SWE
rows <- list()
run <- function(id, mult=1, snow=FALSE, dry=FALSE) {
  w <- path(out,id); dir.create(w); prev <- setwd(w); on.exit(setwd(prev))
  on.exit(unlink(list.files(w,"_daymet_qobs_merged.*[.]nc$",full.names=TRUE)),add=TRUE)
  cfg <- cfg0
  cfg$params <- list(RFERR_MLT=mult)
  p <- pet <- numeric(180); t <- rep(15,180)
  if(!dry) p[21] <- 45
  if(dry) pet[21:30] <- 5
  if(snow) {
    cfg$tuple <- sub("no_snowmod","temp_index",cfg$tuple,fixed=TRUE)
    cfg$params <- c(cfg$params,list(PXTEMP=1,MBASE=3,OPG=1,LAPSE=-5))
    p[25] <- 20; t[21] <- 1; t[25] <- -5
  }
  prepare(cfg,FALSE); ctl <- configure(cfg,FALSE)
  numerix <- one(w,"Numerix.*[.]txt$")
  writeLines(c(lines(numerix),"1 ! differentiable"),numerix)
  with_nc(elev,function(d) ncvar_put(d,"mean_elev",rep(0,d$dim$elevation_band$len)),TRUE)
  f <- one(".","_daymet_qobs_merged[.]nc$")
  with_nc(f,function(d) {
    ix <- match(times(cfg),getvar(d,"time")); stopifnot(!anyNA(ix))
    for(k in names(list(prcp=p,temp=t,pet_oudin=pet))) {
      v <- list(prcp=p,temp=t,pet_oudin=pet)[[k]]
      ncvar_put(d,k,v,c(1,ix[1]),c(1,180))
    }
  },TRUE)
  st <- system2(exe,c("-d",basin,"-c",ctl,"-m","def"),stdout="log",stderr="log",timeout=120)
  stopifnot(st==0,any(trimws(lines("log"))=="Done"))
  a <- with_nc(one(".","runs_def[.]nc$"),function(d) {
    stopifnot(identical(ncatt_get(d,0,"physics_mode")$value,"differentiable"))
    keys <- c("time","ppt","temp","pet","eff_ppt","watr_1","watr_2","evap_1","evap_2","q_instnt")
    vals <- setNames(lapply(keys,function(k) getvar(d,k)),keys)
    if(snow) {
      af <- with_nc(elev,function(e) getvar(e,"area_frac"))
      vals$swe <- as.numeric(crossprod(af,matrix(getvar(d,"swe_z"),nrow=length(af))))
    } else vals$swe <- numeric(180)
    vals
  })
  stopifnot(identical(a$time,times(cfg)),identical(a$ppt,p),identical(a$temp,t),identical(a$pet,pet),
    all(vapply(a,function(v) all(is.finite(v)),logical(1))))
  store <- a$watr_1+a$watr_2
  et <- a$evap_1+a$evap_2
  snow_res <- head(p*mult-a$eff_ppt,-1)-diff(a$swe)
  soil_res <- head(a$eff_ppt-et-a$q_instnt,-1)-diff(store)
  write.csv(data.frame(day=1:179,ppt=head(p,-1),pet=head(pet,-1),eff=head(a$eff_ppt,-1),
    snow_delta=diff(a$swe),soil_delta=diff(store),et=head(et,-1),q=head(a$q_instnt,-1),
    precipitation_residual=snow_res,soil_residual=soil_res),"ledger.csv",row.names=FALSE)
  saveRDS(a,"daily.rds")
  # Beginning-of-day soil stores: two float32 stores per endpoint,
  # plus daily runoff and ET. For these small synthetic fixtures 1e-4 mm
  # covers the output quantization; it is not a general solver tolerance.
  stopifnot(max(abs(soil_res))<tol)
  if(snow) {
    stopifnot(abs(a$eff_ppt[21]-45*mult/2)<tol,
      abs(a$swe[22]-45*mult/2)<tol,a$swe[26]>a$swe[25],
      max(abs(snow_res))<tol,abs(a$swe[180])<tol)
  } else {
    stopifnot(max(abs(a$eff_ppt-p*mult))<tol)
    if(dry) stopifnot(sum(a$eff_ppt)==0,sum(et[21:30])>0,store[31]<store[21])
    else stopifnot(store[22]>store[21],a$q_instnt[21]>0)
  }
  data.frame(test=id,status="PASS",input_mm=sum(p*mult),effective_mm=sum(a$eff_ppt),
      day21_store_change=diff(store)[21],day21_runoff=a$q_instnt[21],
      max_precip_residual=max(abs(snow_res)),max_soil_residual=max(abs(soil_res)),day21_soil_residual=soil_res[21],detail="")
}
for(id in c("unit","multiplier","dry_pet","smooth_snow")) {
  rows[[id]] <- tryCatch(run(id,mult=if(id=="multiplier"||id=="smooth_snow") 1.001 else 1,
    snow=id=="smooth_snow",dry=id=="dry_pet"),error=function(e)
    data.frame(test=id,status="FAIL",input_mm=NA_real_,effective_mm=NA_real_,
    day21_store_change=NA_real_,day21_runoff=NA_real_,max_precip_residual=NA_real_,max_soil_residual=NA_real_,
    day21_soil_residual=NA_real_,detail=conditionMessage(e)))
  cat(rows[[id]]$status,id,rows[[id]]$detail,"\n")
}
tab <- do.call(rbind,rows)
write.csv(tab,path(out,"status.csv"),row.names=FALSE)
if(any(tab$status=="FAIL")) quit(status=1)
