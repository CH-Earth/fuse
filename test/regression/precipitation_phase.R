#!/usr/bin/env Rscript
# Task 2.2a: independent precipitation/snow ledger and exact threshold tests.
# Usage: Rscript test/regression/precipitation_phase.R NEW_OUTPUT [--exe PATH]
here <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])))
source(file.path(here,"io.R"))
root <- dirname(dirname(here))
data_dir <- path(root,"test",basin,"lumped")
args <- commandArgs(TRUE)
stopifnot(length(args)==1L || (length(args)==3L && args[2]=="--exe"))
exe <- if (length(args)==3L) normalizePath(args[3],mustWork=TRUE) else path(root,"bin","fuse.exe")
out <- path.expand(args[1])
if (!dir.create(out,recursive=TRUE,showWarnings=FALSE)) stop("Need a NEW output directory")
out <- normalizePath(out)
cfg0 <- json(path(here,"cases.json"))$phase
# Exported state/flux netCDF arrays are float32: absolute ledger tolerance
# 1e-4 mm covers rounding in two states and one flux (<100 mm in this test).
tol <- 1e-4
p <- numeric(180); p[21:26] <- c(10,12,15,20,6,10)
temp <- rep(15,180)
# Immediately adjacent IEEE float32 values around the exactly representable threshold 1.
temp[21:25] <- c(1-2^-24,1,1+2^-23,-2,1)

test <- function(id, mixed=FALSE, additive=FALSE) {
  w <- path(out,id); dir.create(w); prev <- setwd(w); on.exit(setwd(prev))
  on.exit(unlink(list.files(w,"_daymet_qobs_merged.*[.]nc$",full.names=TRUE)),add=TRUE)
  cfg <- cfg0
  cfg$params <- list(PXTEMP=1,MBASE=3,OPG=1,LAPSE=-5,
                     RFERR_MLT=1.001, RFERR_ADD=-1)
  invisible(prepare(cfg,FALSE)); ctl <- configure(cfg,FALSE)
  if (additive) {
    f <- one(".","Decisions"); a <- lines(f)
    a[2] <- sub("multiplc_e","additive_e",a[2],fixed=TRUE); writeLines(a,f)
  }
  with_nc(elev,function(d) {
    n <- length(getvar(d,"area_frac"))
    af <- numeric(n); af[1:3] <- c(.25,.5,.25)
    z <- numeric(n); if (mixed) z[1:3] <- c(-200,0,200)
    ncvar_put(d,"area_frac",af); ncvar_put(d,"mean_elev",z)
  },TRUE)
  f <- one(".","_daymet_qobs_merged[.]nc$")
  with_nc(f,function(d) {
    ix <- match(times(cfg),getvar(d,"time"))
    stopifnot(!anyNA(ix))
    ncvar_put(d,"prcp",p,c(1,ix[1]),c(1,180))
    ncvar_put(d,"temp",temp,c(1,ix[1]),c(1,180))
    ncvar_put(d,"pet_oudin",numeric(180),c(1,ix[1]),c(1,180))
  },TRUE)
  st <- system2(exe,c("-d",basin,"-c",ctl,"-m","def"),stdout="log",stderr="log",timeout=120)
  stopifnot(st==0,any(trimws(lines("log"))=="Done"))
  bands <- with_nc(elev,function(d) list(z=getvar(d,"mean_elev"),af=getvar(d,"area_frac")))
  a <- with_nc(one(".","runs_def[.]nc$"),function(d) {
    list(p=getvar(d,"ppt"),t=getvar(d,"temp"),eff=getvar(d,"eff_ppt"),
         swe=matrix(getvar(d,"swe_z"),nrow=length(bands$af)),time=getvar(d,"time"))
  })
  stopifnot(identical(a$time,times(cfg)),identical(a$p,p),identical(a$t,temp),
            all(is.finite(a$swe)),all(a$swe>=0))
  dz <- bands$z-sum(bands$af*bands$z)
  zfactor <- ifelse(dz>0,1+dz/1000,1/(1-dz/1000))
  adj <- outer(zfactor,p)
  adj <- if (additive) pmax(adj-1,0) else adj*1.001
  tb <- outer(dz*(-5)/1000,temp,"+")
  snow <- adj*(tb<1) # independent convention; equality is rain
  rain <- adj-snow
  swe_delta <- a$swe[,-1,drop=FALSE]-a$swe[,-ncol(a$swe),drop=FALSE]
  target_p <- as.numeric(crossprod(bands$af,adj))
  snow_delta <- as.numeric(crossprod(bands$af,swe_delta))
  ledger <- target_p[-length(target_p)]-head(a$eff,-1)-snow_delta
  no_melt <- 21:25
  expected_rain <- as.numeric(crossprod(bands$af,rain))
  active <- bands$af>0
  write.csv(data.frame(day=seq_along(ledger),temp= head(temp,-1),raw_p= head(p,-1),
      corrected_p=head(target_p,-1),expected_rain=head(expected_rain,-1),
      eff=head(a$eff,-1),snow_delta=snow_delta,residual=ledger), "ledger.csv",row.names=FALSE)
  saveRDS(a,"daily.rds")
  stopifnot(max(abs(ledger))<tol,
    max(abs(swe_delta[active,no_melt,drop=FALSE]-snow[active,no_melt,drop=FALSE]))<tol,
    max(abs(a$eff[no_melt]-expected_rain[no_melt]))<tol,
    all(a$swe[active,26]>0 | rowSums(snow[active,no_melt,drop=FALSE])==0),
    a$eff[26]>expected_rain[26],max(a$swe[active,180])<tol)
  data.frame(test=id,status="PASS",max_ledger_mm=max(abs(ledger)),expected_input_mm=sum(target_p),effective_mm=sum(a$eff),detail="")
}
rows <- list()
for (mixed in c(FALSE,TRUE)) for (additive in c(FALSE,TRUE)) {
  id <- paste(if(mixed) "mixed" else "flat",if(additive) "additive" else "multiplicative",sep="_")
  rows[[id]] <- tryCatch(test(id,mixed,additive),error=function(e)
    data.frame(test=id,status="FAIL",max_ledger_mm=NA_real_,expected_input_mm=NA_real_,effective_mm=NA_real_,detail=conditionMessage(e)))
  cat(rows[[id]]$status,id,rows[[id]]$max_ledger_mm,rows[[id]]$detail,"\n")
}
tab <- do.call(rbind,rows)
write.csv(tab,path(out,"status.csv"),row.names=FALSE)
if (any(tab$status=="FAIL")) quit(status=1)
