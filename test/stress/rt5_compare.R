#!/usr/bin/env Rscript
# Match committed RT2 diagnostics to RT5 without requiring all the daily files.
compare_rt5 <- function(old,new,stage) {
  meta <- function(path) readRDS(file.path(path,"routing_experiment.rds"))
  a <- meta(old)
  b <- meta(new)
  for(k in c("dates","basins","ensemble","rates","routes"))
    if(is.null(a[[k]]) || !identical(a[[k]],b[[k]])) stop("RT2 and RT5 differ in ",k)
  read <- function(path,stage) read.csv(file.path(path,stage,"pairs.csv"),stringsAsFactors=FALSE)
  x <- read(old,"full")
  y <- read(new,stage)
  key <- function(d) paste(d$basin,d$parameter_set,sep="/")
  ids <- b$ensemble$parameter_set
  if(stage=="pilot") ids <- head(ids,5)
  expected <- as.vector(outer(b$basins,ids,paste,sep="/"))
  stopifnot(!anyDuplicated(key(x)),!anyDuplicated(key(y)),setequal(key(y),expected),
            all(key(y) %in% key(x)))
  x <- x[match(key(y),key(x)),]
  stopifnot(all(x$upstream_identical & y$upstream_identical),
            all(x$delay_d==y$delay_d),all(x$evaluation_days==y$evaluation_days),
            all(x$observed_days==y$observed_days))
  rows <- lapply(names(b$routes),function(law) {
    v <- function(d,k) d[[paste0(law,"_",k)]]
    delta <- function(k) v(y,k)-v(x,k)
    oldpeak <- v(x,"peak_mm_day")
    stopifnot(all(v(x,"bins")==v(y,"adaptive_bins")),length(oldpeak)==nrow(y),
              all(abs(oldpeak-v(y,"adaptive_peak_mm_day"))<=5e-7*(1+abs(oldpeak))),
              length(unique(v(y,"bins")))==1)
    data.frame(basin=y$basin,parameter_set=y$parameter_set,delay_d=y$delay_d,law=law,
               adaptive_bins=v(x,"bins"),fixed_bins=v(y,"bins"),
               delta_KGE=delta("KGE"),delta_NSE=delta("NSE"),
               delta_peak_mm_day=delta("peak_mm_day"),delta_peak_day=delta("peak_day"),
               rmse_mm_day=v(y,"horizon_rmse_mm_day"),max_abs_mm_day=v(y,"horizon_max_abs_mm_day"))
  })
  d <- do.call(rbind,rows)
  write.csv(d,file.path(new,stage,"fixed_minus_adaptive.csv"),row.names=FALSE)
  print(aggregate(cbind(rmse_mm_day,max_abs_mm_day)~law,d,median))
  cat("PASS",nrow(d),"matched fixed vs adaptive comparisons\n")
}
if(sys.nframe()==0L) {
  stage <- commandArgs(TRUE)
  stopifnot(length(stage)==1,stage %in% c("pilot","full"))
  base <- file.path(Sys.getenv("CENTURY_DIR","~/data/fuse/century"),"stress")
  compare_rt5(Sys.getenv("RT_OUT",file.path(base,"routing_pairs")),
              Sys.getenv("RT5_OUT",file.path(base,"routing_fixed")),stage)
}
