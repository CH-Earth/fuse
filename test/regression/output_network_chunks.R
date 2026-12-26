#!/usr/bin/env Rscript
# mizuRoute reach-output parity including partial chunks on the bundled
# 52-reach hydrofabric. Isolated copies; no repository files are modified.
# Usage: Rscript test/regression/output_network_chunks.R NEW_OUTPUT [--exe PATH]
here <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])))
source(file.path(here,"io.R"))
root <- dirname(dirname(here)); data_dir <- path(root,"test",basin,"lumped")
dist <- path(root,"test",basin,"distributed")
args <- commandArgs(TRUE)
stopifnot(length(args)==1L || (length(args)==3L && args[2]=="--exe"))
exe <- if(length(args)==3L) normalizePath(args[3],mustWork=TRUE) else path(root,"bin","fuse.exe")
out <- path.expand(args[1])
if(!dir.create(out,recursive=TRUE,showWarnings=FALSE)) stop("Need a NEW output directory")
out <- normalizePath(out)
cfg <- json(path(here,"cases.json"))$anchor
arrays <- function(f) with_nc(f,function(d) {
  keys <- unique(c(names(d$var),names(Filter(function(x) isTRUE(x$create_dimvar),d$dim))))
  setNames(lapply(keys,function(k) ncvar_get(d,k,collapse_degen=FALSE,raw_datavals=TRUE)),keys)
})
run <- function(n) {
  w <- path(out,if(n==0) "full" else paste0("chunk",n)); dir.create(w)
  prev <- setwd(w); on.exit(setwd(prev))
  on.exit(unlink(list.files(w,"_daymet_qobs_merged.*[.]nc$",full.names=TRUE)),add=TRUE)
  # The distributed example uses the bundled legacy-shaped forcing file,
  # which is also accepted by the modern reader.
  prepare(cfg,TRUE); ctl <- configure(cfg,FALSE)
  for(f in c("hydrofabric_mizuRoute.nc","lumped_to_hru.nc")) copy_file(path(dist,"input",f),f)
  copy_file(path(dist,"settings","mizuRoute","param.nml.default"),"param.nml.default")
  a <- lines(one(path(dist,"settings","fuse_v2"),"control.*toml"))
  a <- sub('"test/CAN_05BB001/[^"]+"','"./"',a)
  a <- sub("2009-12-31","1987-06-30",a)
  a <- sub("1988-12-31","1987-01-01",a)
  a <- sub("1999-01-31","1987-06-30",a)
  if(n>0) a <- sub("-9999",as.character(n),a)
  writeLines(a,ctl)
  st <- system2(exe,c("-d",basin,"-c",ctl,"-m","def"),stdout="log",stderr="log",timeout=120)
  stopifnot(st==0,any(trimws(lines("log"))=="Done"))
  a <- arrays(one(w,"runs_def[.]nc$")); p <- arrays(one(w,"para_def[.]nc$"))
  write.csv(data.frame(records=length(a$time),valid_dates=sum(abs(a$time)<1e30),reaches=dim(a$q_reach)[2]),
            "records.csv",row.names=FALSE)
  stopifnot(identical(as.numeric(a$time),times(cfg)),
            identical(as.numeric(a$time_bnds),as.numeric(rbind(times(cfg)-.5,times(cfg)+.5))),
            identical(dim(a$q_reach),c(1L,52L,180L)),all(is.finite(a$q_reach)),
            all(a$q_reach>=0),max(a$q_reach)>0)
  saveRDS(list(output=a,parameters=p),"arrays.rds")
  list(output=a,parameters=p)
}
rows <- list(); ref <- NULL
for(n in c(0,1,7,31)) {
  id <- if(n==0) "full" else paste0("chunk",n)
  rows[[id]] <- tryCatch({
    cur <- run(n)
    if(n==0) ref <- cur else {
      stopifnot(!is.null(ref),identical(cur$parameters,ref$parameters,num.eq=FALSE))
      stopifnot(identical(names(cur$output),names(ref$output)))
      for(k in names(cur$output)) if(!identical(cur$output[[k]],ref$output[[k]],num.eq=FALSE)) stop("changed ",k)
    }
    data.frame(test=id,status="PASS",reaches=52L,records=180L,detail="exact reach/runoff/observation/time arrays and parameter/statistic outputs")
  },error=function(e)data.frame(test=id,status="FAIL",reaches=NA_integer_,records=NA_integer_,detail=conditionMessage(e)))
  cat(rows[[id]]$status,id,rows[[id]]$detail,"\n")
}
tab <- do.call(rbind,rows); write.csv(tab,path(out,"status.csv"),row.names=FALSE)
if(any(tab$status=="FAIL")) quit(status=1)
