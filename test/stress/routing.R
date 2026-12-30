#!/usr/bin/env Rscript
# See ROUTING.md. Run from the repository root.
here <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])))
repo <- dirname(dirname(here))
scripts <- file.path(here,paste0(c("stress_helpers","diagnostics","three_way_helpers",
                       "four_way_helpers","qbsat_direct","routing_grid","routing_pairs","routing_summary"),".R"))
for(s in scripts) source(s)
Sys.setenv(OMP_NUM_THREADS="1")
args <- commandArgs(TRUE)
stopifnot(length(args)==1L,args %in% c("grid","pilot","full","report","smoke"))
build <- Sys.getenv("FUSE_BUILD",file.path(repo,"cmake-build"))
if(args=="grid") {
  grid_test(file.path(build,"rt-bin","routing_stress"),make_dir(file.path(build,"rt1")))
  quit(status=0)
}
exe <- normalizePath(Sys.getenv("FUSE_EXE",file.path(repo,"bin","fuse.exe")),mustWork=TRUE)
templates <- file.path(repo,"test/CAN_05BB001/lumped/settings")
if(args=="smoke") {
  source(file.path(here,"routing_smoke.R"))
  quit(status=0)
}
base <- normalizePath(Sys.getenv("CENTURY_DIR","~/data/fuse/century"),mustWork=TRUE)
ref <- normalizePath(Sys.getenv("RT_REFERENCE",file.path(base,"stress",
              "fourway_112x100_qbsat_direct_core","experiment.rds")),mustWork=TRUE)
basins <- readLines(file.path(here,"century_basins.txt"))
stopifnot(length(basins)==112L)
workers <- as.integer(Sys.getenv("RT_WORKERS","6"))
stopifnot(is.finite(workers),workers>=1)
out <- make_dir(Sys.getenv("RT_OUT",file.path(base,"stress","routing_pairs")))
ctx <- prepare_pairs(ref,base,exe,templates,out,basins,c(scripts,file.path(here,"routing.R")))
stopifnot(nrow(ctx$e)>=5L)
ids <- if(args=="pilot") 1:5 else seq_len(nrow(ctx$e))
cat(length(basins),"basins,",length(ids),"vectors,",2*length(basins)*length(ids),"simulations\n")
if(args!="report") run_pairs(ctx,ids,out,workers)
report_pairs(basins,ids,out,if(args=="pilot") "pilot" else "full")
