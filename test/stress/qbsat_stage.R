args <- commandArgs(TRUE)
old <- args[1]
stopifnot(requireNamespace("ncdf4",quietly=TRUE))
ref <- readRDS(file.path(old,"experiment.rds"))
e <- ref$ensemble
s <- read.csv(file.path(old,"century_global_summary.csv"))
stopifnot(is.null(ref$direct),length(ref$case_names)==112L,identical(readLines("century_basins.txt"),ref$case_names),
          nrow(e)==100L,all(e$parameter_set==1:100),nrow(s)==4L,
          all(s$successful_runs==11200 & s$verified_quartets==11200 & s$routing_passed==11200))
for(b in ref$case_names) {
  files <- file.path(old,"quartets",b,sprintf("p%04d",1:100),"result.rds")
  if(!all(file.exists(files))) stop("TOPMODEL checkpoints missing for ",b)
}
for(exe in c("fuse.exe","fuse-legacy.exe")) {
  h <- ref$hashes[basename(names(ref$hashes))==exe]
  stopifnot(length(h)==1,unname(h)==unname(tools::md5sum(exe)))
}
if(!file.exists("topmodel.bin")) {
  x <- as.matrix(e[c("MAXWATR_2","BASERTE","LOGLAMB","TISHAPE","QB_POWR")])
  stopifnot(all(is.finite(x)))
  writeBin(as.double(t(x)),"topmodel.bin",size=8)
} else {
  source("qbsat_direct.R")
  three_parameters <- setdiff(names(e),"parameter_set")
  rates <- readBin("qbsat.bin","double",101)
  stopifnot(length(rates)==100L,all(is.finite(rates) & rates>0))
  d <- e[direct_names(three_parameters)]
  d$BASERTE <- rates
  direct_file("direct.nc",d)
  cat("Validated 100 double-precision rates. Range:",range(rates),"mm/day. Below 0.001:",sum(rates<0.001),"\n")
}
