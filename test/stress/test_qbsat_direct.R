# No FUSE executable needed. Test the actual NetCDF and printed-vector contracts.
script <- sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])
source(file.path(dirname(normalizePath(script)),"qbsat_direct.R"))
require_that <- function(ok,msg) if(!isTRUE(ok)) stop(msg)
check <- function() {
  folder <- tempfile()
  dir.create(folder)
  on.exit(unlink(folder,recursive=TRUE))
  x <- c(MAXWATR_2=250,BASERTE=803,LOGLAMB=7,TISHAPE=2,QB_POWR=3)
  rates <- c(3.107536775989096e-11,0.41303444509261794)
  d <- as.data.frame(t(vapply(rates,function(rate) direct_vector(x,rate),direct_vector(x,1))))
  stopifnot(identical(names(d),c("MAXWATR_2","BASERTE","QB_POWR")),x[["BASERTE"]]==803)
  path <- file.path(folder,"in.nc")
  direct_file(path,d)
  direct_file(path,d)
  changed <- d
  changed$BASERTE[1] <- 0.001
  stopifnot(inherits(try(direct_file(path,changed),silent=TRUE),"try-error"))
  path <- file.path(folder,"echo.nc")
  dim <- ncdf4::ncdim_def("par","1",1L)
  theta <- direct_vector(x,rates[1])
  vars <- lapply(names(theta),function(k) ncdf4::ncvar_def(k,"",list(dim),prec="float"))
  nc <- ncdf4::nc_create(path,vars)
  tryCatch(for(k in names(theta)) ncdf4::ncvar_put(nc,k,theta[[k]]),finally=ncdf4::nc_close(nc))
  log_vector <- function(t) c("Parameter set added to data structure:",paste(sprintf("%.17g",t),collapse=" "))
  stopifnot(identical(check_direct_output(path,theta,log_vector(theta)),theta))
  wrong <- theta
  wrong["BASERTE"] <- wrong["BASERTE"]*(1+1e-10)
  stopifnot(inherits(try(check_direct_output(path,theta,log_vector(wrong)),silent=TRUE),"try-error"))
  cat("PASS: equivalent vector, double NetCDF, resume, single-precision echo and rounded-rate rejection\n")
}
check()
