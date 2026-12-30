# Convert the *actual* 18-parameter reference ensemble into 16 active parameters.
# Use a double NetCDF variable for the rate, even for values below 0.001 mm/d.
direct_names <- function(n) setdiff(n,c("LOGLAMB","TISHAPE"))
direct_vector <- function(theta,rate) {
  x <- theta[direct_names(names(theta))]
  x["BASERTE"] <- rate
  x
}
direct_file <- function(path,d) {
  if(!file.exists(path)) {
    temp <- tempfile(tmpdir=dirname(path))
    on.exit(unlink(temp))
    dim <- ncdf4::ncdim_def("par","1",seq_len(nrow(d)))
    vars <- lapply(names(d),function(k) ncdf4::ncvar_def(k,"",list(dim),prec="double"))
    nc <- ncdf4::nc_create(temp,vars)
    tryCatch(for(k in names(d)) ncdf4::ncvar_put(nc,k,d[[k]]),finally=ncdf4::nc_close(nc))
    stopifnot(file.rename(temp,path))
  }
  nc <- ncdf4::nc_open(path)
  on.exit(ncdf4::nc_close(nc),add=TRUE)
  stopifnot(setequal(names(nc$var),names(d)))
  for(k in names(d))
    stopifnot(nc$var[[k]]$prec=="double",
              identical(as.numeric(ncdf4::ncvar_get(nc,k)),as.numeric(d[[k]])))
}
setup_direct <- function(old,signature,folder) {
  ref <- readRDS(file.path(old,"experiment.rds"))
  keys <- c("case_names","ensemble","dates","decisions","implementations","cvodes_tolerances",
            "keep_trajectories","retain_fallback_trajectories")
  for(k in keys) if(is.null(ref[[k]]) || !identical(ref[[k]],signature[[k]]))
    stop("Different TOPMODEL experiment setting: ",k)
  # Input/template hashes must match. The runner changes, the executables do not.
  for(k in names(ref$hashes)) {
    if(grepl("[.]R$",k)) next
    x <- if(grepl("[.]exe$",k)) file.path(folder,basename(k)) else k
    if(!identical(unname(signature$hashes[x]),unname(ref$hashes[k])))
      stop("Different TOPMODEL executable or input: ",k)
  }
  e <- ref$ensemble
  stopifnot(nrow(e)==100L,all(e$parameter_set==1:100),length(ref$case_names)==112L,
            identical(names(e),c("parameter_set",three_parameters)),
            all(as.numeric(e$BASERTE)>0))
  rates <- readBin(file.path(folder,"qbsat.bin"),"double",n=101L,size=8)
  stopifnot(length(rates)==100L,all(is.finite(rates) & rates>0))
  d <- e[direct_names(three_parameters)]
  d$BASERTE <- rates
  path <- file.path(folder,"direct.nc")
  direct_file(path,d)
  list(file=path,rates=rates)
}
# The input file is double. FUSE's parameter echo in NetCDF is normally float.
# Validate every active parameter, then also check the full-precision log vector.
check_direct_output <- function(path,theta,log) {
  nc <- ncdf4::nc_open(path)
  on.exit(ncdf4::nc_close(nc))
  for(k in names(theta)) {
    v <- names(nc$var)[toupper(names(nc$var))==k]
    require_that(length(v)==1L,paste("Missing direct parameter",k))
    target <- theta[[k]]
    if(nc$var[[v]]$prec=="float") target <- readBin(writeBin(as.double(target),raw(),size=4),"double",1L,size=4)
    require_that(identical(as.numeric(ncdf4::ncvar_get(nc,v)),as.numeric(target)),
                 paste("Direct parameter echo differs:",k))
  }
  marker <- grep("Parameter set added to data structure:",log,fixed=TRUE)
  require_that(length(marker)>0L,"No working-precision direct parameter log")
  line <- trimws(log[marker[1]+1L])
  actual <- as.numeric(strsplit(line,"[[:space:]]+")[[1]])
  require_that(length(actual)==length(theta) && all(is.finite(actual)) &&
               all(abs(actual-theta)<=8*.Machine$double.eps*abs(theta)),
               "Wrong active direct vector or rounded BASERTE")
  theta
}
