# Extend the three-way comparison definitions only in a four-way process.
four_members <- c(three_members,"cvodes")
four_pairs <- c(three_comparisons,list(c("cvodes","legacy"),c("cvodes","modern"),
                                       c("differentiable","cvodes")))
four_settings <- function(member,tol) {
  require_that(identical(names(tol),c("rtol","atol","qatol")) &&
               is.numeric(tol) && all(is.finite(tol) & tol>0),"Invalid CVODES tolerances")
  if(member=="cvodes") return(c('[differentiable_solver]','backend = "cvodes"',
    sprintf("cvodes_%s = %.17e",names(tol),tol)))
  if(member=="differentiable") return(c('[differentiable_solver]','backend = "implicit_euler"',
    'euler_substeps = 1','err_iter_func = 1.0e-12','err_iter_dx = 1.0e-12'))
  character()
}

verify_backend <- function(file,member,tol) {
  nc <- ncdf4::nc_open(file)
  on.exit(ncdf4::nc_close(nc))
  attr0 <- function(key) ncdf4::ncatt_get(nc,0,key)$value
  if(member=="cvodes") {
    require_that(identical(attr0("soil_solver"),"cvodes") && grepl("BDF",attr0("cvodes_method"),fixed=TRUE),
                 "Expected CVODES BDF")
    actual <- c(attr0("cvodes_rtol"),attr0("cvodes_atol_mm"),attr0("cvodes_qatol_mm"))
    require_that(length(actual)==3L && all(abs(actual/tol-1)<1e-12),"CVODES tolerances differ")
  } else if(member=="differentiable") {
    require_that(identical(attr0("soil_solver"),"implicit_euler") && attr0("euler_substeps")==1,
                 "Expected single-step implicit Euler")
  }
}

# Verify all per-interval adaptive counters against the independent run summaries.
read_adaptive_work <- function(file,solver,n) {
  nc <- ncdf4::nc_open(file)
  on.exit(ncdf4::nc_close(nc))
  map <- c(num_funcs="mean_nfuncs",numjacobian="mean_njacob",sub_accept="mean_accept",
           sub_reject="mean_reject",sub_noconv="mean_noconv")
  result <- list()
  for(k in names(map)) {
    v <- nc_read(nc,k)
    require_that(length(v)==n && all(is.finite(v) & v>=0 & v==floor(v)) &&
                 (k!="sub_accept" || all(v>0)) &&
                 abs(mean(v)-solver[[map[[k]]]])<=2e-7*max(1,mean(v)),paste("Invalid adaptive counter",k))
    result[[k]] <- v
  }
  result
}
