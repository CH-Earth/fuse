#!/usr/bin/env Rscript
# Independent manufactured water ledgers + routing oracle + NetCDF contracts.
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1])
script_dir <- dirname(normalizePath(script))
source(file.path(script_dir,"stress_helpers.R"))
source(file.path(script_dir,"diagnostics.R"))
near <- function(x,y,tol=1e-10) stopifnot(length(x)==length(y),all(abs(x-y)<=tol))
expect_error <- function(expr) stopifnot(inherits(tryCatch(force(expr),error=identity),"error"))
get <- function(b,k) subset(b$steps,component==k)
summary_row <- function(b,k,scope="available")
  b$summary[b$summary$component==k & b$summary$scope==scope,,drop=FALSE]

# Nonuniform forcing, independent manufactured stores, two different bands,
# nonzero snow accumulation/melt, runoff components and a nonzero routing tail.
# All rates are constructed BEFORE states; no flux is inferred from the stores.
fixture <- function(dt=rep(1,5),implementation="modern",routing="rout_gamma") {
  n <- length(dt)
  theta <- c(RFERR_MLT=1,OPG=0,TIMEDELAY=3)
  w <- c(.25,.75); z <- c(100,300)
  p <- c(10,3,12,0,9)
  acc <- rbind(c(4,0,6,0,3),c(2,0,4,0,2))
  melt <- rbind(c(0,2,0,4,1),c(0,1,0,3,1))
  bs <- t(apply(sweep(acc-melt,2,dt,"*"),1,cumsum))
  eff <- p-as.numeric(crossprod(w,acc-melt))
  e1 <- c(1,.5,1,2,1); e2 <- rep(.5,n)
  surf <- c(1,0,2,0,1); uo <- rep(.25,n); inter <- rep(.5,n)
  perc <- c(1,2,1,1,1); base <- rep(.2,n); lo <- rep(.05,n)
  q <- surf+uo+inter+base+lo
  u <- 20+cumsum((eff-e1-surf-uo-inter-perc)*dt)
  l <- 100+cumsum((perc-e2-base-lo)*dt)
  s <- as.numeric(crossprod(w,bs))
  k <- if(routing=="no_routing") 1 else gamma_kernel(theta[["TIMEDELAY"]],implementation,dt[1])$weights
  # Independent padded causal filter, not the production diagnostic loops.
  qout <- tail(as.numeric(stats::filter(c(rep(0,length(k)-1L),q*dt),
                                         k,sides=1,method="convolution")),n)/dt
  x <- list(time=cumsum(dt)-dt/2,dt_days=dt,state_timing="end_of_interval",
            ppt=p,eff_ppt=eff,evap_1=e1,evap_2=e2,qsurf=surf,oflow_1=uo,qintf_1=inter,
            qperc_12=perc,qbase_2=base,oflow_2=lo,q_instnt=q,q_routed=qout,
            watr_1=u,watr_2=l,swe_tot=s,swe_z=bs,snwacml_z=acc,snwmelt_z=melt)
  if(implementation=="legacy") {
    x$state_timing <- "start_of_interval"
    x$watr_1 <- c(20,head(u,-1)); x$watr_2 <- c(100,head(l,-1))
    x$swe_tot <- c(0,head(s,-1))
    x[c("swe_z","snwacml_z","snwmelt_z")] <- NULL
  }
  list(x=x,theta=theta,w=w,z=z,routing=routing,implementation=implementation)
}
balance <- function(f) water_balance(f$x,f$theta,f$w,f$z,f$implementation,
                                     routing=f$routing,keep_steps=TRUE)
f <- fixture(); b <- balance(f)
stopifnot(all(b$summary$max_abs_residual_mm<1e-10),
          identical(get(b,"soil")$record,2:5),
          identical(get(b,"snow_band_001")$record,1:5),
          b$routing$pending_mm>0)
l <- fixture(implementation="legacy"); bl <- balance(l)
stopifnot(all(bl$summary$max_abs_residual_mm<1e-10),
          identical(get(bl,"soil")$record,1:4),
          !any(startsWith(bl$summary$component,"snow_band_")))
near(summary_row(b,"soil","common")$input_mm,summary_row(bl,"soil","common")$input_mm)
stopifnot(identical(summary_row(b,"soil","common")$first_record,2L),
          identical(summary_row(bl,"soil","common")$last_record,4L))
i <- wb_pair_indices(5L,TRUE,f$x$state_timing,l$x$state_timing)
near(f$x$watr_1[i$a],l$x$watr_1[i$b])
stopifnot(identical(wb_pair_indices(5L,FALSE,f$x$state_timing,l$x$state_timing),
                    list(a=1:5,b=1:5)))
# Nonuniform interval length: rates must be multiplied by each interval's dt.
half <- fixture(c(.5,.25,1,.5,.75),routing="no_routing")
stopifnot(all(balance(half)$summary$max_abs_residual_mm<1e-10))
near(summary_row(balance(half),"soil")$input_mm,sum((half$x$eff_ppt*half$x$dt_days)[-1]))
# First and final interval defects expose off-by-one errors.
f1 <- f; f1$x$eff_ppt[1] <- f1$x$eff_ppt[1]+.25
near(summary_row(balance(f1),"soil")$max_abs_residual_mm,0)
near(get(balance(f1),"snow_transfer")$residual_mm[1],.25)
f5 <- f; f5$x$eff_ppt[5] <- f5$x$eff_ppt[5]+.25
near(tail(get(balance(f5),"soil")$residual_mm,1),-.25)
near(tail(get(balance(f5),"snow")$residual_mm,1),.25)
near(summary_row(balance(f5),"land")$max_abs_residual_mm,0)
near(summary_row(balance(f5),"soil","common")$max_abs_residual_mm,0)
# A state error creates opposite adjacent residuals; signed sum alone hides it.
f3 <- f; f3$x$watr_1[3] <- f3$x$watr_1[3]+2
err <- get(balance(f3),"soil")
near(err$residual_mm,c(0,2,-2,0))
near(summary_row(balance(f3),"soil")$residual_mm,0)
near(summary_row(balance(f3),"soil")$absolute_residual_mm,4)
# A routed outlet error is not absorbed into the independent routing queue.
fr <- f; fr$x$q_routed[5] <- fr$x$q_routed[5]+.125
near(tail(get(balance(fr),"routing")$residual_mm,1),.125)
near(tail(get(balance(fr),"catchment")$residual_mm,1),.125)
near(balance(fr)$routing$storage_mm,b$routing$storage_mm)
# Elevation and precipitation corrections: no area renormalization or
# unadjusted precipitation substitution. Additive correction follows OPG.
near(wb_precip(10,c(OPG=2,RFERR_MLT=1.2),c(.5,.5),c(0,1000)),
     .5*(10/2+20)*1.2)
near(wb_precip(1,c(OPG=2,RFERR_ADD=-1),c(.5,.5),c(0,1000),rainfall_error="additive_e"),.5)
near(wb_precip(c(1,2),c(RFERR_MLT=1.1),NULL,NULL,snow=FALSE),c(1.1,2.2))
bad <- f; bad$x$state_timing <- "unknown"; expect_error(balance(bad))
bad <- f; bad$x$evap_1 <- c(1,NA,1,1,1); expect_error(balance(bad))
bad <- f; bad$x$dt_days[2] <- 2; expect_error(balance(bad))
bad <- f; bad$x$snwmelt_z <- NULL; expect_error(balance(bad))

# Fixed causal convolution with known queue at every end boundary.
y <- gamma_convolution(c(1,2,3),c(.25,.75))
near(y$routed,c(.25,1.25,2.25)); near(y$storage_mm,c(.75,1.5,2.25))
near(y$pending_mm,2.25)
# The earlier daily gamma audit is independent of storage convention.
q <- 1+20*sin(seq_len(1000L)/11)^2+c(100,rep(0,999L))
trajectory <- function(delay,implementation,q) {
  w <- gamma_kernel(delay,implementation)$weights
  ref <- tail(as.numeric(stats::filter(c(rep(0,length(w)-1L),q),w,
                                       sides=1,method="convolution")),length(q))
  list(time=seq_along(q)+.5,q_instnt=as_float(q),q_routed=as_float(ref))
}
for(delay in c(.01,.1,.49,1,3,5)) {
  m <- trajectory(delay,"modern",q); l <- trajectory(delay,"legacy",q)
  a <- routing_audit(m,l,delay,"TEST",1L)
  stopifnot(a$status=="PASS",a$q_instnt_identical,a$delta_scaled_error<=1)
  if(delay==3) stopifnot(a$explanation=="TAIL_TRUNCATION")
  m$q_routed[20] <- m$q_routed[20]+.01
  stopifnot(routing_audit(m,l,delay,"TEST",1L)$status=="FAIL")
}
m <- trajectory(3,"modern",q+1); l <- trajectory(3,"legacy",q)
stopifnot(routing_audit(m,l,3,"TEST",1L)$explanation=="INPUTS_DIFFER")

# Verify output metadata and native numerical-statistic reader on an actual
# NetCDF fixture. No FUSE binary or Century data needed for this test.
require_that(requireNamespace("ncdf4",quietly=TRUE),"Install ncdf4")
file <- tempfile(fileext=".nc")
d <- ncdf4::ncdim_def("par","1",1)
defs <- lapply(c(native_solver_fields,"watr_1"),function(name)
  ncdf4::ncvar_def(name,"1",list(d),prec="float",missval=-9999))
nc <- ncdf4::nc_create(file,defs)
values <- setNames(c(12.5,2.25,1,.125,.0625,7),native_solver_fields)
for(name in names(values)) ncdf4::ncvar_put(nc,name,values[[name]])
stopifnot(wb_timing(nc,"legacy","watr_1")=="start_of_interval")
expect_error(wb_timing(nc,"modern","watr_1"))
ncdf4::ncatt_put(nc,"watr_1","time_sampling","end_of_interval")
stopifnot(wb_timing(nc,"modern","watr_1")=="end_of_interval")
expect_error(wb_timing(nc,"legacy","watr_1"))
ncdf4::nc_close(nc)
stopifnot(identical(read_native_solver(file),values))
unlink(file)
cat("PASS: manufactured component/whole-catchment ledgers, timing, dt, defect injection, routing, elevation correction and metadata.\n")
