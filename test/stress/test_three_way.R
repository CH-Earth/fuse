#!/usr/bin/env Rscript
# Manufactured three-member comparison: no model executable required.
script <- sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])
script_dir <- dirname(normalizePath(script))
source(file.path(script_dir,"stress_helpers.R"))
source(file.path(script_dir,"diagnostics.R"))
source(file.path(script_dir,"three_way_helpers.R"))
source(file.path(script_dir,"three_way_plots.R"))
# Any graphics warning is a test failure.
options(warn=2)
near <- function(a,b,tol=1e-10) stopifnot(length(a)==length(b),all(abs(a-b)<=tol))
expect_error <- function(expr) stopifnot(inherits(tryCatch(force(expr),error=identity),"error"))
active_parameters <- three_parameters
state_fields <- three_states
flux_fields <- three_fluxes
output_fields <- c("ppt","temp","pet","q_obs",state_fields,flux_fields,solver_fields,
                   "swe_z","swe_tot","snwacml_z","snwmelt_z")
template_root <- file.path(dirname(dirname(script_dir)),"test/CAN_05BB001/lumped/settings")
bounds <- parameter_bounds(file.path(template_root,"fuse_v2","fuse_zConstraints_snow.txt"))
stopifnot(identical(bounds,parameter_bounds(file.path(template_root,"fuse_v1","fuse_zConstraints_snow.txt"))))
ens <- make_ensemble(8L,20261226L,bounds)
stopifnot(identical(ens,make_ensemble(8L,20261226L,bounds)),
          identical(names(ens),c("parameter_set",three_parameters)))
theta <- setNames(as.numeric(unlist(ens[1,three_parameters],use.names=FALSE)),three_parameters)
folder <- make_dir(tempfile("three-way-"))
pf <- file.path(folder,"parameters.nc")
write_parameter_file(ens,pf); verify_parameter_file(ens,pf)

config <- list(template_root=template_root,decisions=three_decisions,start_date="2000-01-01",
               last_date="2000-01-05",eval_start="2000-01-01",eval_last="2000-01-05",
               eval_time=100.5+0:4,keep_trajectories=5L)
for(k in three_members) {
  w <- make_dir(file.path(folder,k))
  ctl <- write_controls(w,k,"CAN_05BB001",theta,folder,config,
                        if(k=="legacy") c(1,1) else c(0,1))
  d <- read_lines(file.path(w,"fuse_zDecisions_2.txt"))
  stopifnot(identical(substr(d[2:if(k=="legacy") 10 else 11],1,10),
                      if(k=="legacy") head(three_decisions,-1) else three_decisions))
  if(k!="legacy") {
    c <- read_lines(file.path(w,ctl))
    stopifnot(any(c==paste0('physics_mode = "',selected_physics(k),'"')),
              any(grepl("^numerics_file",c))==(k=="modern"))
  }
}
cat("PASS: common parameter ensemble and structure; distinct physics controls\n")

# Manufacture fluxes before states. Predictor differs only in storage offset
# and drainage: states are deliberately not row-aligned in the legacy member.
fixture <- function(k) {
  n <- 5L; conv <- output_convention(k); dt <- rep(1,n)
  p <- c(4,5,3,6,4); e <- rep(1,n); surf <- rep(1,n)
  perc <- if(k=="differentiable") rep(1.25,n) else rep(1,n)
  base <- rep(.5,n); q <- surf+base; z <- rep(0,n)
  u0 <- if(k=="differentiable") 22 else 20
  u <- u0+cumsum(p-e-surf-perc); l <- 100+cumsum(perc-base)
  # Independent causal reference from the discrete gamma kernel.
  qout <- gamma_convolution(q,gamma_kernel(theta[["TIMEDELAY"]],conv)$weights)$routed
  d <- list(time=config$eval_time,dt_days=dt,state_timing="end_of_interval",
            weights=1,elevation=100,ppt=p,temp=rep(10,n),pet=rep(3,n),q_obs=c(.2,.4,.5,.6,.7),
            watr_1=u,watr_2=l,swe_tot=z,eff_ppt=p,satarea=rep(.2,n),evap_1=e,evap_2=z,
            qsurf=surf,qintf_1=z,qperc_12=perc,qbase_2=base,oflow_1=z,oflow_2=z,q_instnt=q,q_routed=qout,
            swe_z=matrix(z,1),snwacml_z=matrix(z,1),snwmelt_z=matrix(z,1))
  if(k=="legacy") {
    d$state_timing <- "start_of_interval"
    d$watr_1 <- c(u0,head(u,-1)); d$watr_2 <- c(100,head(l,-1))
    d[c("swe_z","snwacml_z","snwmelt_z")] <- NULL
  }
  d
}
daily <- setNames(lapply(three_members,fixture),three_members)
a <- three_aligned(daily,"watr_1")
near(a$time,101:104)
near(a$values[,"legacy"],a$values[,"modern"])
near(a$values[,"differentiable"]-a$values[,"modern"],2-.25*(1:4))
v <- three_variable_metrics(daily,"TEST",1L)
s <- subset(v,variable=="watr_1" & comparison=="modern_vs_legacy")
stopifnot(s$rmse==0,s$compared_records==4L,is.na(s$volume_difference_mm))
s <- subset(v,variable=="qperc_12" & comparison=="differentiable_vs_modern")
near(s$rmse,.25);near(s$volume_difference_mm,1.25)
stopifnot(s$compared_records==5L,all(is.na(v$volume_difference_mm[v$variable=="satarea"])))
cat("PASS: common physical boundaries, flux depths, all three comparison directions\n")

members <- setNames(lapply(three_members,function(k)
  list(status="OK",message="",elapsed=1,daily=daily[[k]],parameters=theta,
       solver=setNames(rep(0,length(native_solver_fields)),native_solver_fields),
       native_eval_count=5,native_obs_count=5,directory=file.path(folder,k))),three_members)
report <- summarize_three_way(members,"TEST",1L,config)
stopifnot(report$triplet$status=="TRIPLET",report$triplet$parameters_identical,
          report$triplet$time_identical,nrow(report$comparisons)==3L,nrow(report$runs)==3L,
          all(report$routing$status=="PASS"))
wrong <- members; wrong$differentiable$parameters[["MAXWATR_1"]] <- theta[["MAXWATR_1"]]+1
expect_error(summarize_three_way(wrong,"TEST",1L,config))
wrong <- members; wrong$differentiable$daily$time <- wrong$differentiable$daily$time+1
expect_error(summarize_three_way(wrong,"TEST",1L,config))
broken <- members; broken$differentiable <- list(status="RUN_FAILED",message="fixture failure",
                                                elapsed=1,directory=file.path(folder,"differentiable"))
failed <- summarize_three_way(broken,"TEST",1L,config)
stopifnot(failed$triplet$status=="FAILED",is.null(failed$comparisons),nrow(failed$runs)==3L)
wrong <- members; wrong$differentiable$daily$q_routed[3] <- wrong$differentiable$daily$q_routed[3]+.1
bad_route <- summarize_three_way(wrong,"TEST",1L,config)
stopifnot(bad_route$routing$status[bad_route$routing$implementation=="differentiable"]=="FAIL")
cat("PASS: triplet contracts, failed member and routing discrepancy\n")

# Verify complete PDF creation and retention/discard logic.
pdf_file <- file.path(folder,"test.pdf")
three_trajectory_pdf(pdf_file,daily,"TEST",1L)
stopifnot(file.info(pdf_file)$size>1000)
three_ensemble_pdf(file.path(folder,"ensemble.pdf"),report$comparisons,report$runs,report$water_balance)
stopifnot(file.info(file.path(folder,"ensemble.pdf"))$size>1000)
for(k in three_members) writeLines("fixture",file.path(folder,k,"runs_idx.nc"))
retained <- make_dir(file.path(folder,"retained"))
invisible(finish_three_way(retained,members,"TEST",1L,config))
stopifnot(file.exists(file.path(retained,"daily.rds")),file.exists(file.path(retained,"result.rds")))
discarded <- make_dir(file.path(folder,"discarded"))
invisible(finish_three_way(discarded,members,"TEST",6L,config))
stopifnot(!file.exists(file.path(discarded,"daily.rds")),file.exists(file.path(discarded,"parameters.rds")),
          all(!file.exists(file.path(folder,three_members,"runs_idx.nc"))))
unlink(folder,recursive=TRUE)
cat("PASS: trajectory/ensemble PDFs and durable triplet summaries\n")
