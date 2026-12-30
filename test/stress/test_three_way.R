#!/usr/bin/env Rscript
# Manufactured three-member comparison: no model executable required.
script <- sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])
script_dir <- dirname(normalizePath(script))
source(file.path(script_dir,"stress_helpers.R"))
source(file.path(script_dir,"diagnostics.R"))
source(file.path(script_dir,"three_way_helpers.R"))
source(file.path(script_dir,"three_way_plots.R"))
source(file.path(script_dir,"manifest_helpers.R"))
source(file.path(script_dir,"century_summary.R"))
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
  stopifnot(identical(substr(d[2:if(k=="legacy") 10 else 12],1,10),
                      if(k=="legacy") head(three_decisions,-2) else three_decisions))
  stopifnot(grepl("^[01] ", d[if(k=="legacy") 11 else 13]))
  direct <- config
  direct$direct <- TRUE
  wd <- make_dir(file.path(folder,paste0(k,"_direct")))
  write_controls(wd,k,"CAN_05BB001",theta,folder,direct,if(k=="legacy") c(1,1) else c(0,1))
  dd <- read_lines(file.path(wd,"fuse_zDecisions_2.txt"))
  if(k!="legacy") substr(d[12],1,10) <- "direct_qbs"
  stopifnot(identical(dd,d))
  if(k!="legacy") {
    c <- read_lines(file.path(w,ctl))
    stopifnot(any(c==paste0('physics_mode = "',selected_physics(k),'"')),
              any(grepl("^numerics_file",c))==(k=="modern"))
  }
}
cat("PASS: common parameter ensemble and structure; distinct physics controls\n")

# Reproduce a mixed NaN / NetCDF fill-value observation record. Stage both
# layouts, verify the exact observation mask and finite values, then exercise
# reuse of the staged legacy file and rejection of genuine discrepancies.
obs_folder <- make_dir(file.path(folder,"observations"))
obs_time <- daily_axis("2000-01-01","2000-01-05")
obs_expected <- c(.25,NA_real_,NA_real_,.5,0)
obs_files <- setNames(file.path(obs_folder,c("modern.nc","legacy.nc","bands.nc")),
                      c("modern","legacy","bands"))
write_obs_fixture <- function(file,legacy) {
  td <- ncdf4::ncdim_def("time","days since 1950-01-01",obs_time)
  bd <- ncdf4::ncdim_def("bounds","",1:2,create_dimvar=FALSE)
  nd <- ncdf4::ncdim_def("nobs","1",1)
  spatial <- if(legacy) list(ncdf4::ncdim_def("longitude","degrees_east",0),
                             ncdf4::ncdim_def("latitude","degrees_north",0)) else
    list(ncdf4::ncdim_def("hru","1",1))
  met <- lapply(c("prcp","temp","pet_oudin"),function(k)
    ncdf4::ncvar_def(k,"",c(spatial,list(td)),missval=-9999,prec="float"))
  nc <- ncdf4::nc_create(file,c(met,list(
    ncdf4::ncvar_def("time_bnds","days since 1950-01-01",list(bd,td),prec="double"),
    ncdf4::ncvar_def("runoff_obs","mm/day",list(nd,td),missval=-9999,prec="float"))))
  on.exit(ncdf4::nc_close(nc))
  for(k in c("prcp","temp","pet_oudin")) ncdf4::ncvar_put(nc,k,rep(1,5))
  ncdf4::ncvar_put(nc,"time_bnds",rbind(obs_time-.5,obs_time+.5))
  ncdf4::ncvar_put(nc,"runoff_obs",c(.25,NaN,-9999,.5,0))
}
write_obs_fixture(obs_files["modern"],FALSE)
write_obs_fixture(obs_files["legacy"],TRUE)
band_dim <- ncdf4::ncdim_def("band","1",1)
nc <- ncdf4::nc_create(obs_files["bands"],list(
  ncdf4::ncvar_def("area_frac","1",list(band_dim),prec="double"),
  ncdf4::ncvar_def("mean_elev","m",list(band_dim),prec="double")))
ncdf4::ncvar_put(nc,"area_frac",1)
ncdf4::ncvar_put(nc,"mean_elev",100)
ncdf4::nc_close(nc)
source_hash <- tools::md5sum(obs_files)
stage_folder <- file.path(obs_folder,"staged")
staged_obs <- stage_inputs(obs_files,stage_folder,obs_time)
stopifnot(identical(staged_obs$forcing$q_obs,obs_expected),
          identical(tools::md5sum(obs_files),source_hash),
          identical(stage_inputs(obs_files,stage_folder,obs_time)$forcing$q_obs,obs_expected))
legacy_grid <- file.path(stage_folder,basename(obs_files["legacy"]))
nc <- ncdf4::nc_open(legacy_grid,write=TRUE)
stopifnot(sum(is.nan(nc_read(nc,"runoff_obs")))==1,
          sum(is.nan(nc_read(nc,"grid_q")))==0,
          identical(nc_read_observations(nc,"grid_q"),obs_expected))
ncdf4::ncvar_put(nc,"grid_q",c(.25,-9999,-9999,.75,0))
ncdf4::nc_close(nc)
expect_error(stage_inputs(obs_files,stage_folder,obs_time))
nc <- ncdf4::nc_open(legacy_grid,write=TRUE)
ncdf4::ncvar_put(nc,"grid_q",c(.25,0,-9999,.5,0))
ncdf4::nc_close(nc)
expect_error(stage_inputs(obs_files,stage_folder,obs_time))
nc <- ncdf4::nc_open(legacy_grid,write=TRUE)
nc <- ncdf4::ncvar_add(nc,ncdf4::ncvar_def("invalid_obs","mm/day",
                            list(nc$dim$time),missval=-9999,prec="double"))
ncdf4::ncvar_put(nc,"invalid_obs",c(.25,-9999,-9999,Inf,0))
expect_error(nc_read_observations(nc,"invalid_obs"))
ncdf4::nc_close(nc)
# The generic equality comparison is not relaxed for any other variable.
expect_error(identical_values(c(1,NaN),c(1,NA_real_),"not observations"))
cat("PASS: observation NaN/fill equivalence; exact valid values and missing mask; source files unchanged\n")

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
  qout <- gamma_convolution(q,routing_kernel(theta[["TIMEDELAY"]],conv,1,"rout_gamma",
                            if(k=="differentiable") 5 else NULL)$weights)$routed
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
# Distinct manifests: explicit path, script-relative basename, default,
# invalid CLI, exact planned dimensions, and unchanged ensemble prefix.
stopifnot(basename(parse_stress_cli(c("--pilot"),script_dir,"--pilot")$manifest)=="manifest.R",
          basename(parse_stress_cli(c("--manifest","manifest_century.R","--three-way"),
                                    script_dir,"--three-way")$manifest)=="manifest_century.R")
cm <- parse_stress_cli(c("--manifest",file.path(script_dir,"manifest_century.R"),"--pilot","--three-way"),
                      script_dir,c("--pilot","--three-way"))
stopifnot(identical(cm$flags,c("--pilot","--three-way")))
expect_error(parse_stress_cli(c("--manifest"),script_dir,"--pilot"))
expect_error(parse_stress_cli(c("--manifest","manifest_century.R","--manifest","manifest.R"),
                              script_dir,"--pilot"))
expect_error(parse_stress_cli(c("--manifest","--three-way"),script_dir,"--three-way"))
expect_error(parse_stress_cli("--unknown",script_dir,"--pilot"))
expect_error(validate_stress_report_mode("century",FALSE))
# Manifests are user-editable: test default options and deterministic
# ensemble prefix without imposing local path/date/basin settings.
env1 <- new.env()
stress_manifest_defaults(env1)
stopifnot(env1$report_mode=="detailed",env1$summary_every_batches==1L,
          identical(env1$retain_fallback_trajectories,FALSE),
          identical(head(make_ensemble(1000L,20261226L,bounds),100L),
                    make_ensemble(100L,20261226L,bounds)))
cat("PASS: manifest selection, backwards-compatible options and common ensemble prefix\n")

# Fallback runs beyond the anchor are retained only if enabled.
recovery <- members
recovery$differentiable$solver["mean_noconv"] <- .4
wide <- config; wide$keep_trajectories <- 1L; wide$retain_fallback_trajectories <- TRUE
held <- make_dir(file.path(folder,"fallback"))
fallback_report <- finish_three_way(held,recovery,"TEST",2L,wide)
stopifnot(file.exists(file.path(held,"daily.rds")),
          fallback_report$runs$mean_noconv[fallback_report$runs$implementation=="differentiable"]==.4)
cat("PASS: Century retains differentiable fallback trajectories\n")

# Synthetic two basins plus one planned but not attempted. Include one
# verified triplet, a fallback triplet and a failed member; count fallback
# days against all five simulation records rather than evaluation records.
failed_other <- summarize_three_way(broken,"OTHER",1L,config)
century <- make_dir(file.path(folder,"century"))
archived <- list(implementations=three_members,case_names=c("TEST","OTHER","UNATTEMPTED"),
                 ensemble=ens,dates=c("2000-01-01","2000-01-05","2000-01-03","2000-01-05"))
saveRDS(archived,file.path(century,"experiment.rds"))
reports <- list(report,fallback_report,failed_other)
for(name in c("triplet","runs","comparisons","variables","routing","water_balance")) {
  x <- do.call(rbind,lapply(reports,function(a) a[[name]]))
  write.csv(x,file.path(century,paste0(name,".csv")),row.names=FALSE)
}
wide_report <- analyze_century(century)
g <- subset(wide_report$global_summary,implementation=="differentiable")
b <- subset(wide_report$basin_summary,implementation=="differentiable" & basin=="TEST")
stopifnot(g$planned_runs==24L,g$attempted_runs==3L,g$successful_runs==2L,g$failed_runs==1L,
          g$unattempted_runs==21L,g$verified_triplets==2L,g$routing_passed==2L,
          g$fallback_intervals==2L,g$fallback_simulated_intervals==10L,g$fallback_fraction==.2,
          b$fallback_intervals==2L,b$runs_with_noconv==1L,
          nrow(wide_report$basin_summary)==9L,nrow(wide_report$comparison_summary)==3L,
          nrow(wide_report$failed_runs)==1L,nrow(wide_report$variable_summary)>0L,
          subset(wide_report$basin_summary,basin=="UNATTEMPTED")$attempted_runs==0L,
          file.info(file.path(century,"century_overview.pdf"))$size>1000,
          !dir.exists(file.path(century,"trajectories")),
          !file.exists(file.path(century,"diagnostics.pdf")))
stopifnot(all(is.na(subset(wide_report$global_summary,implementation!="differentiable")$fallback_intervals)),
          nrow(subset(wide_report$worst_cases,metric=="fallback_fraction"))==1L)
cat("PASS: Century pooled and basin summaries, failed/unattempted members, exact fallback counts, one overview PDF\n")
# Before any complete triplet, status/solver tables and the overview
# remain useful; optional comparison files may not exist.
incomplete <- make_dir(file.path(folder,"incomplete"))
saveRDS(archived,file.path(incomplete,"experiment.rds"))
for(name in c("triplet","runs","routing","water_balance"))
  write.csv(failed_other[[name]],file.path(incomplete,paste0(name,".csv")),row.names=FALSE)
early <- analyze_century(incomplete)
stopifnot(nrow(early$comparison_summary)==0L,all(early$global_summary$verified_triplets==0L),
          nrow(early$failed_runs)==1L,file.info(file.path(incomplete,"century_overview.pdf"))$size>1000)
cat("PASS: Century reporting before any verified triplet\n")
# Exercise the four-way path with a deliberate Euler fallback, a CVODES
# convergence retry, a wrong forcing, a missing member and a broken route.
source(file.path(script_dir,"four_way_helpers.R"))
source(file.path(script_dir,"four_way_summary.R"))
three_members <- four_members
three_comparisons <- four_pairs
cfg <- config
cfg$four_way <- TRUE
cfg$cvodes_tolerances <- c(rtol=1e-8,atol=1e-10,qatol=1e-10)
cfg$keep_trajectories <- 0L
cfg$retain_fallback_trajectories <- TRUE
for(k in c("differentiable","cvodes")) {
  dir <- make_dir(file.path(folder,"controls",k))
  ctl <- write_controls(dir,k,"CAN_05BB001",theta,folder,cfg,c(0,1))
  lines <- read_lines(file.path(dir,ctl))
  stopifnot(all(four_settings(k,cfg$cvodes_tolerances) %in% lines),!any(grepl("^numerics_file",lines)))
}
m <- members
m$cvodes <- members$modern
m$cvodes$daily$q_routed <- members$differentiable$daily$q_routed
m$cvodes$directory <- make_dir(file.path(folder,"cvodes"))
m$cvodes$solver["maxnum_iter"] <- NA_real_
m$cvodes$solver["mean_noconv"] <- .4
m$cvodes$elapsed <- 2
m$differentiable$solver["mean_noconv"] <- .2
qdir <- make_dir(file.path(folder,"quartet"))
q <- finish_three_way(qdir,m,"TEST",1L,cfg)
stopifnot(q$quartet$status=="QUARTET",q$quartet$routing_passed,nrow(q$variables)==90L,
          nrow(q$comparisons)==6L,file.exists(file.path(qdir,"daily.rds")))
x <- solver_pairs(q$quartet,q$runs[4:1,],q$routing,q$comparisons,q$variables,5)
stopifnot(x$euler_fallback_intervals==1,x$cvodes_nonlinear_failures==2,x$runtime_ratio==2)
near(x$qperc_12_rmse,.25)
bad <- m
bad$cvodes$daily$eff_ppt[2] <- bad$cvodes$daily$eff_ppt[2]+1e-8
stopifnot(summarize_three_way(bad,"TEST",2L,cfg)$triplet$status=="QUARTET")
bad$cvodes$daily$eff_ppt[2] <- 123
expect_error(summarize_three_way(bad,"TEST",2L,cfg))
bad <- m
bad$cvodes$daily$q_routed[2] <- 123
r <- finish_three_way(make_dir(file.path(folder,"badroute")),bad,"TEST",2L,cfg)
stopifnot(!r$quartet$routing_passed,is.null(r$comparisons),is.null(r$variables))
bad$cvodes <- broken$differentiable
f <- finish_three_way(make_dir(file.path(folder,"failed")),bad,"TEST",3L,cfg)
stopifnot(f$quartet$status=="FAILED",is.null(f$comparisons))
archived$implementations <- four_members
saveRDS(archived,file.path(qdir,"experiment.rds"))
for(name in c("quartet","runs","comparisons","variables","routing","water_balance"))
  write.csv(rbind(q[[name]],r[[name]],f[[name]]),file.path(qdir,paste0(name,".csv")),row.names=FALSE)
a <- analyze_century(qdir)
stopifnot(nrow(a$solver_pairs)==1L,nrow(a$failed_quartets)==2L,
          nrow(a$comparison_summary)==6L,a$solver_summary$quartets[2]==0L,
          is.na(a$global_summary$fallback_intervals[4]),is.na(a$global_summary$max_newton_iterations[4]))
cat("PASS: four-way contracts, failed and unaudited groups, solver accounting and paired runtime\n")
unlink(folder,recursive=TRUE)
cat("PASS: trajectory/ensemble PDFs and durable triplet summaries\n")
