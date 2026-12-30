# Use one fixture only, isolated from the real Century results.
b <- "CAN_05BB001"
base <- tempfile("rt-smoke-")
dir.create(base)
active_parameters <- three_parameters
local({
  on.exit(unlink(base,recursive=TRUE))
  dest <- make_dir(file.path(base,"domain",b,"lumped/input"))
  src <- file.path(dirname(templates),"input")
  files <- prepared_files(base,b)[c("modern","bands")]
  stopifnot(all(file.copy(file.path(src,basename(files)),dest)))
  bounds <- parameter_bounds(file.path(templates,"fuse_v2","fuse_zConstraints_snow.txt"))
  e <- make_ensemble(1L,1L,bounds)
  e$TIMEDELAY <- 2
  ref <- file.path(base,"reference.rds")
  saveRDS(list(case_names=b,decisions=three_decisions,ensemble=e,direct=list(rates=1.25),
               dates=c("1987-01-01","1989-12-31","1988-01-01","1989-12-31"),
               cvodes_tolerances=c(rtol=1e-8,atol=1e-10,qatol=1e-10),hashes=tools::md5sum(files)),ref)
  out <- make_dir(file.path(base,"results"))
  ctx <- prepare_pairs(ref,base,exe,templates,out,b,scripts)
  run_pairs(ctx,1L,out,1L)
  report_pairs(b,1L,out,"pilot")
  result <- readRDS(file.path(out,"pairs",b,"p0001","result.rds"))
  stopifnot(result$gamma_bins==26,result$lognormal_bins==26,result$hydrograph_rmse_mm_day>0)
  stopifnot(result$gamma_adaptive_bins==9,result$lognormal_adaptive_bins==11,
            result$gamma_horizon_rmse_mm_day>0,result$lognormal_horizon_rmse_mm_day>0)
  ctx <- prepare_pairs(ref,base,exe,templates,out,b,scripts)
  run_pairs(ctx,1L,out,1L)
  report_pairs(b,1L,out,"full")
  # Distinguish allowable outlet changes from changes upstream of routing.
  daily <- readRDS(file.path(out,"pairs",b,"p0001","daily.rds"))$daily
  a <- list(daily=daily$gamma,balance=list(summary=data.frame(component="land",residual=0)))
  z <- a
  z$daily <- daily$lognormal
  check_pair(a,z)
  z$daily$q_instnt[1] <- z$daily$q_instnt[1]+1
  stopifnot(inherits(try(check_pair(a,z),silent=TRUE),"try-error"))
  z <- a
  z$warnings <- "unexpected fallback"
  stopifnot(inherits(try(check_pair(a,z),silent=TRUE),"try-error"))
  writeLines("modified",files["bands"])
  stopifnot(inherits(try(prepare_pairs(ref,base,exe,templates,out,b,scripts),silent=TRUE),"try-error"))
  cat("PASS: mismatch and changed-input detection\n")
})
