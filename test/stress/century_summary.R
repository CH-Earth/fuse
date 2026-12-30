# Century-wide reporting: tabular summaries and a fixed-size overview PDF.
# Model execution, flux/state alignment, and individual balance/routing
# calculations remain in the existing three-way stress helpers.
century_q <- function(x,p=.5) {
  x <- x[is.finite(x)]
  if(length(x)) unname(quantile(x,p)) else NA_real_
}
century_max <- function(x) if(any(is.finite(x))) max(x[is.finite(x)]) else NA_real_
century_min <- function(x) if(any(is.finite(x))) min(x[is.finite(x)]) else NA_real_

# Aggregate across successful runs; do not count absent/failed runs as zero
# nonconvergence, and distinguish the full planned ensemble from the pilot.
century_run_stats <- function(runs,routing,triplets,implementation,planned,days) {
  valid <- runs[runs$status=="OK",,drop=FALSE]
  rates <- valid$mean_noconv[is.finite(valid$mean_noconv)]
  # Native differentiable statistics are fractions over the full simulation
  # for each lumped basin. Recover integer counts from float output.
  fallback <- rates[rates>=0 & rates<=1]
  estimate <- implementation=="differentiable" && length(fallback)>0L
  fallback_intervals <- if(estimate) sum(round(fallback*days)) else NA_real_
  audit_ok <- sum(routing$status=="PASS",na.rm=TRUE)
  data.frame(planned_runs=planned,attempted_runs=nrow(runs),successful_runs=nrow(valid),
             failed_runs=nrow(runs)-nrow(valid),unattempted_runs=planned-nrow(runs),
             verified_triplets=sum(triplets$status %in% c("TRIPLET","QUARTET") & triplets$time_identical &
                                   (if("parameters_equivalent" %in% names(triplets))
                                     triplets$parameters_equivalent else triplets$parameters_identical),na.rm=TRUE),
             routing_audits=nrow(routing),routing_passed=audit_ok,routing_not_passed=nrow(routing)-audit_ok,
             runs_with_noconv_stats=length(rates),runs_with_noconv=sum(rates>0),
             mean_noconv=if(length(rates)) mean(rates) else NA_real_,
             max_mean_noconv=century_max(rates),
             runs_with_valid_fallback_stats=if(implementation=="differentiable") length(fallback) else NA_integer_,
             fallback_intervals=fallback_intervals,
             fallback_simulated_intervals=if(estimate) length(fallback)*days else NA_real_,
             fallback_fraction=if(estimate) fallback_intervals/(length(fallback)*days) else NA_real_,
             min_mean_accept=century_min(valid$mean_accept),max_mean_reject=century_max(valid$mean_reject),
             median_rhs_evals=century_q(valid$mean_nfuncs),p95_rhs_evals=century_q(valid$mean_nfuncs,.95),
             median_jacobian_evals=century_q(valid$mean_njacob),p95_jacobian_evals=century_q(valid$mean_njacob,.95),
             max_newton_iterations=century_max(valid$maxnum_iter),
             median_elapsed_s=century_q(valid$elapsed_s),p95_elapsed_s=century_q(valid$elapsed_s,.95),
             min_upper_mm=century_min(valid$min_upper_mm),min_lower_mm=century_min(valid$min_lower_mm),
             max_upper_excess_mm=century_max(valid$max_upper_excess_mm),
             max_et_excess_mm_day=century_max(valid$max_et_excess_mm_day),
             median_abs_soil_residual_mm=century_q(abs(valid$soil_residual_mm)),
             p95_abs_soil_residual_mm=century_q(abs(valid$soil_residual_mm),.95),
             worst_abs_soil_residual_mm=century_max(abs(valid$soil_residual_mm)),
             max_daily_soil_residual_mm=century_max(valid$max_soil_residual_mm))
}

century_balance_stats <- function(water, basin_level=FALSE) {
  if(!nrow(water)) return(data.frame())
  groups <- if(basin_level) split(water,list(water$basin,water$implementation,water$component),drop=TRUE) else
    split(water,list(water$implementation,water$component),drop=TRUE)
  do.call(rbind,lapply(groups,function(x) {
    finite <- which(is.finite(x$max_abs_residual_mm))
    i <- if(length(finite)) finite[which.max(x$max_abs_residual_mm[finite])] else NA_integer_
    out <- data.frame(implementation=x$implementation[1],component=x$component[1],
                 runs=nrow(x),median_signed_mm=century_q(x$residual_mm),
                 median_abs_cumulative_mm=century_q(abs(x$residual_mm)),
                 p95_abs_cumulative_mm=century_q(abs(x$residual_mm),.95),
                 p95_max_daily_mm=century_q(x$max_abs_residual_mm,.95),
                 worst_max_daily_mm=century_max(x$max_abs_residual_mm),
                 worst_basin=x$basin[i],worst_parameter_set=x$parameter_set[i])
    if(basin_level) out <- cbind(basin=x$basin[1],out)
    out
  }))
}

century_comparison_stats <- function(comparisons,rankings) {
  if(!nrow(comparisons)) return(data.frame())
  do.call(rbind,lapply(split(comparisons,comparisons$comparison),function(x) {
    tag <- x$comparison[1]
    rank <- rankings[rankings$comparison==tag,,drop=FALSE]
    finite <- which(is.finite(x$q_rmse))
    i <- if(length(finite)) finite[which.max(x$q_rmse[finite])] else NA_integer_
    data.frame(comparison=tag,basins=length(unique(x$basin)),triplets=nrow(x),
               finite_KGE=sum(is.finite(x$delta_KGE)),
               median_abs_delta_KGE=century_q(abs(x$delta_KGE)),
               p95_abs_delta_KGE=century_q(abs(x$delta_KGE),.95),
               median_q_rmse=century_q(x$q_rmse),p95_q_rmse=century_q(x$q_rmse,.95),
               worst_q_rmse=century_max(x$q_rmse),worst_basin=x$basin[i],
               worst_parameter_set=x$parameter_set[i],
               median_abs_q_volume_difference_mm=century_q(abs(x$q_volume_difference_mm)),
               median_basin_spearman=century_q(rank$spearman),
               median_basin_top5_overlap=century_q(rank$top5_overlap))
  }))
}

century_variable_stats <- function(variables,basin_level=FALSE) {
  if(!nrow(variables)) return(data.frame())
  groups <- if(basin_level) split(variables,list(variables$basin,variables$comparison,variables$variable),drop=TRUE) else
    split(variables,list(variables$comparison,variables$variable),drop=TRUE)
  do.call(rbind,lapply(groups,function(x) {
    finite <- which(is.finite(x$max_abs))
    i <- if(length(finite)) finite[which.max(x$max_abs[finite])] else NA_integer_
    out <- data.frame(comparison=x$comparison[1],variable=x$variable[1],sampling=x$sampling[1],
                     triplets=nrow(x),median_rmse=century_q(x$rmse),p95_rmse=century_q(x$rmse,.95),
                     median_signed_difference=century_q(x$mean_difference),
                     median_abs_volume_difference_mm=century_q(abs(x$volume_difference_mm)),
                     worst_max_abs=century_max(x$max_abs),worst_basin=x$basin[i],
                     worst_parameter_set=x$parameter_set[i],worst_day=x$worst_day[i])
    if(basin_level) out <- cbind(basin=x$basin[1],out)
    out
  }))
}

century_worst <- function(runs,comparisons,n=10L) {
  d <- subset(runs,implementation=="differentiable" & status=="OK")
  rank <- function(x,value,metric,positive=FALSE) {
    ix <- which(is.finite(value) & (!positive | value>0))
    ix <- head(ix[order(-value[ix],x$basin[ix],x$parameter_set[ix])],n)
    data.frame(metric=rep(metric,length(ix)),rank=seq_along(ix),basin=x$basin[ix],
               parameter_set=x$parameter_set[ix],value=value[ix])
  }
  q <- subset(comparisons,comparison=="differentiable_vs_modern")
  do.call(rbind,list(rank(d,d$mean_noconv,"fallback_fraction",TRUE),
                     rank(d,d$maxnum_iter,"max_newton_iterations"),
                     rank(d,abs(d$soil_residual_mm),"abs_soil_residual_mm"),
                     rank(d,d$max_soil_residual_mm,"max_daily_soil_residual_mm"),
                     rank(d,d$max_upper_excess_mm,"upper_excess_mm",TRUE),
                     rank(d,d$max_et_excess_mm_day,"evap_excess_mm_day",TRUE),
                     rank(q,q$q_rmse,"diff_vs_original_q_rmse_mm_day")))
}

# Each box is a distribution across basins, not a separate basin plot.
century_box <- function(x,group,levels,main,ylab,log_depth=FALSE,ylim=NULL) {
  vals <- lapply(levels,function(k) {
    a <- x[group==k & !is.na(group) & is.finite(x)]
    if(log_depth) log10(pmax(1e-12,a)) else a
  })
  names(vals) <- levels
  if(!any(lengths(vals))) {
    plot.new(); title(main=main); text(.5,.5,"No finite results"); return(invisible(NULL))
  }
  boxplot(vals,main=main,ylab=ylab,las=1,cex.axis=.8,col="#b5d4dc",outline=TRUE,ylim=ylim)
}

century_overview <- function(file,basins,global,rankings) {
  pdf(file,width=11,height=8.5,onefile=TRUE)
  on.exit(dev.off())
  par(mfrow=c(2,2),mar=c(3.8,6.3,3,1),mgp=c(4.3,.8,0),oma=c(0,0,2,0))
  impl <- three_members
  barplot(rbind(global$successful_runs,global$failed_runs),names.arg=global$implementation,
          col=c("#277f78","#d48160"),main="Attempted simulations",ylab="Runs",las=1,
          ylim=c(0,1.25*max(1,global$attempted_runs)))
  legend("topright",c("Successful","Failed"),fill=c("#277f78","#d48160"),bty="n",cex=.8)
  dif <- subset(basins,implementation=="differentiable" & is.finite(fallback_fraction))
  if(nrow(dif)) {
    plot(seq_len(nrow(dif)),sort(100*dif$fallback_fraction,decreasing=TRUE),pch=16,cex=.6,
         main="Differentiable fallback across basins",xlab="Basin rank",ylab="Fallback intervals (%)",
         ylim=c(0,max(.001,100*dif$fallback_fraction)),xlim=c(.5,nrow(dif)+.5),
         las=1,mgp=c(3.7,.8,0))
  } else {plot.new(); title("Differentiable fallback across basins"); text(.5,.5,"No finite results")}
  century_box(basins$median_rhs_evals,basins$implementation,impl,"Median RHS evaluations","Evaluations / interval")
  century_box(basins$max_newton_iterations,basins$implementation,impl,"Maximum Newton iterations","Iterations")
  mtext("Century | execution and numerical solver",outer=TRUE,font=2)

  par(mfrow=c(2,2),mar=c(3.8,6.3,3,1),mgp=c(4.3,.8,0),oma=c(0,0,2,0))
  # Log-floor is for display only; CSV values, including zeros, are unmodified.
  lab <- "log10(mm; floor 1e-12)"
  century_box(basins$worst_abs_soil_residual_mm,basins$implementation,impl,"Worst absolute cumulative soil residual",lab,TRUE)
  century_box(basins$max_daily_soil_residual_mm,basins$implementation,impl,"Worst daily soil residual",lab,TRUE)
  century_box(basins$max_upper_excess_mm,basins$implementation,impl,"Largest upper storage excess",lab,TRUE)
  century_box(basins$max_et_excess_mm_day,basins$implementation,impl,"Largest evaporation excess","log10(mm/day; floor 1e-12)",TRUE)
  mtext("Century | water balance and admissibility",outer=TRUE,font=2)

  par(mfrow=c(2,2),mar=c(3.8,6.3,3,1),mgp=c(4.3,.8,0),oma=c(0,0,2,0))
  tags <- c("differentiable_vs_legacy","differentiable_vs_modern","modern_vs_legacy")
  # Short labels avoid overflowing comparisons along the x axis.
  labels <- c("Diff vs legacy","Diff vs original","Original vs legacy")
  if("cvodes" %in% impl) {
    tags <- c(tags,"cvodes_vs_legacy","cvodes_vs_modern","differentiable_vs_cvodes")
    labels <- c("E/L","E/M","M/L","C/L","C/M","E/C")
  }
  group <- labels[match(rankings$comparison,tags)]
  century_box(rankings$median_q_rmse,group,labels,"Basin median daily runoff RMSE","mm/day")
  century_box(rankings$p95_q_rmse,group,labels,"Basin 95th percentile runoff RMSE","mm/day")
  century_box(rankings$median_abs_delta_KGE,group,labels,"Basin median absolute KGE difference","KGE")
  century_box(rankings$spearman,group,labels,"Parameter rank correlation","Spearman",
              ylim=c(min(.99,century_min(rankings$spearman),na.rm=TRUE),1))
  mtext(if("cvodes" %in% impl) "L legacy    M modern    E implicit Euler    C CVODES" else
          "Century | hydrological agreement",outer=TRUE,font=2)
}

analyze_century <- function(folder) {
  signature <- readRDS(file.path(folder,"experiment.rds"))
  require_that(identical(signature$implementations,three_members),"Archived implementation list differs")
  case_names <- signature$case_names
  n <- nrow(signature$ensemble)
  days <- length(daily_axis(signature$dates[1],signature$dates[2]))
  require_that(length(case_names)>0 && n>0 && days>0,"Invalid archived experiment dimensions")
  read <- function(name,required=TRUE) {
    f <- file.path(folder,paste0(name,".csv"))
    if(file.exists(f)) read.csv(f,stringsAsFactors=FALSE) else {
      if(required) stop("Missing experiment summary: ",f)
      data.frame()
    }
  }
  runs <- read("runs")
  four <- "cvodes" %in% three_members
  trip <- read(if(four) "quartet" else "triplet")
  routing <- read("routing",FALSE)
  comparison <- read("comparisons",FALSE)
  water <- read("water_balance",FALSE)
  variables <- read("variables",FALSE)
  # Missing optional summaries are possible if every run failed.
  if(!ncol(routing)) routing <- data.frame(basin=character(),implementation=character(),status=character())
  if(!ncol(comparison)) comparison <- data.frame(basin=character(),parameter_set=integer(),comparison=character(),q_rmse=numeric())
  if(nrow(water)) water <- subset(water,scope=="common")
  require_that(all(runs$basin %in% case_names) && all(runs$implementation %in% three_members) &&
                 all(runs$parameter_set %in% signature$ensemble$parameter_set) &&
                 !anyDuplicated(runs[c("basin","parameter_set","implementation")]),"Unexpected/duplicate runs")
  require_that(all(trip$basin %in% case_names) && all(trip$parameter_set %in% signature$ensemble$parameter_set) &&
                 !anyDuplicated(trip[c("basin","parameter_set")]),"Unexpected/duplicate triplets")
  global <- do.call(rbind,lapply(three_members,function(k) {
    cbind(implementation=k,century_run_stats(subset(runs,implementation==k),
             subset(routing,implementation==k),trip,k,length(case_names)*n,days))
  }))
  basin_summary <- do.call(rbind,lapply(case_names,function(b) {
    do.call(rbind,lapply(three_members,function(k) {
      cbind(basin=b,implementation=k,century_run_stats(subset(runs,basin==b & implementation==k),
               subset(routing,basin==b & implementation==k),subset(trip,basin==b),k,n,days))
    }))
  }))
  rankings <- if(nrow(comparison)) three_rankings(comparison) else
    data.frame(comparison=character(),median_q_rmse=numeric(),p95_q_rmse=numeric(),
               median_abs_delta_KGE=numeric(),spearman=numeric())
  output <- list(global_summary=global,basin_summary=basin_summary,
                 comparison_summary=century_comparison_stats(comparison,rankings),
                 basin_comparisons=rankings,water_balance_summary=century_balance_stats(water),
                 basin_water_balance=century_balance_stats(water,TRUE),
                 variable_summary=century_variable_stats(variables),
                 basin_variables=century_variable_stats(variables,TRUE),
                 worst_cases=century_worst(runs,comparison),failed_runs=subset(runs,status!="OK"))
  if(four) {
    output <- c(output,four_outputs(trip,runs,routing,comparison,variables,days))
    output <- lapply(output,function(x) {
      names(x) <- sub("triplets","quartets",names(x),fixed=TRUE)
      x
    })
    global <- output$global_summary
  }
  for(nm in names(output))
    write.csv(output[[nm]],file.path(folder,paste0("century_",nm,".csv")),row.names=FALSE)
  century_overview(file.path(folder,"century_overview.pdf"),basin_summary,global,rankings)
  print(global[c("implementation","planned_runs","attempted_runs","successful_runs","failed_runs",
                 if(four) "verified_quartets" else "verified_triplets","routing_passed","runs_with_noconv","fallback_intervals",
                 "max_daily_soil_residual_mm")],row.names=FALSE)
  print(output$comparison_summary,row.names=FALSE)
  cat("Wrote Century pooled/basin CSV summaries and century_overview.pdf (no per-basin PDFs) in",folder,"\n")
  invisible(output)
}
