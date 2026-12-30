# Base-R comparison reports for the three-way experiment. No additional
# graphics packages. All state series use common physical boundaries.
three_units <- function(variable) {
  if(variable=="satarea") "Fraction" else if(variable %in% c(three_states,"swe_tot")) "mm" else "mm/day"
}
three_titles <- c(watr_1="Upper soil storage",watr_2="Lower soil storage",swe_tot="Snow water equivalent",
                  eff_ppt="Effective precipitation",satarea="Saturated area",evap_1="Upper evaporation",
                  evap_2="Lower evaporation",qsurf="Surface runoff",qintf_1="Interflow",
                  qperc_12="Percolation",qbase_2="Baseflow",oflow_1="Upper overflow",
                  oflow_2="Lower overflow",q_instnt="Instantaneous runoff",q_routed="Routed runoff")

three_panel <- function(daily, variable, window=NULL, cumulative=FALSE) {
  a <- three_aligned(daily,variable)
  if(cumulative) {
    require_that(a$sampling=="interval" && variable!="satarea","Cannot integrate state/fraction")
    a$values <- apply(a$values*daily$legacy$dt_days,2,cumsum)
  }
  ix <- if(is.null(window)) seq_along(a$time) else which(a$time>=window[1] & a$time<=window[2])
  require_that(length(ix)>0,"Empty plot window")
  x <- as.Date(a$time[ix],origin="1950-01-01")
  y <- a$values[ix,,drop=FALSE]
  obs <- if(variable=="q_routed" && !cumulative) daily$legacy$q_obs[ix] else numeric()
  ylim <- range(c(y,obs),finite=TRUE)
  plot(x,y[,1],type="n",ylim=ylim,xlab="",ylab=if(cumulative) "mm" else three_units(variable),
       main=three_titles[[variable]],las=1,cex.main=.95,cex.axis=.8)
  if(length(obs)) lines(x,obs,col="#20202055",lwd=.8)
  # Draw the solid curve first; the broken comparison curves remain visible
  # even where the three implementations coincide.
  for(k in rev(three_members)) lines(x,y[,k],col=three_colors[k],lty=three_lty[k],lwd=1.1)
}

three_difference_panel <- function(daily,variable) {
  a <- three_aligned(daily,variable)
  x <- as.Date(a$time,origin="1950-01-01")
  y <- a$values[,c("legacy","differentiable"),drop=FALSE]-a$values[,"modern"]
  plot(x,y[,1],type="n",ylim=range(c(y,0)),xlab="",ylab=three_units(variable),
       main=three_titles[[variable]],las=1,cex.main=.95,cex.axis=.8)
  abline(h=0,col=three_colors["modern"],lty=three_lty["modern"])
  for(k in c("differentiable","legacy"))
    lines(x,y[,k],col=three_colors[k],lty=three_lty[k],lwd=1.1)
}

three_page <- function(title,subtitle="",rows=2,columns=2) {
  par(mfrow=c(rows,columns),mar=c(3.1,5.2,2.1,.8),oma=c(.8,.3,4.4,.3),mgp=c(3.6,.6,0))
  # A legend in the common outer margin leaves every time-series panel clear.
  list(title=title,subtitle=subtitle)
}
three_page_end <- function(page) {
  mtext(page$title,side=3,outer=TRUE,line=2.8,font=2,cex=1.25)
  mtext(page$subtitle,side=3,outer=TRUE,line=1.5,cex=.85)
  for(k in seq_along(three_members))
    mtext(paste(three_labels[k],c("(dashed)","(dotted)","(solid)")[k]),side=3,outer=TRUE,
          line=.35,at=c(.18,.5,.82)[k],col=three_colors[k],font=2,cex=.85)
}

three_trajectory_pdf <- function(file,daily,basin,id) {
  pdf(file,width=13,height=9,onefile=TRUE)
  on.exit(dev.off())
  title <- paste(basin,"| parameter set",id)
  page <- three_page(paste(title,"- states and streamflow"),
                     "States at common interval boundaries; runoff at interval midpoints. Observed runoff in grey.")
  for(k in c(three_states,"swe_tot","q_routed")) three_panel(daily,k)
  three_page_end(page)

  page <- three_page(paste(title,"- daily constitutive fluxes"),
                     "All rates use the common forcing intervals; saturated area is a fraction.",rows=3,columns=4)
  for(k in three_fluxes) three_panel(daily,k)
  three_page_end(page)

  page <- three_page(paste(title,"- differences from modern original"),
                     "Two difference curves; modern original is the zero reference. State boundaries matched.",
                     rows=3,columns=4)
  for(k in c(three_states,"swe_tot","eff_ppt","satarea","evap_1","qsurf","oflow_1",
              "qperc_12","qbase_2","q_instnt","q_routed")) three_difference_panel(daily,k)
  three_page_end(page)

  # Zoom around the largest routed-runoff difference versus modern original.
  q <- three_aligned(daily,"q_routed")
  center <- q$time[which.max(abs(q$values[,"differentiable"]-q$values[,"modern"]))]
  window <- center+c(-30,30)
  event <- as.character(as.Date(floor(center),origin="1950-01-01"))
  page <- three_page(paste(title,"- largest routed-runoff difference"),
                     paste("61-day window centered on",event,"(differentiable vs modern original)"),
                     rows=3,columns=3)
  for(k in c("watr_1","watr_2","swe_tot","evap_1","satarea","qsurf","qperc_12","qbase_2","q_routed"))
    three_panel(daily,k,window=window)
  three_page_end(page)

  page <- three_page(paste(title,"- cumulative water partitioning and flow duration"),
                     "Cumulative depths over the same simulation window; flow duration uses all records.",
                     rows=2,columns=4)
  for(k in c("eff_ppt","evap_1","qsurf","oflow_1","qperc_12","qbase_2","q_routed"))
    three_panel(daily,k,cumulative=TRUE)
  exceedance <- 100*seq_len(nrow(q$values))/(nrow(q$values)+1)
  sorted <- apply(q$values,2,sort,decreasing=TRUE)
  plot(exceedance,sorted[,1],type="n",ylim=range(sorted),xlab="Exceedance (%)",ylab="mm/day",
       main="Routed flow duration",las=1,cex.main=.95)
  for(k in rev(three_members)) lines(exceedance,sorted[,k],col=three_colors[k],lty=three_lty[k])
  three_page_end(page)
}

three_rankings <- function(comparisons) {
  groups <- split(comparisons,list(comparisons$basin,comparisons$comparison),drop=TRUE)
  do.call(rbind,lapply(groups,function(x) {
    good <- x[is.finite(x$KGE) & is.finite(x$KGE_reference),]
    n <- nrow(good); top <- max(1,ceiling(.05*n))
    overlap <- if(n) length(intersect(head(good$parameter_set[order(-good$KGE)],top),
                          head(good$parameter_set[order(-good$KGE_reference)],top)))/top else NA_real_
    data.frame(basin=x$basin[1],comparison=x$comparison[1],complete_triplets=nrow(x),finite_KGE=n,
               spearman=if(n>1) suppressWarnings(cor(good$KGE,good$KGE_reference,method="spearman")) else NA_real_,
               top5_overlap=overlap,median_abs_delta_KGE=if(n) median(abs(good$delta_KGE)) else NA_real_,
               median_q_rmse=median(x$q_rmse),p95_q_rmse=unname(quantile(x$q_rmse,.95)),
               worst_q_rmse=max(x$q_rmse),worst_parameter_set=x$parameter_set[which.max(x$q_rmse)])
  }))
}

three_ensemble_pdf <- function(file,comparisons,runs,water) {
  pdf(file,width=10,height=8,onefile=TRUE)
  on.exit(dev.off())
  groups <- split(comparisons,list(comparisons$basin,comparisons$comparison),drop=TRUE)
  for(x in groups) {
    par(mfrow=c(2,2),mar=c(4.5,4.5,3,1),oma=c(0,0,2,0))
    good <- is.finite(x$KGE) & is.finite(x$KGE_reference)
    if(any(good)) {
      lim <- range(c(x$KGE[good],x$KGE_reference[good]))+c(-.001,.001)
      plot(x$KGE_reference[good],x$KGE[good],xlim=lim,ylim=lim,
           xlab=paste(three_labels[x$reference[1]],"KGE"),ylab=paste(three_labels[x$implementation[1]],"KGE"),
           pch=16,col=three_colors[x$implementation[1]],main="Parameter-set performance")
      abline(0,1,lty=2)
      hist(x$delta_KGE[good],main="KGE difference",xlab="Implementation minus reference",col="#A3C3D6")
    } else {plot.new();plot.new()}
    hist(x$q_rmse,main="Daily routed runoff RMSE",xlab="mm/day",col="#A3C3D6")
    hist(x$q_volume_difference_mm,main="Total routed runoff difference",xlab="mm",col="#A3C3D6")
    mtext(paste(x$basin[1],x$comparison[1],sep=" | "),side=3,outer=TRUE,font=2)
  }
  for(basin in unique(runs$basin)) {
    par(mfrow=c(2,2),mar=c(5,4.5,3,1),oma=c(0,0,2,0))
    r <- runs[runs$basin==basin & runs$status=="OK",]
    w <- water[water$basin==basin & water$scope=="common" & water$component=="soil",]
    by_member <- function(x,field,title,ylab) {
      if(!nrow(x) || !any(is.finite(x[[field]]))) {plot.new();title(main=title);return(invisible(NULL))}
      boxplot(split(x[[field]],factor(x$implementation,levels=three_members)),
              names=unname(three_labels),col=unname(three_colors),las=2,cex.axis=.75,main=title,ylab=ylab)
    }
    by_member(r,"elapsed_s","Execution time","seconds")
    by_member(r,"mean_noconv","Mean nonconvergence","per forcing interval")
    by_member(w,"residual_mm","Signed soil balance (common window)","mm")
    by_member(w,"max_abs_residual_mm","Worst soil balance interval","mm")
    mtext(basin,side=3,outer=TRUE,font=2)
  }
}

analyze_three_way <- function(folder) {
  triplets <- read.csv(file.path(folder,"triplet.csv"),stringsAsFactors=FALSE)
  runs <- read.csv(file.path(folder,"runs.csv"),stringsAsFactors=FALSE)
  cat("Execution status by basin and implementation:\n")
  print(with(runs,table(basin,implementation,status)))
  good <- subset(triplets,status=="TRIPLET" & time_identical & parameters_identical)
  cat(nrow(good),"verified triplets out of",nrow(triplets),"attempted.\n")
  if(!nrow(good)) stop("No complete triplets to compare")
  comparisons <- read.csv(file.path(folder,"comparisons.csv"),stringsAsFactors=FALSE)
  variables <- read.csv(file.path(folder,"variables.csv"),stringsAsFactors=FALSE)
  water <- read.csv(file.path(folder,"water_balance.csv"),stringsAsFactors=FALSE)
  ranks <- three_rankings(comparisons)
  write.csv(ranks,file.path(folder,"rankings.csv"),row.names=FALSE)
  groups <- split(variables,list(variables$basin,variables$comparison,variables$variable),drop=TRUE)
  stats <- do.call(rbind,lapply(groups,function(x)
    data.frame(basin=x$basin[1],comparison=x$comparison[1],variable=x$variable[1],sampling=x$sampling[1],
               triplets=nrow(x),median_rmse=median(x$rmse),p95_rmse=unname(quantile(x$rmse,.95)),
               worst_max_abs=max(x$max_abs),worst_parameter_set=x$parameter_set[which.max(x$max_abs)])))
  write.csv(stats,file.path(folder,"variable_summary.csv"),row.names=FALSE)
  common <- subset(water,scope=="common")
  groups <- split(common,list(common$basin,common$implementation,common$component),drop=TRUE)
  summary <- do.call(rbind,lapply(groups,function(x)
    data.frame(basin=x$basin[1],implementation=x$implementation[1],component=x$component[1],
               runs=nrow(x),median_signed_mm=median(x$residual_mm),median_absolute_mm=median(x$absolute_residual_mm),
               p95_max_abs_mm=unname(quantile(x$max_abs_residual_mm,.95)),worst_max_abs_mm=max(x$max_abs_residual_mm),
               worst_parameter_set=x$parameter_set[which.max(x$max_abs_residual_mm)])))
  write.csv(summary,file.path(folder,"water_balance_summary.csv"),row.names=FALSE)
  three_ensemble_pdf(file.path(folder,"diagnostics.pdf"),comparisons,runs,water)
  plots <- make_dir(file.path(folder,"trajectories"))
  retained <- 0L
  for(i in seq_len(nrow(good))) {
    basin <- good$basin[i]; id <- good$parameter_set[i]
    file <- file.path(folder,"triplets",basin,sprintf("p%04d",id),"daily.rds")
    if(!file.exists(file)) next
    daily <- readRDS(file)
    three_trajectory_pdf(file.path(plots,sprintf("%s_p%04d.pdf",basin,id)),daily,basin,id)
    retained <- retained+1L
  }
  print(ranks)
  cat("Wrote diagnostics.pdf, rankings.csv, variable_summary.csv, water_balance_summary.csv and",
      retained,"trajectory PDFs in",folder,"\n")
}
