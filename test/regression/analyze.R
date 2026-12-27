#!/usr/bin/env Rscript
# Analyze an R run or the original Linux archive. Write into a separate directory.
here <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])))
source(file.path(here,"io.R"))
args <- commandArgs(trailingOnly=TRUE)
if (!length(args)) stop("Usage: Rscript analyze.R RUN [NEW_REPORT_DIRECTORY]")
run <- normalizePath(args[1],mustWork=TRUE)
out <- if (length(args)>1) args[2] else paste0(run,"-report")
if (length(json(path(run,"errors.json")))) stop("Resolve errors.json first")
if (!dir.create(out,recursive=TRUE,showWarnings=FALSE)) stop("Supply a new report directory")
cases <- json(path(run,"cases.json"))
labels <- if (dir.exists(path(run,"legacy"))) c("modern","legacy") else "modern"
series <- function(k,label="modern") daily(path(run,label,k))
elevfile <- path(run,"inputs",elev)
if (!file.exists(elevfile)) elevfile <- path(dirname(here),basin,"lumped","input",elev)
band <- with_nc(elevfile,function(d) list(z=getvar(d,"mean_elev"),af=getvar(d,"area_frac")))
stats <- function(x,y) {
  stopifnot(length(x)==length(y),all(is.finite(c(x,y))),!any(c(x,y)==-9999))
  d <- x-y
  data.frame(n=length(x),max_abs=max(abs(d)),day_of_max=which.max(abs(d)),
             relative_L2=if (sum(y^2)>0) sqrt(sum(d^2)/sum(y^2)) else NA,
             rmse=sqrt(mean(d^2)),bias=mean(d),
             nse=if (var(y)>0) 1-sum(d^2)/sum((y-mean(y))^2) else NA)
}
tables <- list()
add <- function(name,...) {
  row <- data.frame(...,stringsAsFactors=FALSE,row.names=NULL)
  tables[[name]] <<- c(tables[[name]],list(row))
}
details <- list()
for (k in names(cases)) {
  cfg <- cases[[k]]
  if (!is.null(cfg$chunk) && !file.exists(path(run,"modern",k,"daily.rds"))) next
  if (isTRUE(cfg$direct) && !file.exists(path(run,"modern",k,"daily.rds"))) next
  versions <- if (isTRUE(cfg$modern)) "modern" else labels
  runs <- params <- timings <- list()
  for (label in versions) {
    w <- path(run,label,k)
    d <- runs[[label]] <- daily(w)
    par <- params[[label]] <- read_params(w)
    q <- d$q_instnt
    et <- d$evap_1+d$evap_2
    soil <- d$watr_1+d$watr_2
    timing <- timings[[label]] <- read_state_timing(w)
    ix <- balance_records(length(soil),timing)
    residual <- (d$eff_ppt-et-q)[ix]-diff(soil)
    add("water",case=k,version=label,state_timing=timing,first_record=min(ix),last_record=max(ix),intervals=length(residual),soil_net_mm=sum(residual),
        soil_max_mm=max(abs(residual)),min_upper=min(d$watr_1),min_lower=min(d$watr_2),
        runoff_mm=sum(q[ix]),routed_mm=sum(d$q_routed[ix]),ET_mm=sum(et[ix]),
        KGE_eval=if (isTRUE(cfg$real)) par$kge else NA,
        as.data.frame(par[words("mean_nfuncs mean_njacob mean_accept mean_reject mean_noconv maxnum_iter")]))
    if (!grepl("gr5h_intrc",cfg$tuple)) {
      dz <- (band$z-sum(band$af*band$z))*1.732/1000
      factor <- if (isTRUE(cfg$phase) || grepl("no_snowmod",cfg$tuple)) 1 else
        sum(band$af*ifelse(dz>0,1+dz,1/(1-dz)))
      snow <- if (is.null(d$swe_tot)) 0 else d$swe_tot
      z <- (factor*d$ppt-et-q)[ix]-diff(soil+snow)
      add("land",case=k,version=label,state_timing=timing,first_record=min(ix),last_record=max(ix),intervals=length(z),residual_mm=sum(z),
          max_abs_mm=max(abs(z)),day_of_max=ix[which.max(abs(z))])
    }
    if (isTRUE(cfg$pulse) || isTRUE(cfg$phase)) {
      received <- d$eff_ppt[21]+if (isTRUE(cfg$phase)) diff(d$swe_tot)[match(21L,ix)] else 0
      add("physical",case=k,version=label,input_mm=d$ppt[21],received_mm=received,
          status=if (received==45) "PASS" else "FAIL")
      # Preserve analysis of historical archives (zero at phase equality)
      # while also recognizing the corrected modern result.
      if (!isTRUE(cfg$phase)) stopifnot(d$ppt[21]==45,received==45) else {
        stopifnot(d$ppt[21]==45,received %in% if (label=="legacy") 0 else c(0,45))
        statusfile <- path(run,"status.csv")
        if (file.exists(statusfile) && label=="modern") {
          status <- read.csv(statusfile,stringsAsFactors=FALSE)
          expected <- status$status[status$run==path("modern",k)]
          if (length(expected)==1L) stopifnot(received==if (expected=="XFAIL") 0 else 45)
        }
      }
    }
    if (grepl("rout_gamma",cfg$tuple)) {
      prob <- pgamma(1:100,shape=2.5,rate=2.5/1.823)
      if (label=="modern") {
        prob <- prob[seq_len(which(prob>=0.999)[1])]
        prob <- prob/tail(prob,1)
      }
      kernel <- diff(c(0,prob))
      routed <- numeric(length(q))
      for (j in seq_along(kernel)) {
        i <- j:length(q)
        routed[i] <- routed[i]+kernel[j]*q[i-j+1]
      }
      add("routing",case=k,version=label,max_error_mm_day=max(abs(routed-d$q_routed)),
          first_weight=kernel[1],bins=length(kernel))
    } else stopifnot(identical(q,d$q_routed))
    if (k %in% c("bypass","field_bypass"))
      stopifnot(identical(q,series(sub("bypass","anchor",k),label)$q_instnt))
    if (label=="modern" && k %in% c("field_prms","field_sac")) {
      floor_hit <- d$free_1[-1]==min(d$free_1)
      if (k=="field_prms") floor_hit <- floor_hit | d$watr_2[-1]==min(d$watr_2)
      details[[k]] <- list(count=sum(floor_hit),residual_at_min_mm=sum(residual[floor_hit]),
                           other_mm=sum(residual[!floor_hit]))
    }
    if (label=="modern" && k=="field_anchor") {
      x <- d$q_routed[731:4413]
      y <- d$q_obs[731:4413]
      kge <- function(r) 1-sqrt((r-1)^2+(sd(x)/sd(y)-1)^2+(mean(x)/mean(y)-1)^2)
      details[[k]] <- list(Pearson_KGE=kge(cor(x,y)),code_convention_KGE=kge(cor(x,y)*3682/3683),
                           NSE=stats(x,y)$nse)
    }
  }
  if (length(versions)<2) next
  a <- runs$modern
  b <- runs$legacy
  for (v in words("ppt temp pet q_obs time")) stopifnot(identical(a[[v]],b[[v]]))
  info <- lines(one(path(run,"modern",k),"Constraints"))
  for (line in grep("^[TF] ",info,value=TRUE)) {
    parts <- words(line)
    v <- parts[14]
    if (is.null(params$modern[[v]])) next
    l <- params$legacy[[v]]
    if (is.null(l)) l <- NA_real_
    add("parameters",case=k,name_id=v,definition=trimws(sub(".*!","",line)),minimum=parts[4],
        maximum=parts[5],default=parts[3],modern=params$modern[[v]],legacy=l,equal=params$modern[[v]]==l)
  }
  for (v in c(states(cfg),flux,"satarea")) {
    total <- function(x) if (v %in% flux) sum(x) else if (v=="satarea") NA else tail(x,1)-x[1]
    ix <- if(v %in% state_outputs) {
      state_overlap(length(a$time),timings$modern,timings$legacy)
    } else list(a=seq_along(a$time),b=seq_along(b$time))
    av <- a[[v]][ix$a]; bv <- b[[v]][ix$b]
    add("paired",case=k,variable=v,stats(av,bv),
        modern_first=min(ix$a),legacy_first=min(ix$b),
        modern_mm=total(av),legacy_mm=total(bv))
  }
  peak <- which.max(a$q_instnt)
  windows <- if (isTRUE(cfg$real)) list(peak=max(1,peak-5):min(length(a$time),peak+10)) else
    list(drain=1:20,pulse=21:40,storm=41:46,drought=47:110,snow=111:130,melt=131:150,rewet=151:180)
  for (event in names(windows)) {
    i <- windows[[event]]
    for (v in flux) add("events",case=k,event=event,first_day=min(i),last_day=max(i),
        variable=v,modern_mm=sum(a[[v]][i]),legacy_mm=sum(b[[v]][i]),max_abs=max(abs(a[[v]][i]-b[[v]][i])))
  }
}
if ("method0" %in% names(cases)) {
  for (m in c(1440,360,90,15)) {
    k <- if (m==1440) c("method0","power") else paste0(c("explicit","step"),m)
    add("refinement",max_minutes=m,stats(series(k[1])$q_instnt,series(k[2])$q_instnt))
  }
}
tables <- lapply(tables,function(x) do.call(rbind,x))
if (!is.null(tables$parameters)) names(tables$parameters)[2] <- "name"
for (k in names(tables)) write.csv(tables[[k]],path(out,paste0(k,".csv")),row.names=FALSE,na="")
save_json(details,path(out,"checks.json"))
if (!is.null(tables$parameters)) stopifnot(all(tables$parameters$equal,na.rm=TRUE))
if (!is.null(tables$refinement)) stopifnot(all(diff(tables$refinement$rmse)<0))

# Standard PDF graphics work on headless Linux systems and macOS.
pdf(path(out,"diagnostics.pdf"),width=9,height=7)
ink <- "#173748"
teal <- "#007873"
orange <- "#BD582C"
graphics::par(mfrow=c(3,1),mar=c(3,4,2,1),las=1,col.axis=ink,col.main=ink,bty="l")
a <- series("anchor")
panel <- function(x,y,title,labels) {
  matplot(cbind(x,y),type="l",col=c(orange,teal),lty=1,lwd=1.5,main=title,xlab="",ylab="mm/day")
  legend("topright",legend=labels,lty=1,col=c(orange,teal),bty="n",lwd=2)
}
panel(a$ppt,a$eff_ppt,"Synthetic forcing",c("Input","Effective input"))
panel(a$q_instnt,a$q_routed,"Runoff",c("Generated","Routed"))
if ("legacy" %in% labels) {
  plot(a$q_routed-series("anchor","legacy")$q_routed,type="l",col=teal,lwd=1.5,
       main="Routed runoff difference, modern minus legacy",xlab="Day",ylab="mm/day")
} else plot(a$swe_tot,type="l",main="Snow water equivalent",xlab="Day",ylab="mm",col=teal)
if (!is.null(tables$refinement)) {
  graphics::par(mfrow=c(1,1),mar=c(5,5,4,2))
  with(tables$refinement,plot(max_minutes,rmse,type="b",log="xy",col=teal,pch=19,
       main="Explicit versus implicit Euler",xlab="Maximum internal step (min)",ylab="Runoff RMSE (mm/day)"))
}
invisible(dev.off())
cat("Report:",out,"\n")
if (!is.null(tables$physical)) print(tables$physical,row.names=FALSE)
