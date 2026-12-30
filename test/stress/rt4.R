#!/usr/bin/env Rscript
# Separate entry point so the RT2 checkpoint signature stays unchanged.
here <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])))
source(file.path(here,"routing_sensitivity.R"))
repo <- dirname(dirname(here))
build <- path.expand(Sys.getenv("FUSE_BUILD",file.path(repo,"cmake-build")))
out <- file.path(build,"rt4")
args <- commandArgs(TRUE)
if(length(args)!=1L || !args %in% c("smoke","full","century"))
  stop("Usage: Rscript test/stress/rt4.R smoke|full|century")

# Publish the summary last. A failed calculation cannot produce a new summary.
save_table <- function(x,out,name) {
  dir.create(out,showWarnings=FALSE,recursive=TRUE)
  tmp <- tempfile(tmpdir=out)
  on.exit(unlink(tmp))
  write.csv(x,tmp,row.names=FALSE)
  stopifnot(file.rename(tmp,file.path(out,paste0(name,".csv"))))
}

audit_report <- function(x,y,z,path) {
  stopifnot(all(is.finite(as.matrix(x[setdiff(names(x),c("law","crossed","error_dw","error_dq"))]))),
            all(is.finite(as.matrix(z[-1]))))
  group <- function(d) split(d,list(d$law,d$dt_minutes),drop=TRUE)
  by_step <- do.call(rbind,lapply(split(x,list(x$law,x$dt_minutes,x$relative_step),drop=TRUE),function(a) {
    safe_max <- function(v) if(all(is.na(v))) NA_real_ else max(v,na.rm=TRUE)
    data.frame(law=a$law[1],dt_minutes=a$dt_minutes[1],relative_step=a$relative_step[1],
      cases=nrow(a),crossed=sum(a$crossed),max_error_dw=safe_max(a$error_dw),
      max_error_dq=safe_max(a$error_dq),max_fixed_error_dw=max(a$fixed_error_dw),
      max_fixed_error_dq=max(a$fixed_error_dq))
  }))
  summary <- do.call(rbind,lapply(group(x),function(a) {
    b <- y[y$law==a$law[1] & y$dt_minutes==a$dt_minutes[1],]
    q <- a[a$relative_step==1e-5,]
    data.frame(law=a$law[1],dt_minutes=a$dt_minutes[1],grid_points=nrow(q),
      fixed_bins=a$fixed_bins[1],switches=nrow(b),one_bin=sum(q$bins==1),
      max_native_error=max(a$forward_error),max_weight_jump=max(b$max_weight_jump),
      max_flow_jump=max(b$max_flow_jump),max_flow_probe_error=max(b$flow_probe_error),
      max_fixed_flow_span=max(b$fixed_flow_span),max_weight_change=max(q$max_weight_change),
      max_flow_change=max(q$max_flow_change),crossed_at_1e_minus_5=sum(q$crossed),
      smooth_error_dw=max(q$error_dw,na.rm=TRUE),smooth_error_dq=max(q$error_dq,na.rm=TRUE),
      fixed_error_dw=max(q$fixed_error_dw),fixed_error_dq=max(q$fixed_error_dq))
  }))
  save_table(x,path,"grid")
  save_table(y,path,"switches")
  save_table(z,path,"secants")
  save_table(by_step,path,"steps")
  pdf(file.path(path,"audit.pdf"),width=10,height=7,useDingbats=FALSE)
  tryCatch({
    par(mfrow=c(2,2),mar=c(4,4.6,3,1),las=1,cex.axis=.85,bty="l")
    cols <- c("#185B8A","#BC4E18")
    for(dt in sort(unique(x$dt_minutes),decreasing=TRUE)) {
      for(law in c("gamma","lognormal")) {
        b <- y[y$dt_minutes==dt & y$law==law,]
        title <- paste(law,dt,"min")
        plot(b$delay_d,b$max_flow_jump,pch=16,cex=.65,col=cols[1],log="y",
             main=paste(title,"/ outlet jump"),xlab="Mean delay (d)",ylab="Maximum jump (mm/day)")
      }
      for(law in c("gamma","lognormal")) {
        s <- z[z$dt_minutes==dt & z$law==law,]
        s <- s[s$delay_d==unique(s$delay_d)[2],]
        matplot(s$relative_step,cbind(s$secant_dq,s$fixed_fd_dq),log="xy",
                type="b",pch=c(16,17),col=cols,lty=1,
                main=sprintf("%s %d min / %.5g d cutoff",law,dt,s$delay_d[1]),
                xlab="Relative perturbation",ylab="Max. absolute slope (mm/day/day)")
        legend("topright",c("Adaptive","Fixed"),col=cols,pch=c(16,17),bty="n")
      }
    }
  },finally=dev.off())
  save_table(summary,path,"summary")
  cat("PASS:",sum(summary$grid_points),"grid points,",sum(summary$switches),
      "switches,",nrow(x),"centred stencils. Results in",path,"\n")
}

if(args=="century") {
  source(file.path(here,"routing_replay.R"))
  base <- path.expand(Sys.getenv("CENTURY_DIR","~/data/fuse/century"))
  rt2 <- path.expand(Sys.getenv("RT_OUT",file.path(base,"stress","routing_pairs")))
  replay_rt(rt2,readLines(file.path(here,"century_basins.txt")),file.path(out,"century"))
} else audit_run(build,quick=args=="smoke")
