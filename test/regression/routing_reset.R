#!/usr/bin/env Rscript
# Verifies that each SCE calibration evaluation with gamma routing matches a
# fresh idx evaluation of its exact stored parameter vector. Task 2.8a only:
# single HRU; cell isolation, network state and routing horizon are separate.
here <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])))
source(file.path(here,"io.R"))
root <- dirname(dirname(here)); data_dir <- path(root,"test",basin,"lumped")
args <- commandArgs(TRUE)
stopifnot(length(args)==1L || (length(args)==3L && args[2]=="--exe"))
exe <- if(length(args)==3L) normalizePath(args[3],mustWork=TRUE) else path(root,"bin","fuse.exe")
out <- path.expand(args[1])
stopifnot(dir.create(out,recursive=TRUE,showWarnings=FALSE))
out <- normalizePath(out)
cfg <- json(path(here,"cases.json"))$snowoff
near <- function(x,y) is.finite(x)&&is.finite(y)&&abs(x-y)<=2e-6*max(1,abs(y))
run <- function(w,mode,gamma,chunk,runmode,extra=character()) {
  dir.create(w); prev<-setwd(w); on.exit(setwd(prev))
  on.exit(unlink(list.files(w,"_daymet_qobs_merged.*[.]nc$",full.names=TRUE)),add=TRUE)
  c <- cfg
  if(gamma) c$tuple <- sub("no_routing","rout_gamma",c$tuple,fixed=TRUE)
  if(chunk>0) c$chunk <- chunk
  prepare(c,FALSE); ctl<-configure(c,FALSE)
  # Ensure the evaluation ends with an active routing tail, not a fully
  # flushed hydrograph; the final 45 mm pulse is identical in all runs.
  with_nc(one(w,"_daymet_qobs_merged[.]nc$"),function(d) {
    i <- match(tail(times(c),1),getvar(d,"time")); stopifnot(!is.na(i))
    ncvar_put(d,"prcp",45,c(1,i),c(1,1))
  },TRUE)
  a<-lines(ctl)
  a<-sub("^metric[[:space:]]*=.*",'metric = "RMSE"',a)
  a<-sub("^transfo[[:space:]]*=.*",'transfo = "1"',a)
  if(runmode=="sce") a<-sub("^maxn[[:space:]]*=.*","maxn = 4",a)
  writeLines(a,ctl)
  set_physics_mode(ctl,mode)
  st<-system2(exe,c("-d",basin,"-c",ctl,"-m",runmode,extra),stdout="log",stderr="log",timeout=120)
  log<-lines("log")
  stopifnot(st==0,any(trimws(log)=="Done"))
  f<-one(w,paste0("para_",runmode,"[.]nc$"))
  p<-with_nc(f,function(d)setNames(lapply(names(d$var),function(k)getvar(d,k)),names(d$var)))
  a<-if(runmode=="sce") NULL else with_nc(one(w,"runs_idx[.]nc$"),function(d) {
    keys<-unique(c(names(d$var),names(Filter(function(x)isTRUE(x$create_dimvar),d$dim))))
    setNames(lapply(keys,function(k)ncvar_get(d,k,collapse_degen=FALSE,raw_datavals=TRUE)),keys)
  })
  saveRDS(list(output=a,parameters=p),"arrays.rds")
  list(p=p,a=a,file=f,log=log)
}
rows<-list(); details<-list(); results<-list()
check<-function(id,expr) {
  rows[[id]]<<-tryCatch({force(expr);data.frame(test=id,status="PASS",detail="")},
    error=function(e)data.frame(test=id,status="FAIL",detail=conditionMessage(e)))
  cat(rows[[id]]$status,id,rows[[id]]$detail,"\n")
}
for(mode in 0:1) for(gamma in c(FALSE,TRUE)) for(chunk in if(gamma)c(0,7) else 0) {
  id<-paste0("mode",mode,"_",if(gamma)"gamma" else "bypass","_chunk",chunk)
  w<-path(out,id); dir.create(w)
  check(paste0(id,"_replay"),{
    sce<-run(path(w,"sce"),mode,gamma,chunk,"sce")
    stopifnot(sum(grepl("OBJ FUNC =",sce$log,fixed=TRUE))==4L,
              all(is.finite(sce$p$metric_val[1:4])))
    # Do not use only the best score: check every actual in-process SCE trial.
    tmp<-lapply(1:4,function(i) {
      idx<-run(path(w,paste0("idx",i)),mode,gamma,chunk,"idx",c("--sets",sce$file,"--index",i))
      o<-as.numeric(idx$a$q_obs); s<-as.numeric(idx$a$q_routed)
      ok<-is.finite(o)&o!=-9999
      stopifnot(length(o)==180,any(ok),all(is.finite(s)),near(idx$p$metric_val,sqrt(mean((o[ok]-s[ok])^2))))
      if(gamma) {
        # Independent direct convolution with the existing gamma unit
        # hydrograph, computed from R's gamma CDF, not the Fortran queue.
        td<-idx$p$TIMEDELAY
        stopifnot(length(td)==1,is.finite(td),td>0)
        cdf<-pgamma(seq_len(500),shape=2.5,rate=2.5/td)
        n<-if(mode==1) ceiling(5.05*qlnorm(.999,-log(1.4)/2,sqrt(log(1.4)))) else which(cdf>=.999)[1]; stopifnot(!is.na(n))
        kernel<-diff(c(0,cdf[seq_len(n)])); kernel<-kernel/sum(kernel)
        q<-as.numeric(idx$a$q_instnt)
        expected<-vapply(seq_along(q),function(j)sum(q[j-seq_len(min(j,n))+1]*kernel[seq_len(min(j,n))]),numeric(1))
        stopifnot(max(abs(s-expected))<=2e-5*max(1,max(abs(expected))),
                  tail(q,1)>0,sum(q)-sum(s)>0)
      } else stopifnot(identical(idx$a$q_instnt,idx$a$q_routed,num.eq=FALSE))
      data.frame(case=id,trial=i,sce=sce$p$metric_val[i],fresh_idx=idx$p$metric_val,
                 delta=sce$p$metric_val[i]-idx$p$metric_val,
                 match=near(sce$p$metric_val[i],idx$p$metric_val))
    })
    details[[id]]<-do.call(rbind,tmp)
    results[[id]]<-sce$p$metric_val[1:4]
    stopifnot(details[[id]]$match[1])
    if(!all(details[[id]]$match)) stop("Contaminated repeated SCE trial score(s): ",paste(which(!details[[id]]$match),collapse=", "))
  })
}
for(mode in 0:1) check(paste0("mode",mode,"_chunk_parity"),{
  a<-results[[paste0("mode",mode,"_gamma_chunk0")]]
  b<-results[[paste0("mode",mode,"_gamma_chunk7")]]
  stopifnot(length(a)==4,identical(a,b,num.eq=FALSE))
})
tab<-do.call(rbind,rows)
write.csv(tab,path(out,"status.csv"),row.names=FALSE)
if(length(details)) write.csv(do.call(rbind,details),path(out,"comparison.csv"),row.names=FALSE)
if(any(tab$status=="FAIL")) quit(status=1)
