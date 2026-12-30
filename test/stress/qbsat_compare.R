# Compare archived, unrounded per-quartet reports, without modifying either set of checkpoints.
args <- commandArgs(TRUE)
stopifnot(length(args)==3L)
old <- normalizePath(args[1],mustWork=TRUE)
out <- normalizePath(args[2],mustWork=TRUE)
limit <- as.integer(args[3])
stopifnot(old!=out,limit %in% c(5L,100L))
ref <- readRDS(file.path(old,"experiment.rds"))
now <- readRDS(file.path(out,"experiment.rds"))
members <- c("legacy","modern","differentiable","cvodes")
same <- function(x,y) identical(x,y,num.eq=FALSE,single.NA=FALSE)
stopifnot(is.null(ref$direct),length(now$direct$rates)==100L,identical(ref$ensemble,now$ensemble),
          identical(ref$case_names,now$case_names),length(ref$case_names)==112L,
          !anyDuplicated(ref$case_names),identical(now$implementations,members))
for(f in c("basins.txt","parameter_sets.csv","time_alignment.csv")) {
  if(!same(readLines(file.path(old,f)),readLines(file.path(out,f)))) stop("Input mismatch: ",f)
}
path <- function(key) file.path(out,sprintf("qbsat_%s_%d.csv",key,limit))
if(file.exists(path("summary"))) stopifnot(file.remove(path("summary")))
mismatches <- list()
has_rows <- FALSE
hits <- setNames(integer(4),members)
checked <- ndaily <- bad <- 0L
# One example per differing field per quartet, including the maximum absolute change.
record <- function(section,k,field,x,y) {
  changed <<- TRUE
  affected <<- union(affected,intersect(k,members))
  delta <- NA_real_
  if(is.numeric(x) && is.numeric(y) && length(x)==length(y)) {
    d <- abs(x-y)
    if(any(is.finite(d))) delta <- max(d[is.finite(d)])
  }
  mismatches[[length(mismatches)+1L]] <<- data.frame(basin=b,parameter_set=i,
    section=section,implementation=k,field=field,max_abs_difference=delta)
}
validate <- function(r,direct) {
  q <- r$quartet
  stopifnot(nrow(q)==1L,q$basin==b,q$parameter_set==i,q$status=="QUARTET",
            isTRUE(q$time_identical),isTRUE(q$routing_passed),
            if(direct) isTRUE(q$parameters_equivalent) && identical(q$parameters_identical,FALSE)
            else isTRUE(q$parameters_identical),
            nrow(r$runs)==4L,setequal(r$runs$implementation,members),all(r$runs$status=="OK"),
            nrow(r$routing)==4L,setequal(r$routing$implementation,members),all(r$routing$status=="PASS"),
            nrow(r$comparisons)==6L,nrow(r$variables)==90L,nrow(r$water_balance)>0,
            setequal(r$water_balance$implementation,members))
}
for(b in ref$case_names) {
  for(i in seq_len(limit)) {
    folders <- file.path(c(old,out),"quartets",b,sprintf("p%04d",i))
    pair <- function(f) lapply(file.path(folders,f),readRDS)
    r <- pair("result.rds")
    validate(r[[1]],FALSE)
    validate(r[[2]],TRUE)
    checked <- checked+1L
    affected <- character()
    changed <- FALSE
    # Validate both native parameter echoes against the frozen ensemble.
    pp <- pair("parameters.rds")
    theta <- unlist(ref$ensemble[i,-1,drop=FALSE],use.names=TRUE)
    target <- theta[setdiff(names(theta),c("LOGLAMB","TISHAPE"))]
    target["BASERTE"] <- now$direct$rates[i]
    for(k in members) {
      x <- pp[[1]][[k]]
      y <- pp[[2]][[k]]
      expected <- if(k=="legacy") theta else target
      if(!identical(names(x),names(theta)) || !same(as.numeric(x),as.numeric(theta)) ||
         !identical(names(y),names(expected)) || !same(as.numeric(y),as.numeric(expected)))
        stop("Wrong parameter mapping: ",b," / ",i," / ",k)
    }
    for(section in c("runs","routing","water_balance","comparisons","variables")) {
      a <- r[[1]][[section]]
      z <- r[[2]][[section]]
      stopifnot(identical(names(a),names(z)),nrow(a)==nrow(z))
      for(field in setdiff(names(a),c("directory","elapsed_s"))) {
        x <- a[[field]]
        y <- z[[field]]
        if(same(x,y)) next
        group <- if(section %in% c("comparisons","variables")) a$comparison else a$implementation
        for(k in unique(group)) {
          j <- which(group==k)
          if(!same(x[j],y[j])) record(section,k,field,x[j],y[j])
        }
      }
    }
    have <- file.exists(file.path(folders,"daily.rds"))
    if(i==1L || any(have)) {
      if(!all(have)) record("daily","quartet","retention",have[1],have[2]) else {
        dd <- pair("daily.rds")
        ndaily <- ndaily+1L
        for(k in members) {
          x <- dd[[1]][[k]]
          y <- dd[[2]][[k]]
          stopifnot(length(x)>0L,identical(names(x),names(y)))
          for(f in names(x)) if(!same(x[[f]],y[[f]])) record("daily",k,f,x[[f]],y[[f]])
        }
      }
    }
    hits[affected] <- hits[affected]+1L
    bad <- bad+as.integer(changed)
    if(checked%%1000L==0L) cat("Checked",checked,"quartets\n")
  }
  if(length(mismatches)) {
    write.table(do.call(rbind,mismatches),path("differences.tmp"),sep=",",row.names=FALSE,
                append=has_rows,col.names=!has_rows)
    has_rows <- TRUE
    mismatches <- list()
  }
}
if(!has_rows) writeLines("basin,parameter_set,section,implementation,field,max_abs_difference",path("differences.tmp"))
stopifnot(file.rename(path("differences.tmp"),path("differences")))
summary <- data.frame(implementation=members,simulations=checked,member_mismatches=unname(hits),
                      retained_daily_quartets=ndaily,quartets_with_any_difference=bad)
write.csv(summary,path("summary"),row.names=FALSE)
print(summary,row.names=FALSE)
if(bad>0) stop(bad," quartets differed. See ",path("differences"))
cat("PASS:",checked,"quartets,",4L*checked,"simulations and",ndaily,"retained daily quartets match exactly.\n")
