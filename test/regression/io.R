# Daily series are vectors in an R list, indexed by the FUSE output name.
library(ncdf4)
library(jsonlite)
path <- file.path
words <- function(x) strsplit(trimws(x), "[[:space:]]+")[[1]]
lines <- function(f) readLines(f, warn = FALSE)
json <- function(f) read_json(f, simplifyVector = FALSE)
save_json <- function(x, f) {
  if (!length(x)) writeLines("{}", f) else
    write_json(x, f, auto_unbox = TRUE, pretty = TRUE, digits = NA)
}
one <- function(d, pattern) {
  f <- list.files(d, pattern, full.names = TRUE)
  if (length(f) != 1L) stop("Expected one ", pattern, " in ", d)
  f
}
with_nc <- function(f, fun, write = FALSE) {
  d <- nc_open(f, write = write)
  on.exit(nc_close(d))
  fun(d)
}
getvar <- function(d,k) as.numeric(ncvar_get(d, k, raw_datavals = TRUE))
read_params <- function(dir) {
  with_nc(one(dir, "para_def[.]nc$"), function(d) {
    keys <- names(d$var)
    keys <- keys[grepl("^[A-Z]|^(kge|nash_sutt|mean_nfuncs|mean_njacob|mean_accept|mean_reject|mean_noconv|maxnum_iter)$",keys)]
    setNames(lapply(keys, function(k) getvar(d,k)),keys)
  })
}

# Compatibility reader for the Stage 1 Linux archives only. No Python runtime.
read_npy <- function(f) {
  con <- file(f, "rb")
  on.exit(close(con))
  stopifnot(identical(readBin(con, "raw", 8), as.raw(c(147,utf8ToInt("NUMPY"),1,0))))
  size <- readBin(con, "integer", 1, size = 2, signed = FALSE, endian = "little")
  h <- rawToChar(readBin(con, "raw", size))
  if (!grepl("'descr': '<f[48]'", h) || !grepl("'shape': [(][0-9]+,[)]", h))
    stop("Unexpected NPY layout in ",f)
  bytes <- if (grepl("<f4", h)) 4L else 8L
  n <- as.integer(sub(".*'shape': [(]([0-9]+),[)].*", "\\1", h))
  stopifnot(n %in% c(180,8400))
  x <- readBin(con, "numeric", n, size = bytes, endian = "little")
  stopifnot(length(x) == n)
  x
}
daily <- function(dir) {
  f <- path(dir, "daily.rds")
  if (file.exists(f)) return(readRDS(f))
  z <- path(dir, "daily.npz")
  if (!file.exists(z)) stop("Missing reference in ",dir)
  tmp <- tempfile()
  dir.create(tmp)
  on.exit(unlink(tmp,recursive=TRUE))
  entries <- unzip(z,list=TRUE)$Name
  stopifnot(length(entries)>0,all(grepl("^[a-z0-9_]+[.]npy$",entries)),!anyDuplicated(entries))
  unzip(z,exdir=tmp)
  setNames(lapply(path(tmp,entries),read_npy),sub("[.]npy$","",entries))
}

# Temporal semantics of the exported daily.rds state series. Historical
# R/NPZ reference directories have no sidecar and use beginning-of-interval
# states. Never guess timing from correlations or numerical values.
state_outputs <- c("tens_1","tens_1a","tens_1b","free_1","watr_1","tens_2",
                   "free_2","free_2a","free_2b","watr_2","swe_tot","swe_z")
band_rates <- c("snwacml_z","snwmelt_z")
read_state_timing <- function(dir) {
  f <- path(dir,"state_timing.txt")
  x <- if(file.exists(f)) lines(f) else "start_of_interval"
  if(length(x)!=1L || !x %in% c("start_of_interval","end_of_interval"))
    stop("Unknown state timing in ",dir)
  x
}
nc_state_timing <- function(d) {
  keys <- intersect(state_outputs,names(d$var))
  stopifnot(length(keys)>0L)
  att <- lapply(keys,function(k) ncatt_get(d,k,"time_sampling"))
  present <- vapply(att,function(x) x$hasatt,logical(1))
  if(!any(present)) return("start_of_interval")
  if(!all(present) || !all(vapply(att,function(x) identical(x$value,"end_of_interval"),logical(1))))
    stop("Inconsistent state time_sampling metadata")
  "end_of_interval"
}
# Return matching physical boundary samples for two equal-length daily
# trajectories (n records, n+1 possible state boundaries).
state_overlap <- function(n,a,b) {
  stopifnot(n>=1L,a %in% c("start_of_interval","end_of_interval"),
            b %in% c("start_of_interval","end_of_interval"))
  ia <- seq_len(n); ib <- ia
  if(a!=b) {
    if(n<2L) stop("No shared storage boundary")
    if(a=="end_of_interval") { ia <- head(ia,-1L); ib <- tail(ib,-1L) }
    else { ia <- tail(ia,-1L); ib <- head(ib,-1L) }
  }
  list(a=ia,b=ib)
}
# Flux record corresponding to each consecutive storage difference.
balance_records <- function(n,timing) {
  stopifnot(n>=2L,timing %in% c("start_of_interval","end_of_interval"))
  if(timing=="end_of_interval") seq.int(2L,n) else seq_len(n-1L)
}

basin <- "CAN_05BB001"
elev <- paste0(basin, "_elev_bands.nc")
fields <- words("ppt temp pet q_obs watr_1 watr_2 tens_1 tens_1a tens_1b free_1 tens_2 free_2 free_2a free_2b eff_ppt satarea evap_1 evap_2 qsurf qintf_1 qperc_12 qbase_2 qbase_2a qbase_2b oflow_1 oflow_2 q_instnt q_routed num_funcs numjacobian sub_accept sub_reject sub_noconv max_iterns")
flux <- words("eff_ppt evap_1 evap_2 qsurf qintf_1 qperc_12 qbase_2 oflow_1 oflow_2 q_instnt q_routed")
times <- function(cfg) 13513.5 + seq_len(if (isTRUE(cfg$real)) 8400 else 180)
states <- function(cfg) {
  t <- words(cfg$tuple)
  c("watr_1","watr_2",if (t[8] != "no_snowmod") "swe_tot",
    if (t[1] != "onestate_1") c("free_1","tens_1"),
    if (t[1] == "tension2_1") c("tens_1a","tens_1b"),
    if (t[2] == "tens2pll_2") c("tens_2","free_2a","free_2b"))
}
copy_file <- function(from,to) {
  if (!file.copy(from,to,copy.mode=FALSE)) stop("Cannot copy ",from)
}
prepare <- function(cfg,legacy) {
  tag <- if (legacy) "_daymet_qobs_merged_legacy.nc" else "_daymet_qobs_merged.nc"
  f <- paste0(basin,tag)
  copy_file(path(data_dir,"input",f),f)
  copy_file(path(data_dir,"input",elev),elev)
  if (isTRUE(cfg$phase)) with_nc(elev, function(d)
    ncvar_put(d,"mean_elev",rep(0,d$dim$elevation_band$len)),TRUE)
  with_nc(f, function(d) {
    ix <- match(times(cfg),getvar(d,"time"))
    stopifnot(!anyNA(ix),all(diff(ix)==1))
    if (legacy) {
      grid <- ncvar_def("grid_q","mm/day",unname(d$dim[c("longitude","latitude","time")]),
                        missval=-9999,prec="float")
      d <- ncvar_add(d,grid)
      ncvar_put(d,"grid_q",getvar(d,"runoff_obs"))
    }
    if (!isTRUE(cfg$real)) {
      p <- pet <- numeric(180)
      temp <- rep(15,180)
      if (isTRUE(cfg$pulse) || isTRUE(cfg$phase)) {
        p[21] <- 45
        if (isTRUE(cfg$phase)) temp[21] <- 0
      } else if (!isTRUE(cfg$dry)) {
        p[21] <- 45
        p[41:46] <- 90
        p[111:130] <- 6
        p[131] <- 28
        p[151:155] <- 15
        temp[111:128] <- -14
        temp[129:130] <- -0.624
        temp[131:140] <- 7
        pet[47:110] <- 5
      }
      ones <- rep(1,if (legacy) 2 else 1)
      vals <- list(prcp=p,temp=temp,pet_oudin=pet)
      for (k in names(vals)) ncvar_put(d,k,vals[[k]],c(ones,ix[1]),c(ones,180))
    }
    ix
  },TRUE) -> ix
  writeLines(unname(tools::md5sum(c(f,elev))),"inputs.md5")
  with_nc(f,function(d) {
    map <- c(ppt="prcp",temp="temp",pet="pet_oudin",q_obs="runoff_obs")
    lapply(map,function(v) getvar(d,v)[ix])
  })
}

# Only the exact historical regression controls are equivalent to these
# migrated modern controls. Do not ignore arbitrary date changes, and do
# not alter any legacy control or stored reference. Actual time/forcing
# arrays and parameter/statistic records are still compared independently.
equivalent_reference_control <- function(a) {
  a <- sub('^(date_start_sim[[:space:]]*=[[:space:]]*)"1987-01-02"$',
           '\\1"1987-01-01"',a)
  a <- sub('^(date_start_eval[[:space:]]*=[[:space:]]*)"1987-01-02"$',
           '\\1"1987-01-01"',a)
  a <- sub('^(date_start_eval[[:space:]]*=[[:space:]]*)"1989-01-01"$',
           '\\1"1988-12-31"',a)
  a
}

# Only the canonical explicit original selection in [model] is equivalent
# to the pre-migration omission. Never normalize a differentiable selection,
# other values, unknown keys, duplicate selectors, or legacy controls.
equivalent_reference_physics <- function(a) {
  start <- which(a=="[model]")
  if(length(start)!=1L) return(a)
  section <- which(grepl("^\\[",a) & seq_along(a)>start)
  end <- if(length(section)) section[1]-1L else length(a)
  keys <- which(seq_along(a)>start & seq_along(a)<=end &
                grepl("^[[:space:]]*physics_mode[[:space:]]*=",a))
  if(length(keys)==1L && a[keys]=='physics_mode = "original"') a[-keys] else a
}

# Test fixtures retain their original 0/1 loop indices, but only the
# named TOML value is written to the actual configuration.
set_physics_mode <- function(ctl,mode) {
  stopifnot(length(mode)==1L,mode %in% 0:1)
  a <- lines(ctl)
  key <- which(grepl("^physics_mode[[:space:]]*=",a))
  stopifnot(length(key)<=1L,sum(a=="[model]")==1L)
  if(length(key)) a <- a[-key]
  writeLines(append(a,paste0('physics_mode = "',c("original","differentiable")[mode+1L],'"'),
                    after=match("[model]",a)),ctl)
}

configure <- function(cfg,legacy) {
  settings <- path(data_dir,"settings",if (legacy) "fuse_v1" else "fuse_v2")
  t <- words(cfg$tuple)
  stopifnot(length(t)==9, all(nchar(t)==10))
  method <- if (is.null(cfg$method)) 2 else cfg$method
  adaptive <- if (is.null(cfg$adaptive)) 0 else cfg$adaptive
  minutes <- if (is.null(cfg$minutes)) 1440 else cfg$minutes
  if (adaptive && !method %in% c(1,3,4)) stop("Unpaired error estimate")
  for (f in list.files(settings,pattern="[.](txt|toml)$")) {
    a <- lines(path(settings,f))
    if (grepl("Decisions",f)) {
      a[3:11] <- paste0(t,substring(a[3:11],11))
      if (legacy) a <- a[-11]
      if (!legacy) stopifnot(substr(a[12],1,16) == "topmodel_q QBSAT")
    } else if (grepl("Numerix",f)) {
      i <- c(1,2,18)
      a[i] <- paste(c(method,adaptive,minutes),sub("^[^!]*","",a[i]))
    } else if (grepl("Constraints",f)) {
      for (k in names(cfg$params)) {
        i <- grep(paste0(" ",k," "),a,fixed=TRUE)
        stopifnot(length(i)==1)
        substr(a[i],5,13) <- sprintf("%9.3f",cfg$params[[k]])
      }
    } else if (grepl("input_info",f)) {
      a <- sub("   pr ","   prcp ",a,fixed=TRUE)
      a <- sub("   pet ","   pet_oudin ",a,fixed=TRUE)
      a <- sub("   q_obs ","   grid_q ",a,fixed=TRUE)
    } else if (grepl("control",f)) {
      control <- f
      if (legacy) {
        a[3:5] <- "'./'"
        a <- sub("_input.nc","_daymet_qobs_merged_legacy.nc",a,fixed=TRUE)
        a <- sub("1987-01-01","1987-01-02",a)
        a <- sub("1998-12-31","1999-01-31",a)
      } else {
        a <- sub('test/CAN_05BB001/lumped/[^"]+',"./",a)
        i <- grep("^variables =",a)
        j <- min(which(a=="]" & seq_along(a)>i))
        vars <- c(fields,if (isTRUE(cfg$direct)) "swe_tot" else "swe_z")
        a <- c(a[seq_len(i)],paste0('  "',vars,'"',c(rep(",",length(fields)),"")),a[j:length(a)])
        if (!is.null(cfg$chunk)) a <- sub("-9999",as.character(cfg$chunk),a)
      }
      if (!isTRUE(cfg$real)) {
        a <- sub("2009-12-31","1987-06-30",a)
        a <- if (legacy) sub("1989-01-01","1987-01-02",a) else sub("1988-12-31","1987-01-01",a)
        a <- sub("1999-01-31","1987-06-30",a)
      }
    }
    writeLines(a,f)
  }
  control
}
