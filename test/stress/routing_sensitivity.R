# RT4. Derivatives are with respect to the arithmetic mean delay in days.
# An isolated impulse is represented by the weights themselves. Route a
# nontrivial input as well, retaining all outflow after the last pulse.
stimulus <- c(0,12,4,0,0,1,0,7)
steps <- 10^c(-2,-4,-5,-6,-8)
sdlog_rt <- sqrt(log(1.4))
quantile_rt <- function(gamma) {
  if(gamma) qgamma(.999,2.5,rate=2.5) else qlnorm(.999,-log(1.4)/2,sdlog_rt)
}
peak <- function(v) max(abs(v))
pad <- function(x,n) c(x,numeric(n-length(x)))
response <- function(w) {
  # Explicit shifted pulses, independent of the rolling Fortran queue.
  y <- numeric(length(w)+length(stimulus)-1L)
  for(j in which(stimulus!=0)) {
    k <- seq_along(w)+(j-1L)
    y[k] <- y[k]+stimulus[j]*w
  }
  y
}

# Construct a normalized kernel with prescribed support. For either scale
# family dF(t)/dmu = -(t/mu) f(t). Include the normalizer's derivative.
kernel_rt <- function(mu,t,gamma,deriv=FALSE) {
  if(gamma) {
    F <- pgamma(t,2.5,rate=2.5/mu)
    if(deriv) f <- dgamma(t,2.5,rate=2.5/mu)
  } else {
    m <- log(mu/sqrt(1.4))
    F <- plnorm(t,m,sdlog_rt)
    if(deriv) f <- dlnorm(t,m,sdlog_rt)
  }
  p <- pmax(0,diff(c(0,F)))
  w <- p/sum(p)
  result <- list(w=w,y=response(w))
  if(deriv) {
    dp <- diff(c(0,-(t/mu)*f))
    result$dw <- (dp-w*sum(dp))/sum(p)
    result$dy <- response(result$dw)
    stopifnot(abs(sum(result$dw))<1e-10,abs(sum(result$dy))<1e-9)
  }
  result
}

# Each block has its own short-lived stream. R and Fortran share native
# byte order. Reject malformed, incomplete or trailing records.
with_native <- function(exe,gamma,dt,mu,fun,upper=NULL) {
  wd <- tempfile("rt4-")
  dir.create(wd)
  old <- setwd(wd)
  on.exit({setwd(old); unlink(wd,recursive=TRUE)})
  choice <- if(gamma) "rout_gamma" else "rout_lognm"
  writeLines(c(sprintf("%s %.17g %d %d",choice,dt,length(stimulus),length(mu)),
               paste(stimulus,collapse=" "),sprintf("%.17g",mu)),"probes.txt")
  stopifnot(system2(exe,if(is.null(upper)) character() else sprintf("%.17g",upper))==0)
  con <- file("native.bin","rb")
  on.exit(close(con),add=TRUE,after=FALSE)
  cursor <- 0L
  take <- function() {
    cursor <<- cursor+1L
    n <- readBin(con,integer(),1)
    stopifnot(length(n)==1,n>0,n<=ceiling(500/dt))
    w <- readBin(con,numeric(),n)
    ny <- n+length(stimulus)-1L
    y <- readBin(con,numeric(),ny)
    stopifnot(length(y)==ny,all(is.finite(w)),all(w>=0),abs(sum(w)-1)<1e-12,
              all(is.finite(y)),abs(sum(y)-sum(stimulus))<1e-10)
    # Independent support and forward checks even when a stencil crosses.
    truth <- kernel_rt(mu[cursor],dt*seq_len(n),gamma)
    forward <- max(peak(w-truth$w),peak(y-truth$y))
    expected <- mu[cursor]*quantile_rt(gamma)/dt
    if(!is.null(upper)) expected <- min(ceiling(500/dt),
      ceiling(1.01*upper*max(quantile_rt(TRUE),quantile_rt(FALSE))/dt))
    wrong <- if(is.null(upper)) expected>n+1e-9 || expected<n-1-1e-9 else expected!=n
    if(forward>1e-10 || wrong)
      stop("Native mismatch: ",choice," dt=",dt," mu=",mu[cursor]," bins=",n)
    list(w=w,y=y,n=n,forward=forward)
  }
  ans <- fun(take)
  stopifnot(cursor==length(mu),length(readBin(con,raw(),1))==0L)
  ans
}

# A scaled error is used only on smooth branches. Record the raw secant
# magnitudes separately, including when a perturbation crosses several bins.
fd_stats <- function(a,b,h,ref) {
  n <- max(length(a$w),length(b$w))
  dw <- (pad(b$w,n)-pad(a$w,n))/(2*h)
  ny <- n+length(stimulus)-1L
  dy <- (pad(b$y,ny)-pad(a$y,ny))/(2*h)
  we <- ye <- NA_real_
  if(!is.null(ref) && length(a$w)==length(b$w)) {
    stopifnot(length(ref$dw)==n)
    we <- peak((dw-ref$dw)/(1+abs(ref$dw)))
    ye <- peak((dy-ref$dy)/(1+abs(ref$dy)))
  }
  c(peak(dw),peak(dy),we,ye)
}

audit_grid <- function(exe,gamma,dt,grid,fixed_t) {
  probes <- as.vector(outer(c(1,as.vector(rbind(1-steps,1+steps))),grid))
  with_native(exe,gamma,dt,probes,function(take) {
    rows <- vector("list",length(grid))
    for(i in seq_along(grid)) {
      mu <- grid[i]
      m <- take()
      a <- kernel_rt(mu,dt*seq_len(m$n),gamma,TRUE)
      f <- kernel_rt(mu,fixed_t,gamma,TRUE)
      wf <- pad(m$w,length(f$w))-f$w
      yf <- pad(m$y,length(f$y))-f$y
      mat <- t(vapply(steps,function(rel) {
        lo <- take(); hi <- take()
        left <- kernel_rt(mu*(1-rel),fixed_t,gamma)
        right <- kernel_rt(mu*(1+rel),fixed_t,gamma)
        c(lo$n,hi$n,max(lo$forward,hi$forward,m$forward),
          fd_stats(lo,hi,mu*rel,a),fd_stats(left,right,mu*rel,f))
      },numeric(11)))
      rows[[i]] <- cbind(mu,m$n,length(f$w),peak(wf),sum(abs(wf)),peak(yf),
                         peak(a$dw),peak(a$dy),peak(f$dw),peak(f$dy),steps,mat)
    }
    z <- as.data.frame(do.call(rbind,rows))
    names(z) <- c("delay_d","bins","fixed_bins","max_weight_change","l1_weight_change",
                  "max_flow_change","adaptive_dw","adaptive_dq","fixed_dw","fixed_dq",
                  "relative_step","bins_minus","bins_plus","forward_error",
                  "fd_dw","fd_dq","error_dw","error_dq",
                  "fixed_fd_dw","fixed_fd_dq","fixed_error_dw","fixed_error_dq")
    z$crossed <- z$bins_minus!=z$bins_plus
    z
  })
}

# At mu=k*dt/F_unit^{-1}(.999), compare the exact k and k+1 bin
# one-sided limits at the SAME delay. An actual two-sided native probe
# checks the sign and size of the discontinuity independently.
audit_switches <- function(exe,gamma,dt,k,fixed_t) {
  centers <- k*dt/quantile_rt(gamma)
  eps <- 1e-9
  probes <- as.vector(outer(c(1-eps,1+eps),centers))
  with_native(exe,gamma,dt,probes,function(take) {
    tmat <- vapply(seq_along(k),function(i) {
      mu <- centers[i]
      n <- k[i]
      a <- take(); b <- take()
      if(a$n!=n || b$n!=n+1) stop("Switch not bracketed at ",mu)
      left <- kernel_rt(mu,dt*seq_len(n),gamma,TRUE)
      right <- kernel_rt(mu,dt*seq_len(n+1),gamma,TRUE)
      dw <- right$w-c(left$w,0)
      dy <- right$y-c(left$y,0)
      # The native secant also includes the smooth variation on each side.
      err_w <- peak(b$w-c(a$w,0)-dw)
      err_y <- peak(b$y-c(a$y,0)-dy)
      fl <- kernel_rt(mu*(1-eps),fixed_t,gamma)
      fr <- kernel_rt(mu*(1+eps),fixed_t,gamma)
      stopifnot(abs(sum(dw))<1e-12,abs(sum(dy))<1e-10,tail(dw,1)>0,
                err_w<1e-8,err_y<1e-7,peak(fr$y-fl$y)<1e-7)
      c(mu,n,n+1,peak(dw),sum(abs(dw)),peak(dy),err_w,err_y,
        peak(fr$w-fl$w),peak(fr$y-fl$y),peak(left$dy),peak(right$dy))
    },numeric(12))
    z <- as.data.frame(t(tmat))
    names(z) <- c("delay_d","left_bins","right_bins","max_weight_jump","l1_weight_jump",
                  "max_flow_jump","weight_probe_error","flow_probe_error",
                  "fixed_weight_span","fixed_flow_span","left_dq","right_dq")
    z
  })
}

# A shrinking stencil centred on a cutoff is deliberately NOT a derivative.
audit_secants <- function(exe,gamma,dt,k,fixed_t) {
  centers <- k*dt/quantile_rt(gamma)
  probes <- as.vector(outer(as.vector(rbind(1-steps,1+steps)),centers))
  with_native(exe,gamma,dt,probes,function(take) {
    z <- do.call(rbind,lapply(centers,function(mu) {
      fixed <- kernel_rt(mu,fixed_t,gamma,TRUE)
      rows <- t(vapply(steps,function(rel) {
        lo <- take(); hi <- take()
        stopifnot(hi$n>lo$n)
        left <- kernel_rt(mu*(1-rel),fixed_t,gamma)
        right <- kernel_rt(mu*(1+rel),fixed_t,gamma)
        c(mu,rel,lo$n,hi$n,fd_stats(lo,hi,mu*rel,NULL)[1:2],
          fd_stats(left,right,mu*rel,fixed))
      },numeric(10)))
      as.data.frame(rows)
    }))
    names(z) <- c("delay_d","relative_step","bins_minus","bins_plus","secant_dw","secant_dq",
                  "fixed_fd_dw","fixed_fd_dq","fixed_error_dw","fixed_error_dq")
    z
  })
}

# Verify every smooth stencil against a step-dependent numerical budget.
# For both families the centred difference is second order, while cancellation
# at small steps scales as machine epsilon divided by the absolute perturbation.
check_fd <- function(z) {
  tol <- 50*z$relative_step^2/z$delay_d + 5e-13/(z$delay_d*z$relative_step)
  for(key in intersect(c("error_dw","error_dq","fixed_error_dw","fixed_error_dq"),names(z))) {
    use <- if(startsWith(key,"fixed")) rep(TRUE,nrow(z)) else !z$crossed
    error <- z[[key]]
    bad <- which(use & (!is.finite(error) | error>tol))
    if(length(bad)) {
      i <- bad[1]
      stop(key," at delay ",z$delay_d[i]," step ",z$relative_step[i],
           " error ",error[i]," limit ",tol[i])
    }
    if(any(!is.na(error[!use]))) stop("Derivative assigned to a switch")
  }
}

audit_run <- function(build,quick=FALSE) {
  exe <- normalizePath(file.path(build,"rt-bin","routing_audit"),mustWork=TRUE)
  grid <- exp(seq(log(.01),log(5),length.out=if(quick) 15 else 1000))
  dt_values <- c(1/96,1/24,1/8,1/4,1/2,1)
  fixed_days <- 5*(1+max(steps))*max(quantile_rt(TRUE),quantile_rt(FALSE))
  # Bound temporary storage even for 15-minute lags.
  blocks <- function(x,fn) do.call(rbind,lapply(split(x,ceiling(seq_along(x)/160)),fn))
  results <- list()
  for(gamma in c(TRUE,FALSE)) for(dt in dt_values) {
    law <- if(gamma) "gamma" else "lognormal"
    fixed_t <- dt*seq_len(ceiling(fixed_days/dt))
    q <- quantile_rt(gamma)
    k <- seq.int(ceiling(.01*q/dt),floor(5*q/dt))
    pick <- unique(k[c(1,ceiling(length(k)/2),length(k))])
    if(quick) k <- pick
    x <- blocks(grid,function(mu) audit_grid(exe,gamma,dt,mu,fixed_t))
    y <- blocks(k,function(j) audit_switches(exe,gamma,dt,j,fixed_t))
    z <- audit_secants(exe,gamma,dt,pick,fixed_t)
    check_fd(x); check_fd(z)
    stopifnot(all(is.finite(as.matrix(y))),all(y$max_weight_jump>0),
              all(y$max_flow_jump>0),any(!x$crossed),all(x$bins_plus<=length(fixed_t)))
    cat("PASS",law,dt*1440,"minutes:",length(grid),"delays,",length(k),"switches\n")
    results[[length(results)+1L]] <- lapply(list(grid=x,switches=y,secants=z),
                             function(a) data.frame(law=law,dt_minutes=round(dt*1440),a))
  }
  bind <- function(key) do.call(rbind,lapply(results,"[[",key))
  audit_report(bind("grid"),bind("switches"),bind("secants"),
               file.path(build,if(quick) "rt4-smoke" else "rt4"))
}
