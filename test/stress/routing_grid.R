# RT1. Each column is one land unit. Match the native stream in routing_stress.f90.
grid_test <- function(exe,out) {
  force(out)
  exe <- normalizePath(exe,mustWork=TRUE)
  tmp <- tempfile("routing-")
  dir.create(tmp)
  old <- setwd(tmp)
  on.exit({setwd(old); unlink(tmp,recursive=TRUE)})
  set.seed(20261230)
  x <- cbind(impulse=c(1,rep(0,63)),constant=rep(1,64),random=runif(64,0,10),
             pulses=rep(c(0,0,0,0,12,0,0,5),8))
  grid <- expand.grid(routing=c("rout_gamma","rout_lognm"),
                      delay=exp(seq(log(.01),log(5),length.out=1000)),
                      dt=c(1/96,1/24,1/8,1/4,1/2,1),stringsAsFactors=FALSE)
  grid <- rbind(grid,expand.grid(routing=c("rout_gamma","rout_lognm"),
                delay=c(120,150,200),dt=1,stringsAsFactors=FALSE))
  # First passage of the 0.999 quantile, capped by the available horizon.
  gamma <- grid$routing=="rout_gamma"
  q <- ifelse(gamma,qgamma(.999,2.5,rate=2.5/grid$delay),
              qlnorm(.999,log(grid$delay/sqrt(1.4)),sqrt(log(1.4))))
  limit <- ceiling(500/grid$dt)
  n <- pmin(limit,ceiling(q/grid$dt))
  Ftime <- function(t,d,g) {
    if(g) pgamma(t,shape=2.5,rate=2.5/d) else plnorm(t,log(d/sqrt(1.4)),sqrt(log(1.4)))
  }
  for(i in which(n==limit))
    if(Ftime(n[i]*grid$dt[i],grid$delay[i],gamma[i])<.99) n[i] <- 0
  grid$bins <- n
  writeLines(c(sprintf("%.17g",as.vector(x)),
               sprintf("%s %.17g %.17g %d",grid$routing,grid$delay,grid$dt,n)),"cases.txt")
  stopifnot(system2(exe)==0)
  f <- file("responses.bin","rb")
  on.exit(close(f),add=TRUE,after=FALSE)
  errors <- matrix(NA_real_,length(n),6,dimnames=list(NULL,c("weight_error","balance_mm",colnames(x))))
  for(i in seq_along(n)) {
    k <- readBin(f,integer(),1L)
    stopifnot(length(k)==1L,k==n[i])
    if(k==0) next
    w <- readBin(f,numeric(),k)
    len <- (63+k)*4
    y <- readBin(f,numeric(),len)
    balance <- readBin(f,numeric(),1)
    stopifnot(length(y)==len,length(balance)==1,all(is.finite(c(w,y,balance))),
              all(w>=0),abs(sum(w)-1)<1e-12)
    dim(y) <- c(63+k,4)
    p <- diff(Ftime((0:k)*grid$dt[i],grid$delay[i],gamma[i]))
    p <- p/sum(p)
    # Full linear convolution, including the suffix pending in FUTURE.
    ref <- vapply(1:4,function(j) convolve(x[,j],rev(p),type="open"),numeric(63+k))
    errors[i,] <- c(max(abs(w-p)),balance,apply(abs(y-ref),2,max))
    if(balance>1e-10 || max(errors[i,-2])>1e-10) stop("RT1 mismatch at grid row ",i)
  }
  stopifnot(!length(readBin(f,raw(),1)),all(n[1:12000]>0))
  grid$status <- ifelse(n==0,"EXPECTED_REJECTION","PASS")
  write.csv(cbind(grid,errors),file.path(out,"rt1.csv"),row.names=FALSE)
  print(apply(errors,2,max,na.rm=TRUE))
  cat("PASS: 12000 kernels, 48000 input sequences, six horizon cases\n")
}
