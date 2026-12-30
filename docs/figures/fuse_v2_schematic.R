# From the repository root: Rscript --vanilla docs/figures/fuse_v2_schematic.R
library(grid)

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(script_arg) != 1L) {
  stop("Run this script with Rscript as described in docs/figures/README.md.")
}
# Rscript can encode spaces as ~+~ in the --file argument.
script_path <- sub("^--file=", "", script_arg)
if (!file.exists(script_path)) {
  script_path <- gsub("~+~", " ", script_path, fixed = TRUE)
}
script_path <- normalizePath(script_path, mustWork = TRUE)
out_dir <- file.path(dirname(script_path), "generated")
if (!capabilities("cairo")) {
  stop("This figure requires an R installation with Cairo graphics support.")
}
if (!dir.exists(out_dir) && !dir.create(out_dir)) {
  stop("Cannot create output directory: ", out_dir)
}

W <- 1520
H <- 650
width <- 180/25.4
height <- width*H/W
k <- 72*width/W
ink <- '#193643'
blue <- '#075f92'
snow_heading <- '#3485B3'
edge <- '#405f64'
sea <- '#365674'
routing <- '#00665f'

# Points are measured from the upper left. Each segment after a slash
# contains an endpoint or two cubic Bezier control points and an endpoint.
coords <- function(x) matrix(scan(text=x,quiet=TRUE),ncol=2,byrow=TRUE)
curvePoints <- function(d) {
  parts <- strsplit(d,'/',fixed=TRUE)[[1]]
  pts <- coords(parts[1])
  u <- seq(0,1,length.out=81)[-1]
  B <- cbind((1-u)^3,3*u*(1-u)^2,3*u^2*(1-u),u^3)
  for (p in parts[-1]) {
    v <- coords(p)
    if(nrow(v)==3) v <- B %*% rbind(tail(pts,1),v)
    pts <- rbind(pts,v)
  }
  pts
}
draw <- function(){
  grid.newpage()
  dx <- 428
  dy <- 65
  xx <- function(x) (dx+x)/W
  yy <- function(y) 1-(dy+y)/H
  path <- function(d,f=NA,s=edge,w=2,ls=1){
    p <- if(is.character(d)) curvePoints(d) else d
    gp <- gpar(fill=f,col=s,lwd=w*k*96/72,lty=ls,linejoin="round",lineend="round")
    if(is.na(f)) grid.lines(xx(p[,1]),yy(p[,2]),gp=gp)
    else grid.polygon(xx(p[,1]),yy(p[,2]),gp=gp)
  }
  label <- function(x,y,l,n=26,col=ink,align="centre",bold=FALSE){
    grid.text(l,xx(x),yy(y),just=c(align,"centre"),
       gp=gpar(col=col,fontsize=n*k*1.09,fontfamily=if(is.character(l)) "DejaVu Sans" else "serif",
               fontface=if(bold) "bold" else "plain"))
  }
  flux <- function(x,y,u,v,col=blue){
    grid.lines(xx(c(x,u)),yy(c(y,v)),gp=gpar(col=col,fill=col,lwd=4*k,lineend="round"),
        arrow=arrow(angle=24,length=unit(10*k,"points"),type="closed"))
  }
  # The two layers use identical coordinates for their common interface.
  top <- curvePoints('32 204/142 253/252 294/362 331/417 354 465 416 521 425')
  interface <- curvePoints('32 296/187 368 404 435 521 450')
  base <- curvePoints('32 377/182 442 388 475 521 476')
  layer <- function(a,b,fill) path(rbind(a,b[nrow(b):1,]),fill)
  layer(interface,base,'#9db4cc')
  layer(top,interface,'#edd2a8')
  path('521 450/635 363/635 389/521 476/521 450','#6687a8')
  path('521 425/635 338/635 363/521 450/521 425','#ba9265')
  # Hillslope facets follow the ridge and shallow hollow down to the toe.
  path('362 331/417 354 465 416 521 425/635 338/601 335 576 302 546 280/505 249 472 207 424 204/412 248 388 297 362 331','#b9d5a5')
  path('362 331/417 354 465 416 521 425/549 403/502 394 471 335 374 294/371 306 367 321 362 331','#a3c592',NA)
  path('374 294/471 335 502 394 549 403/575 384/515 357 483 288 391 248/385 264 381 280 374 294','#cee1ae',NA)
  path('424 204/472 207 505 249 546 280/576 302 601 335 635 338/613 355/556 339 519 250 405 229/413 217 418 209 424 204','#daebbc',NA)
  path('362 331/417 354 465 416 521 425/635 338/601 335 576 302 546 280/505 249 472 207 424 204')
  block <- function(x,y,X,Y,h,back,side){
    a <- paste(x,y-h)
    b <- paste(X,Y-h)
    path(paste(a,back,side,b,sep="/"),'#edf8fc')
    end <- tail(curvePoints(back),1)
    face <- curvePoints(paste(paste(end,collapse=" "),side,sep="/"))
    layer(face,sweep(face,2,c(0,h),"+"),'#85b7d1')
    path(paste(a,b,paste(X,Y),paste(x,y),sep="/"),'#c2e2f3')
  }
  block(32,204,142,253,80,'74 67 144 41 213 56','202 101 175 149 142 173')
  block(142,253,252,294,60,'175 169 202 121 213 76/256 76 306 88 336 103','327 147 296 208 252 234')
  block(252,294,362,331,39,'296 229 327 168 336 124/367 132 400 144 424 165','412 209 388 258 362 292')
  label(84,189,expression(italic(S)[plain(n)*","*italic(i)]),32)
  flux(133,12,133,92)
  label(174,28,expression(italic(q)[plain(sf)*","*italic(i)]),28,blue)
  flux(175,209,175,263)
  label(202,233,expression(italic(m)[italic(i)]),25,blue)
  flux(478,122,478,265)
  label(478,94,expression(italic(q)[plain(rf)*","*italic(i)]),28,blue)
  flux(385,313,385,394)
  label(321,361,expression(italic(p)[eff]-italic(q)[plain(sx)]),25,blue)
  flux(439,415,439,336)
  label(463,363,expression(italic(e)[1]),26,blue)
  label(97,278,expression(italic(S)[1]),33)
  label(97,365,expression(italic(S)[2]),33)
  flux(211,326,211,410)
  label(177,398,expression(italic(q)[12]),28,blue)
  path('462 277/523 300 521 352 578 382/612 400 630 425 657 433',s=blue,w=3.4)
  flux(656,433,688,441)
  label(675,392,expression(italic(q)[plain(sx)]),31,blue)
  path('335 430/444 454 523 470 657 458',s=blue,w=3.4)
  flux(656,458,688,456)
  label(615,486,expression(italic(q)[plain(b)]),32,blue)
  dx <- 1131
  dy <- 57
  label(157,182,'Unit hydrograph routing',25,routing,bold=TRUE)
  label(157,228,'Discrete convolution',22)
  branches <- c('47 322/104 337 82 389 135 414','143 339/146 373 187 379 187 417',
                '62 523/108 499 84 457 132 415','161 499/188 478 162 439 226 426')
  for(d in branches) path(d,s='#38857e',w=3.5,ls="32")
  path('24 421/115 433 118 394 187 417/253 439 266 410 324 419',s=routing,w=5,ls="32")
  flux(324,419,374,419,routing)
  label(350,387,expression(italic(q)[plain(r)]),34,routing)
  label(144,457,expression(italic(Z)[plain(r)]),33,routing)
  dx <- dy <- 0
  path('420 22/420 628',s='#b6c8cb',w=1.6)
  balance <- function(y,title,state,rhs,col){
    label(23,y,title,22,col,"left",TRUE)
    label(110,y+61,bquote(frac(d*.(state),d*italic(t))),24,ink,"right")
    label(118,y+62,bquote({}==.(rhs)),25,ink,"left")
  }
  balance(42,"Snow in elevation band i",quote(italic(S)[plain(n)*","*italic(i)]),
          quote(italic(f)[plain(snow)*","*italic(i)]*italic(p)[italic(i)]-italic(m)[italic(i)]),snow_heading)
  label(23,168,'Rainfall and snowmelt',22,snow_heading,"left",TRUE)
  label(19,229,expression(italic(p)[eff]==sum(plain("\u03c9")[italic(i)]*group("[",(1-italic(f)[plain(snow)*","*italic(i)])*italic(p)[italic(i)]+italic(m)[italic(i)],"]"),italic(i)==1,italic(N)[italic(b)])),23,ink,"left")
  balance(292,"Upper soil",quote(italic(S)[1]),
          quote((italic(p)[eff]-italic(q)[plain(sx)])-italic(e)[1]-italic(q)[12]),'#86501d')
  balance(420,"Lower soil",quote(italic(S)[2]),quote(italic(q)[12]-italic(q)[plain(b)]),sea)
  balance(540,"Runoff routing",quote(italic(Z)[plain(r)]),
          quote(italic(q)[plain(sx)]+italic(q)[plain(b)]-italic(q)[plain(r)]),routing)
}

render_figure <- function(ext) {
  output <- file.path(out_dir, paste0("fuse_v2_schematic.", ext))
  switch(ext,
         pdf = cairo_pdf(output, width, height),
         svg = svg(output, width, height),
         png = png(output, width, height, units = "in", res = 600, type = "cairo"))
  on.exit(dev.off())
  draw()
  message("Wrote ", output)
}

for (ext in c("pdf", "svg", "png")) {
  render_figure(ext)
}
