# From this directory: Rscript --vanilla validation/qa_index.R
# Rebuild indices from the nine physical layers, independently of the
# difference-of-scores computation used in build_layers.R.
library(terra)
source("R/common.R")
sites <- data.frame(west=c(-62,40,100),north=c(-10,58,66))
check <- function(k,y) {
  message(k," km ",y)
  n <- 240/k
  rr <- 1+(80-sites$north)*120/k
  cc <- 1+(180+sites$west)*120/k
  read <- function(v) {
    g <- rast(pathmap(v,k,y))
    stopifnot(compareGeom(g,shape(k)))
    readStart(g)
    on.exit(readStop(g))
    unlist(lapply(1:3,function(j)readValues(g,row=rr[j],nrows=n,col=cc[j],ncols=n,mat=FALSE)))
  }
  geometry <- area_grid(k)
  size <- function(i,core) {
    r <- rr[i]+0:(n-1)
    c <- cc[i]+0:(n-1)
    w <- geometry$width[c]
    as.vector(if(core)outer(w-2,geometry$inside[r]) else outer(w,geometry$band[r]))
  }
  f <- v5_limits(k)
  value <- function(key) {
    x <- read(toupper(key))
    p <- f
    if(key=="tca") x <- x/unlist(lapply(1:3,size,core=TRUE))
    j <- which(p$metric==key)
    stopifnot(length(j)==1)
    v <- (x-p$scale_min[j])/(p$scale_max[j]-p$scale_min[j])
    pmax(0,pmin(1,v))
  }
  full <- which(read("ForestCover")==1)
  np <- read("NP")
  enn <- read("ENN")
  stopifnot(all(read("AI")[full]==100),identical(is.finite(np),is.finite(enn)),
            all((np==1)==(enn==0),na.rm=TRUE))
  q <- list(CFI=(2-value("tca")-value("lpi")+value("ldi"))/3,
            SFI=(1+value("np")+value("ed")-value("mpa"))/3,
            AFI=(2-value("ai")+value("enn")-value("pladj"))/3)
  for(i in names(q)) q[[i]][full] <- 0
  do.call(rbind,lapply(names(q),function(key) {
    r <- read(key)
    stopifnot(length(r)==3*n^2,identical(is.finite(q[[key]]),is.finite(r)))
    err <- max(abs(q[[key]]-r),na.rm=TRUE)
    stopifnot(err<1e-12)
    data.frame(km=k,year=y,index=key,locations=length(r),valid=sum(is.finite(r)),max_abs=err)
  }))
}
z <- do.call(rbind,lapply(scales,function(k)do.call(rbind,lapply(years,function(y)check(k,y)))))
if(!is.null(z)) {
  stopifnot(nrow(z)==75)
  print(aggregate(cbind(locations,valid)~index,z,sum))
  print(aggregate(max_abs~index,z,max))
  write.csv(z,file.path(out_dir("checks"),"index_checks.csv"),row.names=FALSE)
}
