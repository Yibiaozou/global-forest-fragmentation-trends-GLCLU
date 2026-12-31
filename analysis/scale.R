source("R/common.R")
library(terra)
folder <- out_dir("analysis")
palette_dir <- "figures"
library(data.table)
setDTthreads(3)
Rcpp::sourceCpp(code=paste(readLines("src/nested.cpp"),collapse="\n"))
scales <- c(1,5,10,20,40)
indices <- c("CFI","SFI","AFI")
reference <- fread("reference/annual.csv")
load_map <- function(k,v) {
  g <- rast(pathmap(v,k,2020))
  stopifnot(compareGeom(g,rast(ncols=43200/k,nrows=16800/k,xmin=-180,xmax=180,
           ymin=-60,ymax=80,crs="EPSG:4326")))
  g
}
# WGS84 area per longitude step is proportional to this integral in sin(latitude).
area <- function(y) {
  e2 <- 0.0066943799901413165
  t <- sin(y*pi/180)
  t/(1-e2*t*t)+atanh(t*sqrt(e2))/sqrt(e2)
}
aggregate40 <- function(g,k,n_expected) {
  hist <- numeric(40)
  factor <- 40/k
  w <- ncol(g)
  rows <- nrow(g)
  weights <- -diff(area(80-(0:rows)*k/120))
  stopifnot(all(weights>0))
  strip <- 240
  starts <- seq(1,rows,by=strip)
  count <- 0
  readStart(g)
  on.exit(readStop(g))
  z <- lapply(starts,function(a) {
    n <- min(strip,rows-a+1)
    x <- readValues(g,row=a,nrows=n,mat=FALSE)
    good <- x[is.finite(x)]
    hist <<- hist+tabulate(pmin(40L,1L+floor(good*40)),40L)
    count <<- count + sum(is.finite(x))
    wt <- weights[a+seq_len(n)-1L]
    u <- parents(x,wt,w,factor)
    # Cross-check one populated parent per strip in base R.
    if(any(is.finite(u))) {
      j <- which(is.finite(u))[1]-1
      rr <- (j%/%1080)*factor+seq_len(factor)
      cc <- (j%%1080)*factor+seq_len(factor)
      ii <- as.vector(outer((rr-1)*w,cc,"+"))
      stopifnot(abs(weighted.mean(x[ii],rep(wt[rr],factor),na.rm=TRUE)-u[j+1])<1e-12)
    }
    u
  })
  stopifnot(count==n_expected, length(unlist(z))==420*1080)
  stopifnot(sum(hist)==n_expected)
  list(hist=hist,vals=unlist(z))
}
# Retain one common set of 40 km locations for all four comparisons per index.

samples <- readRDS(file.path(palette_dir,"inputs/windows.rds"))
h3 <- as.data.frame(readRDS(file.path(palette_dir,"inputs/distributions.rds")))
h2 <- read.csv(file.path(palette_dir,"inputs/distributions.csv"))
# Rebuild the cover histogram as well as the three index histograms.
a <- aggregate40(load_map(1,"ForestCover"),1,reference[year==2020 & km==1,forest])
h2$n[h2$metric=="cover"] <- a$hist
h2$fraction[h2$metric=="cover"] <- a$hist/sum(a$hist)
for(v in indices) {
  pooled <- matrix(NA_real_,420*1080,5)
  for(i in seq_along(scales)) {
    k <- scales[i]
    message(v," ",k)
    n <- reference[year==2020 & km==k,if(v=="AFI")afi else forest]
    p <- aggregate40(load_map(k,v),k,n)
    pooled[,i] <- p$vals
    j <- h3$index==v & h3$km==k
    stopifnot(sum(j)==40,all(diff(h3$lower[j])>0))
    h3$n[j] <- p$hist
    h3$percent[j] <- 100*p$hist/n
    if(k==1) {
      h2$n[h2$metric==v] <- p$hist
      h2$fraction[h2$metric==v] <- p$hist/n
    }
  }
  ok <- rowSums(is.finite(pooled))==5
  if(v!="AFI")stopifnot(identical(which(ok),samples[[v]]$cell))
  colnames(pooled) <- paste0("km",scales)
  samples[[v]] <- list(cell=which(ok),values=pooled[ok,,drop=FALSE])
}
saveRDS(samples,file.path(folder,"windows.rds"))
saveRDS(h3,file.path(folder,"distributions.rds"))
write.csv(h2,file.path(folder,"distributions.csv"),row.names=FALSE)
for (v in indices) {
  z <- samples[[v]]$values
  print(cbind(cor=cor(z[,1:4],z[,5]),bias=colMeans(z[,1:4]-z[,5]),mae=colMeans(abs(z[,1:4]-z[,5]))))
}
