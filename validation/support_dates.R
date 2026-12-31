# Check each categorical mask against the primary layers, strip by strip.
source("R/common.R")
library(terra)
check_support <- function(k,y) {
  keys <- c("ForestCover","NP","AI","ENN","AFI","Support")
  g <- rast(vapply(keys,pathmap,character(1),k=k,y=y))
  stopifnot(compareGeom(g,shape(k)))
  readStart(g)
  on.exit(readStop(g))
  totals <- numeric(6)
  for (row in seq(1,nrow(g),by=24)) {
    a <- readValues(g,row=row,nrows=min(24,nrow(g)-row+1),mat=TRUE)
    cover <- a[,1]; np <- a[,2]; ai <- a[,3]; enn <- a[,4]; afi <- a[,5]
    code <- a[,6]
    forest <- is.finite(cover)
    multi <- code==2
    full <- code==3
    valid <- is.finite(afi)
    stopifnot(all(code %in% 0:3),all(forest==(code>0)),all(forest==is.finite(np)),
              all(forest==is.finite(enn)),all(valid==is.finite(ai)),
              all((forest & cover==1)==full),all((forest & np>1)==multi),
              all(enn[multi]>0),all(enn[forest & !multi]==0),all(ai[full]==100),
              all(afi[full]==0),all(valid[multi]),all(!valid[!forest]))
    totals <- totals+c(sum(forest),sum(multi),sum(forest & !multi),sum(full),
                      sum(valid),sum(forest & !valid))
  }
  names(totals) <- c("forest","measured","single","full","afi","no_ai")
  data.frame(km=k,year=y,as.list(totals))
}
if(sys.nframe()==0L) {
  requested <- as.numeric(commandArgs(TRUE))
  if(!length(requested)) requested <- scales
  stopifnot(all(requested %in% scales))
  tab <- do.call(rbind,lapply(requested,function(k)
    do.call(rbind,lapply(years,function(y)check_support(k,y)))))
  expected <- read.csv("reference/annual.csv")
  expected <- expected[match(paste(tab$km,tab$year),paste(expected$km,expected$year)),names(tab)]
  stopifnot(all(tab==expected))
  print(tab)
  write.csv(tab,file.path(out_dir("checks"),"annual.csv"),row.names=FALSE)
}
