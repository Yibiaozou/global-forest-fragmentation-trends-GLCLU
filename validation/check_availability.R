# Count geographic locations with complete histories, not window-years.
source("R/common.R")
library(terra)
complete <- function(k) {
  paths <- unlist(lapply(years,function(y)
    vapply(c("Support","AFI"),pathmap,character(1),k=k,y=y)))
  g <- rast(paths)
  stopifnot(compareGeom(g,shape(k)))
  readStart(g)
  on.exit(readStop(g))
  totals <- c(forest_years=0,enn_years=0,afi_years=0,forest_both=0,enn_both=0,afi_both=0,
              forest_all=0,enn_all=0,afi_all=0,afi_never=0,afi_some=0,
              interrupted_forest=0,interrupted_ai=0)
  for (r in seq(1,nrow(g),by=24)) {
    a <- readValues(g,row=r,nrows=min(24,nrow(g)-r+1),mat=TRUE)
    code <- a[,seq(1,9,2)]
    valid <- is.finite(a[,seq(2,10,2)])
    stopifnot(all(code %in% 0:3),all(!valid | code>0))
    forest <- rowSums(code>0)
    measured <- rowSums(code==2)
    afi <- rowSums(valid)
    both <- valid[,1] & valid[,5]
    totals <- totals+c(sum(forest),sum(measured),sum(afi),sum(code[,1]>0 & code[,5]>0),
        sum(code[,1]==2 & code[,5]==2),sum(both),sum(forest==5),sum(measured==5),
        sum(afi==5),sum(forest==5 & afi==0),sum(forest==5 & afi>0 & afi<5),
        sum(both & forest<5),sum(both & forest==5 & afi<5))
  }
  expected <- read.csv("reference/support_summary.csv")
  stopifnot(all(totals==unlist(expected[expected$km==k,names(totals)])))
  d <- data.frame(km=k,as.list(totals))
  transform(d, ENN_pooled=100*enn_years/forest_years,ENN_complete=100*enn_all/forest_all,
            AFI_pooled=100*afi_years/forest_years,AFI_complete=100*afi_all/forest_all)
}
requested <- as.numeric(commandArgs(TRUE))
if (!length(requested)) requested <- scales
stopifnot(all(requested %in% scales))
tab <- do.call(rbind,lapply(requested,complete))
print(tab)
write.csv(tab,file.path(out_dir("checks"),"availability.csv"),row.names=FALSE)
