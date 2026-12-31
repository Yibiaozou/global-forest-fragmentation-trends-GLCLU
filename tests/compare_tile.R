# Requires a regional export and the corresponding released Zenodo layers.
source("R/common.R")
library(terra)
a <- commandArgs(TRUE)
stopifnot(length(a)==3)
y <- as.numeric(a[1]); k <- as.numeric(a[2]); tile <- a[3]
stopifnot(y %in% years,k %in% scales,tile %in% readLines("reference/tiles.txt"))
for (v in products) {
  file <- pathmap(v,k,y)
  g <- rast(file.path(out,"regional",tile,y,sprintf("%dkm",k),basename(file)))
  ref <- crop(rast(file),ext(g))
  stopifnot(compareGeom(g,ref))
  x <- values(g,mat=FALSE); z <- values(ref,mat=FALSE)
  delta <- max(c(0,abs(x-z)),na.rm=TRUE)
  message(v,": ",sum(is.finite(x))," valid cells; maximum difference ",signif(delta,5))
  stopifnot(all(is.finite(x)==is.finite(z)),delta<1e-6)
}
