# Use the same Equal Earth coordinates at all resolutions. No aggregation.
source("R/common.R")
library(terra)
folder <- out_dir("analysis")
palette_dir <- "figures"
km <- c(1,5,10,20,40)
indices <- c("CFI","SFI","AFI")
display <- function(lon,lat,size=480000,n=720L,metrics=indices) {
  coord <- "+proj=longlat +datum=WGS84"
  cr <- crs(rast(crs="EPSG:8857"),proj=TRUE)
  centre <- sf::sf_project(coord,cr,matrix(c(lon,lat),1))
  b <- rep(as.numeric(centre),each=2)+c(-1,1)*size/2
  g <- rast(ext(b),nrows=n,ncols=n,crs="EPSG:8857")
  ll <- sf::sf_project(cr,coord,xyFromCell(g,seq_len(ncell(g))))
  box <- ext(c(range(ll[,1]),range(ll[,2])))
  m <- lapply(metrics,function(key) {
    lapply(km,function(k) {
      tile <- rast(pathmap(key,k,2020))
      stopifnot(compareGeom(tile,rast(ncols=43200/k,nrows=16800/k,xmin=-180,
                        xmax=180,ymin=-60,ymax=80,crs="EPSG:4326")))
      q <- crop(tile,box,snap="out")
      pos <- cellFromXY(q,ll)
      stopifnot(!anyNA(pos))
      a <- matrix(values(q,mat=FALSE)[pos],n,n,byrow=TRUE)
      ids <- unique(round(seq(1,n*n,length.out=93)))
      check <- as.numeric(terra::extract(tile,ll[ids,,drop=FALSE])[,1])
      z <- as.vector(t(a))[ids]
      ok <- is.finite(check)
      stopifnot(identical(ok,is.finite(z)),all(check[ok]==z[ok]))
      a
    })
  })
  names(m) <- metrics
  list(maps=m,box=b,centre=c(lon,lat),year=2020)
}
saveRDS(display(116,29),file.path(folder,"region.rds"))
