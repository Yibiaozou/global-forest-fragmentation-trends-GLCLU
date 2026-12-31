source("R/common.R")
library(terra)
folder <- out_dir("analysis")
palette_dir <- "figures"
atlas <- readRDS(file.path(palette_dir,"inputs/maps.rds"))
metrics <- c("cover","CFI","SFI","AFI")
target <- rast(ext(atlas$bbox),nrows=1070,ncols=2310,crs="EPSG:8857")
rim <- sf::sf_project("+proj=longlat +datum=WGS84",crs(target,proj=TRUE),
                      cbind(179.9999999,seq(-60,80,by=.01)))
half <- approx(rim[,2],rim[,1],yFromRow(target,1:nrow(target)),yleft=0,yright=0)$y
inside <- outer(half,abs(xFromCol(target,1:ncol(target))),">=")
for(v in metrics) {
  key <- if(v=="cover") "ForestCover" else v
  message("Equal Earth display: ",v)
  z <- as.matrix(project(rast(pathmap(key,1,2020)),target,method="average",threads=TRUE),wide=TRUE)
  z[!inside] <- NA_real_
  if(v!="AFI")stopifnot(identical(is.finite(z),is.finite(atlas$global[[v]])))
  atlas$global[[v]] <- z
}
bbox <- atlas$region
grid1 <- area_grid(1)
equal <- rast(ext(bbox),nrows=480,ncols=480,crs="EPSG:8857")
llcrs <- "+proj=longlat +datum=WGS84"
ll <- sf::sf_project(crs(equal,proj=TRUE),llcrs,xyFromCell(equal,seq_len(ncell(equal))))
box <- ext(-65,-59,-13,-7)
base <- rast(box,ncols=720,nrows=720,crs="EPSG:4326")
display_pos <- cellFromXY(base,ll)
stopifnot(!anyNA(display_pos))
# Select geographic cells by their projected centres, not by the repeated
# nearest-cell positions used for map display.
xy <- xyFromCell(base,seq_len(ncell(base)))
eep <- sf::sf_project(llcrs,crs(equal,proj=TRUE),xy)
take <- which(!is.na(cellFromXY(equal,eep)))
stopifnot(min(xy[take,1])>-65+.1,max(xy[take,1])< -59-.1,
          min(xy[take,2])> -13+.1,max(xy[take,2])< -7-.1)
# WGS84 areas between parallels (constant longitude width cancels).
area_integral <- function(lat) {
  e <- sqrt(0.0066943799901413165)
  t <- sin(lat*pi/180)
  t/(1-(e*t)^2)+atanh(e*t)/e
}
lat <- xy[take,2]
wt <- area_integral(lat+1/240)-area_integral(lat-1/240)
stopifnot(all(wt>0),!anyDuplicated(take))
regional <- setNames(vector("list",4),metrics)
trend <- list()
for(i in seq_along(metrics)) {
  metric <- metrics[i]
  key <- if(i==1) "ForestCover" else metric
  native <- matrix(NA_real_,nrow=length(take),ncol=length(years))
  regional[[i]] <- setNames(vector("list",5),years)
  for(j in seq_along(years)) {

    subset_values <- function(v) {
      g <- crop(rast(pathmap(v,1,years[j])),box)
      stopifnot(compareGeom(base,g))
      values(g,mat=FALSE)
    }
    z <- subset_values(key)
    native[,j] <- z[take]
    im <- matrix(z[display_pos],480,480,byrow=TRUE)
    if(key!="AFI")stopifnot(identical(is.finite(im),is.finite(atlas$regional[[metric]][[j]])))
    regional[[i]][[j]] <- im
  }
  valid <- is.finite(native)
  if(i==1) observed <- valid
  if(i<=3) stopifnot(identical(valid,observed)) else stopifnot(all(!valid | observed))
  common <- rowSums(valid)==length(years)
  stopifnot(sum(common)>0)
  means <- apply(native[common,,drop=FALSE],2,weighted.mean,w=wt[common])
  stopifnot(max(abs(means-as.numeric(crossprod(wt[common]/sum(wt[common]),
    native[common,,drop=FALSE]))))<1e-10)
  trend[[i]] <- data.frame(metric=metric,year=years,n_region=length(take),
    n_valid=colSums(valid),n_common=sum(common),weighted_mean=means)
  print(trend[[i]])
}
write.csv(do.call(rbind,trend),file.path(folder,"regional_means.csv"),row.names=FALSE)

atlas$regional <- regional
saveRDS(atlas,file.path(folder,"maps.rds"))
