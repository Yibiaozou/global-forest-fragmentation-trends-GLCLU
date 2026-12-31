# Optional rebuild from the native 2000 tiles and published 1 km layers.
source("R/common.R")
library(terra)
sites <- data.frame(tile=c("00N_060W","60N_040E","70N_100E"),
    region=c("Amazon basin","Western Russia","Siberia"),row0=c(320,200,480),
    col0=c(600,0,0),north=c(0,60,70),west=c(-60,40,100))
get_block <- function(s) {
  tile_name <- s$tile
  z0 <- rast(file.path(Sys.getenv("GLCLU_INPUT","data/native"),"2000",paste0(tile_name,".tif")))
  stopifnot(nrow(z0)==40000,ncol(z0)==40000,ymax(z0)==s$north,xmin(z0)==s$west)
  r <- round((s$row0+0:40)*100/3)
  c0 <- round((s$col0+0:40)*100/3)
  rr <- r-r[1]; cc <- c0-c0[1]
  mask <- crop(z0,ext(s$west+c0[1]/4000,s$west+c0[41]/4000,
                      s$north-r[41]/4000,s$north-r[1]/4000))
  stopifnot(nrow(mask)==max(rr),ncol(mask)==max(cc))
  code <- as.matrix(mask,wide=TRUE)
  z <- (code>=27 & code<=48) | (code>=127 & code<=148)
  stopifnot(!anyNA(z))
  area <- as.matrix(cellSize(mask,unit="km",mask=FALSE),wide=TRUE)
  getmap <- function(m) {
    name <- if(m=="cover") "ForestCover" else toupper(m)
    g <- rast(pathmap(name,1,2000))
    readStart(g)
    val <- readValues(g,row=1+(80-s$north)*120+s$row0,
             col=1+(180+s$west)*120+s$col0,nrows=40,ncols=40,mat=FALSE)
    readStop(g)
    val
  }
  maps <- lapply(c("tca","mpa","np","cover"),getmap)
  # Divide the summed forest area and the mean-cell estimate by the same
  # patch count, isolating the area approximation in the MPA comparison.
  result <- t(vapply(1:1600,function(i) {
    ix <- (i-1)%/%40+1; jx <- (i-1)%%40+1
    rows <- (rr[ix]+1):rr[ix+1]; cols <- (cc[jx]+1):cc[jx+1]
    x <- z[rows,cols]; a <- area[rows,cols]
    if(!any(x)) {
      stopifnot(all(vapply(maps,function(m)!is.finite(m[i]),logical(1))))
      return(c(NA_real_,NA_real_))
    }
    stopifnot(abs(mean(x)-maps[[4]][i])<1e-12, maps[[3]][i]>0)
    h <- 2:(nrow(x)-1); w <- 2:(ncol(x)-1)
    core <- x[h,w] & x[h-1,w] & x[h+1,w] & x[h,w-1] & x[h,w+1]
    c(sum(a[h,w][core]),sum(a[x])/maps[[3]][i])
  },numeric(2)))
  do.call(rbind,lapply(1:2,function(j) {
     a <- maps[[j]]; b <- result[,j]; keep <- is.finite(a)
     stopifnot(identical(keep,is.finite(b)))
     data.frame(region=s$region,tile=tile_name,cell=which(keep),metric=c("TCA","MPA")[j],
                reference=b[keep],release=a[keep],difference=a[keep]-b[keep])
  }))
}
full <- do.call(rbind,lapply(seq_len(3),function(i)get_block(sites[i,])))

stopifnot(nrow(full)==2*4728)
write.csv(full,file.path(out_dir("checks"),"area_pairs.csv"),row.names=FALSE)
