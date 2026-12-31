# Independent reference: no production C++ or standardisation functions.
# The mask is a logical matrix ordered from north to south.
reference <- function(z,west,north) {
  h <- nrow(z); w <- ncol(z)
  N <- h*w; F <- sum(z)
  stopifnot(F>0)
  ry <- north-(0:h)/4000
  rx <- west+(0:w)/4000
  g <- rast(nrows=h,ncols=w,xmin=west,xmax=rx[w+1],ymax=north,ymin=ry[h+1],crs="EPSG:4326")
  pos <- which(as.vector(t(z)))
  values(g) <- ifelse(as.vector(t(z)),1,NA_real_)
  id <- values(patches(g,directions=8),mat=FALSE)[pos]
  sizes <- as.numeric(table(id)); np <- length(sizes)
  stopifnot(sum(sizes)==F)

  # Sum cell areas by location. A non-forest border excludes exterior cells
  # from core area, while all forest cells contribute to mean patch area.
  areas <- as.matrix(cellSize(g,unit="km",mask=FALSE),wide=TRUE)
  pad <- rbind(FALSE,cbind(FALSE,z,FALSE),FALSE)
  rr <- 1:h; cc <- 1:w
  core <- z & pad[rr,cc+1] & pad[rr+2,cc+1] &
              pad[rr+1,cc] & pad[rr+1,cc+2]
  tca <- sum(areas[core])
  mpa <- sum(areas[z])/np
  lpi <- 100*max(sizes)/N
  ldi <- 1-sum(sizes^2)/N^2

  # Geodesic edge lengths and an independently measured polygon denominator.
  ns <- geosphere::distGeo(cbind(west,ry[-1]),cbind(west,ry[-(h+1)]))
  lat <- ry[-c(1,h+1)]
  ew <- geosphere::distGeo(cbind(west,lat),cbind(rx[2],lat))
  len <- sum(ns*rowSums(z[,-1]!=z[,-w]))+sum(ew*rowSums(z[-1,]!=z[-h,]))
  polygon <- cbind(c(west,rx[w+1],rx[w+1],west,west),c(north,north,ry[h+1],ry[h+1],north))
  ed <- len*10000/geosphere::areaPolygon(polygon)
  enn <- NA_real_
  if(np>1) {
    xy <- xyFromCell(g,pos)
    pairs <- which(outer(id,id,"!="),arr.ind=TRUE)
    d <- geosphere::distGeo(xy[pairs[,1],,drop=FALSE],xy[pairs[,2],,drop=FALSE])
    enn <- mean(tapply(d,id[pairs[,1]],min))
  }

  # Count like sides once. The maximum for F cells is 2F-ceiling(2*sqrt(F)).
  # Exhaustively minimise rows + columns across enclosing integer rectangles.
  like <- sum(z[,-1] & z[,-w])+sum(z[-1,] & z[-h,])
  rows <- seq_len(F)
  upper <- 2*F-min(rows+ceiling(F/rows))
  ai <- if(F==1) NA_real_ else 100*like/upper
  pladj <- if(F==N) 100 else 100*like/(2*F)
  c(TCA=tca,LPI=lpi,LDI=ldi,NP=np,ED=ed,MPA=mpa,AI=ai,ENN=enn,PLADJ=pladj)
}
