# Export a complete year/scale or a single selected tile.
source("R/fit_v5.R")
library(terra)

export_layers <- function(y,k,tile=NULL) {
  stopifnot(y %in% years,k %in% scales)
  nt <- 1200/k
  f <- v5_limits(k)
  template <- shape(k)
  if (is.null(tile)) {
    paths <- tile_paths(k,y)
    dest <- out_dir("maps",y,sprintf("%dkm",k))
  } else {
    stopifnot(tile %in% readLines("reference/tiles.txt"))
    paths <- file.path(out,"tiles",sprintf("%dkm",k),y,paste0(tile,".rds"))
    dest <- out_dir("regional",tile,y,sprintf("%dkm",k))
  }
  names(paths) <- sub("[.]rds$","",basename(paths))
  lat <- as.numeric(substr(names(paths),1,2))*ifelse(substr(names(paths),3,3)=="S",-1,1)
  lon <- as.numeric(substr(names(paths),5,7))*ifelse(substr(names(paths),8,8)=="W",-1,1)
  if (!is.null(tile)) template <- rast(nrows=nt,ncols=nt,xmin=lon,xmax=lon+10,
                                        ymin=lat-10,ymax=lat,crs="EPSG:4326")
  files <- file.path(dest,sprintf("%s_%d_%dkm.tif",products,y,k))
  if (any(file.exists(files))) stop("Output already present. Use a fresh FRAG_OUT.")
  channels <- c("cover",metrics,indices,"Support")
  layers <- lapply(channels,function(v) rast(template))
  opened <- rep(FALSE,length(layers))
  on.exit(for (j in which(opened)) try(writeStop(layers[[j]]),silent=TRUE))
  for (j in seq_along(layers)) {
    mask <- products[j]=="Support"
    names(layers[[j]]) <- products[j]
    writeStart(layers[[j]],files[j],datatype=if(mask)"INT1U" else "FLT8S",
       NAflag=if(mask)255 else -9999,gdal=c("TILED=YES","COMPRESS=DEFLATE","BIGTIFF=IF_SAFER"))
    opened[j] <- TRUE
  }
  # Stage one latitude band at a time. Assemble each output independently,
  # retaining the sparse, integer grid IDs instead of rounding coordinates.
  for (north in seq(ymax(template),ymin(template)+10,by=-10)) {
    band <- which(lat==north)
    scratch <- tempfile("band_")
    dir.create(scratch)
    for (i in band) {
      d <- build_layers(readRDS(paths[i]),f)
      row <- (d$cell-1)%/%(43200/k)-(80-north)*120/k
      col <- (d$cell-1)%%(43200/k)-(180+xmin(template))*120/k
      local <- col-(lon[i]-xmin(template))*120/k
      stopifnot(all(row>=0 & row<nt),all(local>=0 & local<nt),!anyDuplicated(d$cell))
      d$pos <- as.integer(row*ncol(template)+col+1)
      if (nrow(d)) fst::write_fst(d[c("pos",channels)],file.path(scratch,paste0(i,".fst")))
    }
    chunks <- list.files(scratch,pattern="[.]fst$",full.names=TRUE)
    for (j in seq_along(layers)) {
      v <- rep(if (products[j]=="Support") 0 else NA_real_,nt*ncol(template))
      for (part in chunks) {
        b <- fst::read_fst(part,columns=c("pos",channels[j]))
        v[b$pos] <- b[[channels[j]]]
      }
      writeValues(layers[[j]],v,1+(ymax(template)-north)*120/k,nt)
    }
    unlink(chunks)
    unlink(scratch,recursive=FALSE)
  }
  for (j in seq_along(layers)) {
    writeStop(layers[[j]])
    opened[j] <- FALSE
  }
  message("Wrote 14 layers to ",dest)
}
if (sys.nframe()==0L) {
  a <- commandArgs(TRUE)
  stopifnot(length(a) %in% 2:3)
  export_layers(as.numeric(a[1]),as.numeric(a[2]),if(length(a)==3) a[3] else NULL)
}
