source("R/build_layers.R")

compile_metrics <- function(fine=TRUE) {
  # Compile from text so the build tool never needs to decode the checkout path.
  compile <- function(file) Rcpp::sourceCpp(code=paste(readLines(file),collapse="\n"))
  compile("src/metrics.cpp")
  if (!fine) return(invisible(NULL))
  old <- Sys.getenv("PKG_LIBS", unset=NA_character_)
  on.exit(if (is.na(old)) Sys.unsetenv("PKG_LIBS") else Sys.setenv(PKG_LIBS=old))
  # geodesic.h and the geodesic routines are distributed with PROJ.
  if (.Platform$OS.type=="windows") {
    home <- Sys.getenv("RTOOLS_HOME",sprintf("C:/rtools%s%s",R.version$major,substr(R.version$minor,1,1)))
    pc <- file.path(home,"x86_64-w64-mingw32.static.posix/lib/pkgconfig/gdal.pc")
    libs <- sub(".* -lgdal ","-lgdal ",grep("^CONFIG_INST_LIBS=",readLines(pc),value=TRUE))
    Sys.setenv(PKG_LIBS=paste("-Wl,--start-group",libs,"-Wl,--end-group"))
  } else Sys.setenv(PKG_LIBS="-lproj")
  compile("src/geodesic_check.cpp")
}

# mask: north-first, row-major bytes. Breaks: zero-based native cell edges.
# Return one row per forest window. ids refer to the complete analysis grid.
measure <- function(mask,xb,yb,north,k,ids,grid=area_grid(k)) {
  stopifnot(k %in% scales, length(ids)==(length(xb)-1)*(length(yb)-1),
            all(ids>=1 & ids<=length(grid$width)*length(grid$inside)))
  m <- as.data.frame(measure_grid(mask,as.integer(xb),as.integer(yb),north))
  keep <- which(m$cover>0)
  m <- m[keep,]
  if (k==1) {
    fine <- as.data.frame(paired_reference(mask,as.integer(xb),as.integer(yb),north))[keep,]
    stopifnot(all(fine$np==m$np),all(fine$cover==m$cover))
    m[c("tca","mpa","ed","enn")] <- fine[c("tca","mpa","ed","enn")]
  } else {
    m[c("tca","mpa","ed","enn")] <- m[c("tca_km2","mpa_km2","ed_m_ha","enn_m")]
  }
  m <- m[c("cover",metrics)]
  m$cell <- ids[keep]
  m$core_capacity <- lookup_area(grid,m$cell,TRUE)
  m$enn[m$np==1] <- 0
  full <- m$cover==1
  m$ai[full] <- m$pladj[full] <- m$lpi[full] <- 100
  m$ed[full] <- m$ldi[full] <- 0
  m
}

# first_row and first_col are zero-based offsets in nominal 1 km windows.
read_block <- function(g,k,first_row,first_col,height,width,grid=area_grid(k)) {
  stopifnot(all(c(first_row,first_col,height,width)%%k==0),
            first_row>=0,first_col>=0,height>0,width>0,
            first_row+height<=1200,first_col+width<=1200)
  edge <- function(start,n) round(seq(start,start+n,by=k)*100/3)
  y <- edge(first_row,height)
  x <- edge(first_col,width)
  nr <- diff(range(y)); nc <- diff(range(x))
  z <- raw(nr*nc)
  for (j in seq(0,nr-1,by=100)) {
    h <- min(100,nr-j)
    a <- terra::readValues(g,row=y[1]+1+j,col=x[1]+1,nrows=h,ncols=nc,mat=FALSE)
    z[(j*nc+1):((j+h)*nc)] <- forest_mask(a)
  }
  rows <- ((80-terra::ymax(g))*120+first_row)/k+seq_len(height/k)-1
  cols <- ((terra::xmin(g)+180)*120+first_col)/k+seq_len(width/k)
  ids <- as.integer(outer(cols,rows*length(grid$width),"+"))
  measure(z,x-x[1],y-y[1],terra::ymax(g)-y[1]/4000,k,ids,grid)
}

native_tile <- function(year,tile) {
  path <- file.path(Sys.getenv("GLCLU_INPUT","data/native"),year,paste0(tile,".tif"))
  g <- terra::rast(path)
  north <- as.numeric(substr(tile,1,2))*if (substr(tile,3,3)=="S") -1 else 1
  west <- as.numeric(substr(tile,5,7))*if (substr(tile,8,8)=="W") -1 else 1
  stopifnot(terra::is.lonlat(g),terra::nlyr(g)==1,nrow(g)==40000,ncol(g)==40000,
            max(abs(as.vector(terra::ext(g))-c(west,west+10,north-10,north)))<1e-8,
            north<=80,north>=-50,west>=-180,west<=170)
  g
}

measure_tile <- function(y,tile,k) {
  dest <- file.path(out_dir("tiles",sprintf("%dkm",k),y),paste0(tile,".rds"))
  if (file.exists(dest)) stop("Existing tile: ",dest,". Use a fresh FRAG_OUT.")
  g <- native_tile(y,tile)
  grid <- area_grid(k)
  terra::readStart(g)
  on.exit(terra::readStop(g))
  parts <- lapply(seq(0,1160,by=40),function(i) read_block(g,k,i,0,40,1200,grid))
  d <- do.call(rbind,parts)
  rownames(d) <- NULL
  stopifnot(!anyDuplicated(d$cell))
  saveRDS(d,paste0(dest,".part"),compress=FALSE)
  stopifnot(file.rename(paste0(dest,".part"),dest))
  message(y," ",tile," ",k," km: ",nrow(d)," forest windows.")
}
if (sys.nframe()==0L) {
  args <- commandArgs(TRUE)
  if (length(args)!=3) stop("Usage: Rscript R/measure.R 2000 00N_060W 1")
  y <- as.numeric(args[1]); tile <- args[2]; k <- as.numeric(args[3])
  stopifnot(y %in% years,k %in% scales,grepl("^[0-9]{2}[NS]_[0-9]{3}[EW]$",tile))
  compile_metrics(k==1)
  measure_tile(y,tile,k)
}
