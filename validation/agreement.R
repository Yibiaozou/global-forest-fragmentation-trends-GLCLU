# Recalculate the three Fig. 4 index comparisons and the cover-gap strata.
source("R/common.R")
library(terra)
library(data.table)
setDTthreads(3)
refdir <- Sys.getenv("ZOU_V8","data/previous")
zip <- file.path(refdir,"Map_of_Fragmentation_Metrics_Update2.zip")
ref <- Sys.getenv("ZENODO_RDS",file.path(refdir,"frag_df_Full_glad_extent_5m_update_keyVariables.rds"))
if (!all(file.exists(c(zip,ref)))) stop("Set ZOU_V8 and ZENODO_RDS. See README.md.")
idx <- indices
message("Checking the pinned v8 files")
stopifnot(identical(unname(tools::md5sum(zip)),"422f0df57b8e39c803c000e626952ce0"),
          identical(unname(tools::md5sum(ref)),"fb24f2687b961c268e6fcbe0566326d7"))
zip <- normalizePath(zip,winslash="/")
message("Reading the full-precision reference columns")
read_reference <- function() {
  z <- readRDS(ref)
  fields <- c('cover','cover_2020',idx,paste0(idx,"_2020"))
  # Southwest corners, on the release grid (80 N to 60 S). Only 2000
  # defines the baseline; do not apply the 30% threshold again in 2020.
  k <- which(is.finite(z$cover) & z$cover>=.30)
  row <- (80-z$latitude[k])*24
  col <- (z$longitude[k]+180)*24
  stopifnot(length(k)==3151128,max(abs(row-round(row)))<1e-6,
            max(abs(col-round(col)))<1e-6)
  cell <- as.integer((round(row)-1)*8640+round(col)+1)
  stopifnot(!anyDuplicated(cell),all(cell>=1 & cell<=3360*8640))
  out <- lapply(fields,function(v) z[[v]][k])
  names(out) <- fields
  out$cell <- cell
  out
}
baseline <- read_reference()
invisible(gc())
read_pair <- function(key,y) {
  suffix <- if(y==2000) "" else "_2020"
  if (key == "cover") {
    g <- rast(pathmap("ForestCover",5,y))
    stopifnot(is.lonlat(g), nrow(g)==3360, ncol(g)==8640,
              max(abs(as.vector(ext(g))-c(-180,180,-60,80)))<1e-8)
    return(list(x=baseline[[paste0(key,suffix)]],y=values(g,mat=FALSE)[baseline$cell]))
  }
  a <- rast(sprintf("/vsizip/%s/Map_of_Fragmentation_Metrics_Update2/frag_glad_5km_extent_%s%s.tif",
                    zip,key,suffix))
  b <- rast(pathmap(toupper(key),5,y))
  stopifnot(is.lonlat(a),is.lonlat(b),nrow(a)==4320,nrow(b)==3360,
            ncol(a)==8640,ncol(b)==8640,
            max(abs(as.vector(ext(a))-c(-180,180,-90,90)))<1e-8,
            max(abs(as.vector(ext(b))-c(-180,180,-60,80)))<1e-8)
  # The archive extends another 10 degrees (240 rows) to the north.
  # Take its mask from the TIFF and the full-precision values from the RDS.
  v <- values(a,mat=FALSE)
  ref_n <- sum(is.finite(v))
  check <- v[baseline$cell+240L*8640L]
  rm(v)
  ok <- is.finite(check)
  x <- baseline[[paste0(key,suffix)]]
  stopifnot(sum(ok)==ref_n,all(is.finite(x[ok])),
            max(abs(x[ok]-check[ok])/pmax(abs(x[ok]),1e-12))<1e-6)
  x[!ok] <- NA_real_
  list(x=x,y=values(b,mat=FALSE)[baseline$cell])
}

periods <- c("2000","2020","change")
vectors <- function(a,b) list(a,b,list(x=b$x-a$x,y=b$y-a$y))
cover <- vectors(read_pair("cover",2000), read_pair("cover",2020))
gaps <- lapply(cover[1:2],function(z) 100*abs(z$y-z$x))
# Use the larger endpoint gap, not the difference between the two cover changes.
gaps[[3]] <- pmax(gaps[[1]],gaps[[2]])

target <- readRDS("figures/inputs/agreement.rds")$panels
gap_target <- as.data.frame(readRDS("figures/inputs/GLAD_agreement.rds"))
res <- list()
for (key in idx) {
  pairs <- vectors(read_pair(key,2000),read_pair(key,2020))
  for (i in seq_along(periods)) {
    period <- periods[i]
    ok <- is.finite(pairs[[i]]$x) & is.finite(pairs[[i]]$y)
    x <- pairs[[i]]$x[ok]; y <- pairs[[i]]$y[ok]
    g <- gaps[[i]][ok]
    stopifnot(all(is.finite(g)))
    bin <- ifelse(g<=1,"[0,1]",ifelse(g<=5,"(1,5]",">5"))
    for (b in c("all","[0,1]","(1,5]",">5")) {
      pick <- if(b=="all") seq_along(x) else which(bin==b)
      r <- cor(x[pick],y[pick])
      expect <- if (b=="all") target[[key]][[period]] else
        gap_target[gap_target$variable==key & gap_target$period==period & gap_target$gap_pp==b,]
      stopifnot(length(expect$n)==1,length(pick)==expect$n,abs(r-expect$r)<1e-9)
      res[[length(res)+1]] <- data.frame(index=key,period=period,gap_pp=b,
        n=length(pick),pearson=r,bias=mean(y[pick]-x[pick]))
    }
  }
}
tab <- do.call(rbind,res)
print(tab[tab$gap_pp=="all",])
write.csv(tab,file.path(out_dir("checks"),"agreement.csv"),row.names=FALSE)
