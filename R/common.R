# Run scripts from the repository root.
years <- seq(2000, 2020, 5)
scales <- c(1, 5, 10, 20, 40)
metrics <- c("tca","lpi","ldi","np","ed","mpa","ai","enn","pladj")
indices <- c("CFI","SFI","AFI")
products <- c("ForestCover", toupper(metrics), indices, "Support")
out <- Sys.getenv("FRAG_OUT", "output")
out_dir <- function(...) {
  d <- file.path(out, ...)
  if (!dir.exists(d)) dir.create(d, recursive=TRUE, showWarnings=FALSE)
  if (!dir.exists(d)) stop("Cannot create ", d)
  d
}

# The input is the parent of the five unzipped annual Zenodo directories.
# A single flat folder containing the GeoTIFFs is also accepted.
pathmap <- function(v,k,y) {
  root <- Sys.getenv("FRAG_MAPS",file.path("data","maps"))
  name <- sprintf("%s_%d_%dkm.tif",v,y,k)
  paths <- file.path(root, c(
    sprintf("GLCLU_Forest_Fragmentation_%d_V5_compact/%dkm",y,k),
    sprintf("GLCLU_Forest_Fragmentation_%d_V5/%dkm",y,k),
    sprintf("%d/%dkm",y,k), sprintf("%dkm",k), "."), name)
  present <- unique(paths[file.exists(paths)])
  if (length(present)!=1L) stop("Expected one copy of ", name, " under ", root,
                                "; found ",length(present),". See FRAG_MAPS in README.md.")
  present
}
v5_limits <- function(k) {
  tab <- as.data.frame(readRDS("reference/V5_scoring_limits.rds"))
  f <- tab[tab$km==k,]
  stopifnot(nrow(f)==9, setequal(f$metric,metrics), all(f$scale_max>f$scale_min),
            f$scoring_input[f$metric=="tca"]=="rTCA", f$scoring_input[f$metric=="mpa"]=="MPA")
  f
}

# Areas in km2 for ONE native column. The 1 km release integrates WGS84;
# the multiscale release uses local cell dimensions at each native row centre.
area_grid <- function(k) {
  e2 <- 0.0066943799901413165
  rad <- pi / (4000 * 180)
  north <- round(seq(80 * 120, -60 * 120, by=-k) * 4000 / 120)
  width <- diff(round(seq(-180 * 120, 180 * 120, by=k) * 4000 / 120))
  top <- head(north, -1)
  bottom <- tail(north, -1)
  if (k == 1) {
    integral <- function(i) {
      s <- sin(i * pi / (4000 * 180))
      6378.137^2 * (1-e2) * pi / (4000 * 180 * 2) *
        (s / (1-e2*s^2) + atanh(s*sqrt(e2))/sqrt(e2))
    }
    band <- integral(top) - integral(bottom)
    inside <- integral(top-1) - integral(bottom+1)
  } else {
    lat <- (seq(max(north),min(north)+1) - 0.5) * rad
    cell <- (6378.137*rad)^2 * (1-e2) * cos(lat)/(1-e2*sin(lat)^2)^2
    band <- vapply(seq_along(top), function(j)
      sum(cell[(max(north)-top[j]+1):(max(north)-bottom[j])]), numeric(1))
    inside <- band - cell[max(north)-top+1] - cell[max(north)-bottom]
  }
  list(width=width, band=band, inside=inside)
}


shape <- function(k) terra::rast(ncols=43200/k,nrows=16800/k,xmin=-180,xmax=180,ymin=-60,ymax=80,crs="EPSG:4326")
lookup_area <- function(grid,ids,core) {
  a <- ids-1
  w <- length(grid$width)
  if(core) (grid$width[1+a%%w]-2)*grid$inside[1+a%/%w] else
    grid$width[1+a%%w]*grid$band[1+a%/%w]
}
