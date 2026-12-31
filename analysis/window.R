source("R/common.R")
library(terra)
folder <- out_dir("analysis")
palette_dir <- "figures"
ex <- readRDS(file.path(palette_dir,"inputs/window.rds"))
s <- ex$s
row <- 80*120+s$r+1
col <- 120*120+s$c+1
id <- (row-1)*43200+col
g <- area_grid(1)
ex$area <- c(TCA=lookup_area(g,id,TRUE))
f <- as.data.frame(readRDS("reference/V5_scoring_limits.rds"))
f <- f[f$km==1,]
for(i in seq_len(nrow(f))){
  j <- match(toupper(f$metric[i]),ex$limits$metric)
  ex$limits$scale_min[j] <- f$scale_min[i]
  ex$limits$scale_max[j] <- f$scale_max[i]
}
read_example <- function(key) {
  r <- rast(pathmap(key,1,2020))
  readStart(r)
  on.exit(readStop(r))
  matrix(readValues(r,row=row-3,col=col-9,nrows=8,ncols=12,mat=FALSE),8,12,byrow=TRUE)
}
ex$map <- read_example("CFI")
ex$s$CFI <- ex$map[4,10]
ex$s$SFI <- read_example("SFI")[4,10]
ex$s$AFI <- read_example("AFI")[4,10]
ex$score[1] <- 1-ex$s$TCA/ex$area[1]
print(ex$s)
print(ex$area)
print(ex$score)
saveRDS(ex,file.path(folder,"window.rds"))
