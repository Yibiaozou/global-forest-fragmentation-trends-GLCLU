# One task per year and tile. Assign each task number (1..1400) exactly once.
source("R/measure.R")
id <- as.integer(commandArgs(TRUE))
tiles <- readLines("reference/tiles.txt")
stopifnot(length(id)==1,length(tiles)==280,!anyDuplicated(tiles),
          id>=1,id<=length(tiles)*length(years))
year <- years[1+(id-1)%/%length(tiles)]
tile <- tiles[1+(id-1)%%length(tiles)]
compile_metrics()
for (k in scales) measure_tile(year,tile,k)
