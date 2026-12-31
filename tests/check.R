# No packages or external data required.
source("R/build_layers.R")
for (file in list.files(".",pattern="[.]R$",recursive=TRUE,full.names=TRUE)) parse(file)
stopifnot(length(unique(readLines("reference/tiles.txt")))==280)
for (k in scales) {
  f <- v5_limits(k)
  stopifnot(all(f$direction %in% 0:1),all(f$index_group %in% indices),
            all(f$n_reference_sample<=5000000),all(f$n_reference_sample<=f$n_reference))
  g <- area_grid(k)
  stopifnot(length(g$width)==43200/k,length(g$inside)==16800/k,all(g$inside>0))
  d <- data.frame(cover=c(1,.5,.1),np=c(1,1,2),tca=c(.8,.2,0),
       core_capacity=c(.8,.8,.8),lpi=c(100,50,7),ldi=c(0,.75,.995),
       mpa=c(1,.5,.05),ed=c(0,10,50),ai=c(100,75,60),enn=c(0,0,100),
       pladj=c(100,85,60))
  result <- build_layers(d,f)
  stopifnot(all(result[1,indices]==0), all(result$Support==c(3,1,2)),
            all(result[indices]>=0 & result[indices]<=1))
}
a <- read.csv("reference/annual.csv")
h <- read.csv("reference/support_summary.csv")
stopifnot(nrow(a)==25,!anyDuplicated(a[c("year","km")]),
          all(a$forest==a$single+a$measured),all(a$forest==a$afi+a$no_ai))
for (k in scales) {
  r <- a[a$km==k,]
  b <- h[h$km==k,]
  stopifnot(sum(r$forest)==b$forest_years,sum(r$measured)==b$enn_years,
            sum(r$afi)==b$afi_years)
}
# Figure 5 uses the same 40 km locations across the four finer resolutions.
w <- readRDS("figures/inputs/windows.rds")
tab <- read.csv("reference/manuscript_scale.csv")
for(i in seq_len(nrow(tab))) {
  z <- w[[tab$index[i]]]$values
  x <- z[,match(tab$km[i],scales)]
  y <- z[,5]
  stopifnot(length(x)==tab$n[i],abs(cor(x,y)-tab$cor[i])<1e-10,
            abs(mean(x-y)-tab$bias[i])<1e-10,abs(mean(abs(x-y))-tab$mae[i])<1e-10)
}
message("Checked R syntax, scoring, annual counts and nested-scale comparisons.")
