# Supplementary Table 1. Run from the repository root.
source("R/common.R")
library(terra)
source("validation/reference.R")
dest <- out_dir("checks")
s <- readRDS("figures/inputs/sample.rds")
test <- s$test
stopifnot(nrow(test)==135,nrow(unique(test[c("tile","cell")]))==63)
ref <- t(vapply(seq_along(s$masks),function(i)
  reference(s$masks[[i]],test$west[i],test$north[i]),numeric(9)))
obs <- s$observed
one <- ref[,"NP"]==1
full <- vapply(s$masks,all,logical(1))
stopifnot(identical(colnames(ref),colnames(obs)),sum(one)==45,sum(full)==15,
          all(obs[one,"ENN"]==0),all(obs[full,"AI"]==100),
          all(ref[,"NP"]==obs[,"NP"]))
# Coded zeros are checked separately from measured nearest-neighbour distances.
obs[one,"ENN"] <- NA_real_
stopifnot(all(is.finite(ref)==is.finite(obs)))
summarise_errors <- function(r,d) {
  stopifnot(length(d)==length(r),all(is.finite(d)),all(is.finite(r)),all(r>=0))
  z <- r!=0
  stopifnot(all(d[!z]==0))
  rel <- 100*abs(d[z])/abs(r[z])
  data.frame(n=length(r),abs_mean=mean(abs(d)),abs_max=max(abs(d)),
             positive=sum(z),pct_mean=mean(rel),pct_max=max(rel))
}

pairs <- do.call(rbind,lapply(colnames(ref),function(key) {
  data.frame(test[c("year","tile","cell")],metric=key,reference=ref[,key],
             release=obs[,key],difference=obs[,key]-ref[,key])
}))
write.csv(pairs,file.path(dest,"paired_checks.csv"),row.names=FALSE)
summarise <- function(d) {
  do.call(rbind,lapply(unique(d$metric),function(key) {
    a <- d[d$metric==key & is.finite(d$reference),]
    stopifnot(all(abs(a$release-a$reference-a$difference)<1e-10))
    data.frame(metric=key,summarise_errors(a$reference,a$difference))
  }))
}
sample_summary <- summarise(pairs)
path <- if ("--native" %in% commandArgs(TRUE)) file.path(dest,"area_pairs.csv") else
          "reference/area_pairs.csv"
regional <- read.csv(path)
stopifnot(nrow(regional)==9456,!anyDuplicated(regional[c("region","cell","metric")]))
by_region <- do.call(rbind,lapply(c(unique(regional$region),"All three regions"),function(r) {
  d <- if (r=="All three regions") regional else regional[regional$region==r,]
  data.frame(region=r,summarise(d))
}))
stopifnot(all(sample_summary$pct_max<.012), all(by_region$pct_max<.017),
          all(tail(by_region$n,2)==4728),tail(by_region$positive,2)[1]==4586)
for (name in c("sample_summary","area_summary")) {
  a <- if (name=="sample_summary") sample_summary else by_region
  expected <- read.csv(file.path("reference",paste0(name,".csv")))
  stopifnot(identical(a$metric,expected$metric),all(a$n==expected$n),
            all(a$positive==expected$positive),
            max(abs(a$pct_max-expected$pct_max))<1e-6,
            max(abs(a$pct_mean-expected$pct_mean))<1e-6)
  write.csv(a,file.path(dest,paste0(name,".csv")),row.names=FALSE)
}
# In panel A only, report absolute area differences in square metres.
area <- sample_summary$metric %in% c("TCA","MPA")
sample_summary[area,c("abs_mean","abs_max")] <- sample_summary[area,c("abs_mean","abs_max")]*1e6
sample_summary$unit <- c("m2","pp","fraction","patches","m/ha","m2","pp","m","pp")
panel_b <- by_region[c("region","metric","positive","pct_mean","pct_max")]
write.csv(sample_summary,file.path(dest,"Table_1A.csv"),row.names=FALSE)
write.csv(panel_b,file.path(dest,"Table_1B.csv"),row.names=FALSE)
print(sample_summary)
print(panel_b)
