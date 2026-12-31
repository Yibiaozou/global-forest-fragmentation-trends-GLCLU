source("R/common.R")

# Physical TCA is retained for export. Only its input to CFI is relative.
scoring_input <- function(d,key) {
  x <- d[[key]]
  if (key=="tca") x <- x/d$core_capacity
  x
}

build_layers <- function(d,f) {
  stopifnot(all(c("cover",metrics,"core_capacity") %in% names(d)),
            all(d$cover>0 & d$cover<=1), all(d$core_capacity>0),
            all(d$np>=1), all(d$enn[d$np==1]==0), all(d$enn[d$np>1]>0),
            all(d$tca>=0 & d$tca<=d$core_capacity+1e-7))
  full <- d$cover==1
  scores <- lapply(seq_len(nrow(f)),function(i) {
    x <- scoring_input(d,f$metric[i])
    z <- pmin(1,pmax(0,(x-f$scale_min[i])/(f$scale_max[i]-f$scale_min[i])))
    if (f$direction[i]==0) z <- 1-z
    z[full] <- 0
    z
  })
  for (idx in indices) {
    subset <- scores[f$index_group==idx]
    stopifnot(length(subset)==3)
    d[[idx]] <- Reduce("+",subset)/3
  }
  d$Support <- ifelse(full,3L,ifelse(d$np>1,2L,1L))
  stopifnot(all(is.finite(d$AFI)==is.finite(d$ai)),
            all(d$ai[full]==100), all(d$pladj[full]==100))
  d
}
