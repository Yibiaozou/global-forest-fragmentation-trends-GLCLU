# Optional independent refit, not required to reproduce the published scores.
source("R/build_layers.R")

tile_paths <- function(k, dates=years) {
  tiles <- readLines("reference/tiles.txt")
  stopifnot(length(tiles)==280L,!anyDuplicated(tiles),k %in% scales)
  paths <- file.path(out,"tiles",sprintf("%dkm",k),rep(dates,each=length(tiles)),
                     paste0(rep(tiles,length(dates)),".rds"))
  missing <- paths[!file.exists(paths)]
  if (length(missing)) stop(length(missing)," missing tiles. First: ",missing[1])
  paths
}

# Use global finite-row ranks so that small tiles are not over-represented.
fit_limits <- function(paths,template,cap=5000000L,seed=20260714L) {
  keys <- template$metric
  counts <- vapply(paths,function(p) {
    d <- readRDS(p)
    vapply(keys,function(key) sum(is.finite(scoring_input(d,key))),numeric(1))
  },numeric(length(keys)))
  totals <- rowSums(counts)
  stopifnot(all(totals>0))
  set.seed(seed)
  ranks <- lapply(totals,function(n) {
    if (n<=cap) seq_len(n) else sort.int(sample.int(n,cap),method="radix")
  })
  bounds <- t(apply(counts,1,cumsum))
  samples <- lapply(ranks,function(r) numeric(length(r)))
  for (j in seq_along(paths)) {
    d <- readRDS(paths[j])
    for (i in seq_along(keys)) {
      end <- bounds[i,j]; start <- end-counts[i,j]
      lo <- findInterval(start,ranks[[i]])+1L
      hi <- findInterval(end,ranks[[i]])
      if (lo>hi) next
      v <- scoring_input(d,keys[i])
      samples[[i]][lo:hi] <- v[is.finite(v)][ranks[[i]][lo:hi]-start]
    }
  }
  q <- vapply(samples,quantile,numeric(2),probs=c(.25,.75),names=FALSE,type=7)
  f <- template
  f$q25 <- q[1,]; f$q75 <- q[2,]; f$iqr <- f$q75-f$q25
  f$lower_outlier_cutoff <- f$q25-1.5*f$iqr
  f$upper_outlier_cutoff <- f$q75+1.5*f$iqr
  f$n_reference <- totals
  f$n_reference_sample <- lengths(samples)
  f$n_reference_after_outlier_filter <- 0
  f$scale_min <- Inf; f$scale_max <- -Inf
  # Only the quartiles are sampled. Inspect every finite row for the endpoints.
  for (p in paths) {
    d <- readRDS(p)
    for (i in seq_along(keys)) {
      x <- scoring_input(d,keys[i])
      a <- x[is.finite(x) & x>=f$lower_outlier_cutoff[i] & x<=f$upper_outlier_cutoff[i]]
      if (!length(a)) next
      f$n_reference_after_outlier_filter[i] <- f$n_reference_after_outlier_filter[i]+length(a)
      f$scale_min[i] <- min(f$scale_min[i],a)
      f$scale_max[i] <- max(f$scale_max[i],a)
    }
  }
  stopifnot(all(f$scale_max>f$scale_min))
  f$reference_method <- sprintf("Independent pooled refit: cap %d; seed %d; exact in-fence extrema",cap,seed)
  f$standardization_method <- "pooled_all_years_iqr_filtered_minmax"
  f
}
if (sys.nframe()==0L) {
  k <- as.numeric(commandArgs(TRUE))
  stopifnot(length(k)==1,k %in% scales)
  fit <- fit_limits(tile_paths(k),v5_limits(k))
  write.csv(fit,file.path(out_dir("refit"),sprintf("limits_%dkm.csv",k)),row.names=FALSE)
}
