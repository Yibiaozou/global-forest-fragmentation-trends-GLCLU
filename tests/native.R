# Compare the reassembled native workflow with all archived observations.
source("R/measure.R")
compile_metrics()
s <- readRDS("figures/inputs/sample.rds")
f <- v5_limits(1)
grid <- area_grid(1)
one_window <- function(z,north,west) {
  id <- round((80-north)*120)*43200+round((west+180)*120)+1
  d <- measure(as.raw(t(z)),c(0,ncol(z)),c(0,nrow(z)),north,1,id,grid)
  build_layers(d,f)
}
obs <- do.call(rbind,lapply(seq_along(s$masks),function(i)
  one_window(s$masks[[i]],s$test$north[i],s$test$west[i])))
x <- as.matrix(obs[tolower(colnames(s$observed))])
stopifnot(nrow(x)==135,all(is.finite(x)==is.finite(s$observed)))
err <- apply(abs(x-s$observed),2,max,na.rm=TRUE)
print(err)
stopifnot(max(err)<1e-6,all(obs$enn[obs$np==1]==0))
z <- matrix(FALSE,33,33)
stopifnot(nrow(one_window(z,0,0))==0)
z[1,1] <- TRUE
a <- one_window(z,0,0)
stopifnot(a$Support==1,a$enn==0,is.na(a$ai),is.na(a$AFI))
z[2,2] <- TRUE
b <- one_window(z,0,0)
stopifnot(b$np==1,b$enn==0,is.finite(b$AFI))
z[33,33] <- TRUE
c1 <- one_window(z,0,0)
stopifnot(c1$Support==2,c1$enn>0)
z[] <- TRUE
u <- one_window(z,0,0)
stopifnot(u$Support==3,u$ai==100,u$pladj==100,all(u[indices]==0))
message("Native checks passed.")
