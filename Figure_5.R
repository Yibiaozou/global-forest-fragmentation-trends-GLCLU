# From this folder: Rscript --vanilla Figure_5.R
library(grid)
raw <- readRDS("inputs/windows.rds")
indices <- c("CFI","SFI","AFI")
sizes <- c(1,5,10,20)
stopifnot(identical(names(raw),indices))
summarise <- function(obj) {
  m <- obj$values
  stopifnot(identical(colnames(m),paste0("km",c(sizes,40))),
            !anyDuplicated(obj$cell),length(obj$cell)==nrow(m),
            all(is.finite(m)),min(m)>=0,max(m)<=1)
  x <- m[,5]
  bin <- pmin(19L,floor(20*x))
  groups <- split(seq_along(x),bin)
  result <- lapply(seq_along(sizes),function(i) {
    y <- m[,i]
    delta <- y-x
    b <- as.data.frame(t(vapply(groups,function(j) {
      c(bin=bin[j[1]],n=length(j),direct=mean(x[j]),fine=mean(y[j]),delta=mean(delta[j]))
    },numeric(5))))
    stopifnot(sum(b$n)==length(x),abs(weighted.mean(b$delta,b$n)-mean(delta))<1e-12)
    list(b=b[b$n>=100,],r=cor(x,y),md=mean(delta),mae=mean(abs(delta)),
         q=unname(quantile(delta,c(.05,.25,.50,.75,.95))))
  })
  # Direct scores index matrix rows. Include an exact 1 in the last bin.
  id <- function(z) pmin(99L,as.integer(z*100))
  z <- matrix(tabulate(1L+id(x)+100L*id(m[,1]),10000L),100,100)
  stopifnot(sum(z)==nrow(m),max(z)<1e5)
  list(n=nrow(m),z=z,series=result)
}
dat <- lapply(raw,summarise)
stopifnot(all(vapply(dat[1:2],function(m) m$n,integer(1))==113310L),dat$AFI$n<=113310)
W <- 180
H <- 194
ink <- "#132F38"
secondary <- "#38545F"
rule <- "#C8D6D7"
source("science_palette.R", local=TRUE)
tones <- index_colours[indices]
stopifnot(!anyNA(tones))
pal <- colorRampPalette(c("#D5EEEA","#88D4CB","#2FAEAE","#1B7390","#353E77","#271442"),
                        space="Lab")(256)
mm <- function(v) unit(v,"mm")
Y <- function(y) unit(1,"npc")-mm(y)
label <- function(x,y,value,sz=8,col=ink,bold=FALSE,align="centre",angle=0) {
  grid.text(value,mm(x),Y(y),just=c(align,"centre"),rot=angle,
            gp=gpar(fontfamily="Arial",fontsize=sz,col=col,lineheight=1.04,
                    fontface=if(bold) "bold" else "plain"))
}
line <- function(x,y,u,v,col=rule,width=.6,dash=1,cap="butt") {
  grid.segments(mm(x),Y(y),mm(u),Y(v),
    gp=gpar(col=col,lwd=width,lty=dash,lineend=cap))
}
rect <- function(x,y,w,h,fill=NA,edge=NA,width=.55,dash=1) {
  grid.rect(mm(x+w/2),Y(y+h/2),mm(w),mm(h),
            gp=gpar(fill=fill,col=edge,lwd=width,lty=dash,linejoin="mitre"))
}

dot <- function(x,y,r=.55) {
  grid.circle(mm(x),Y(y),mm(r),gp=gpar(fill="white",col=ink,lwd=.55))
}
minus <- function(x) sub("^-","\u2212",x)
raster_at <- function(img,x,y,w,h) {
  # Expand each bin to a block of identical pixels so PDF viewers do
  # not blur the edges of sparse bins at journal width.
  if(names(dev.cur())=="cairo_pdf" && nrow(img)>1) {
    k <- ceiling(w/25.4*550/ncol(img))
    img <- img[rep(seq_len(nrow(img)),each=k),rep(seq_len(ncol(img)),each=k)]
  }
  grid.raster(as.raster(img),mm(x+w/2),Y(y+h/2),mm(w),mm(h),interpolate=FALSE)
}
x0 <- c(17,73,129)
w <- 46
colours <- c("#0A606B","#CF611E","#4F58AC","#AA3A71")
mark <- function(x,y,k,size=1.75) {
  grid.points(mm(x),Y(y),pch=c(21,24,22,23)[k],
              size=mm(size*c(1.07,1.12,.94,1.18)[k]),
              gp=gpar(fill=colours[k],col="white",lwd=.45))
}
values_axis <- function(x,y) {
  ticks <- c(0,.25,.5,.75,1)
  line(x+ticks*w,y,x+ticks*w,y+.85,secondary,.6)
  label(x+ticks*w,y+3.2,c("0","0.25","0.5","0.75","1"),7.2,secondary)
}

density_plot <- function(i) {
  a <- dat[[i]]
  x <- x0[i]; y <- 10
  label(x-1,4,letters[i],11.8,ink,TRUE,"left")
  label(x+w/2,4,indices[i],10,tones[i],TRUE)
  label(x+w,4,sprintf("r = %.3f",a$series[[1]]$r),8,ink,FALSE,"right")
  img <- matrix(pal[1L+floor(255*log10(pmax(1,a$z))/5)],nrow=100)
  img[a$z==0] <- "white"
  raster_at(t(img)[100:1,],x,y,w,w)
  rect(x,y,w,w,NA,secondary,.65)
  line(x,y+w,x+w,y,"#B5401D",1,"43")
  b <- a$series[[1]]$b
  dot(x+w*b$direct,y+w*(1-b$fine),.67)
  ticks <- c(0,.25,.5,.75,1)
  line(x-.85,y+w*(1-ticks),x,y+w*(1-ticks),secondary,.62)
  label(x-1.6,y+w*(1-ticks),c("0","0.25","0.5","0.75","1"),7.25,secondary,FALSE,"right")
  values_axis(x,y+w)
}
density_key <- function(y) {
  label(7,y,"Windows per bin",7.9,ink,TRUE,"left")
  raster_at(matrix(pal,1),34,y-1.45,64,2.9)
  at <- 34+64*(0:5)/5
  line(at,y+1.45,at,y+2.2,secondary,.56)
  label(at,y+4.7,c("1","10","100","1k","10k","100k"),7.2,secondary)
  line(112,y,122,y,"#B5401D",1,"43")
  label(124,y,"1:1",8,ink,FALSE,"left")
  dot(141,y,.73)
  label(144,y,"Bin mean",8,ink,FALSE,"left")
}

profiles <- function(i) {
  x <- x0[i]; y <- 88
  h <- 39
  Yval <- function(z) y+h*(.225-z)/.6
  label(x-1,y-5,letters[i+3],11.8,ink,TRUE,"left")
  label(x+w/2,y-5,indices[i],9.5,tones[i],TRUE)
  ticks <- (-3:2)/10
  line(x,Yval(ticks),x+w,Yval(ticks),"#D6E3E3",.54)
  line(x+w*c(.25,.5,.75),y,x+w*c(.25,.5,.75),y+h,"#E4EBEB",.48)
  line(x,Yval(0),x+w,Yval(0),secondary,.85,"43")
  line(x,y,x,y+h,secondary,.64)
  line(x,y+h,x+w,y+h,secondary,.64)
  label(x-1.55,Yval(ticks),minus(c("-0.3","-0.2","-0.1","0","+0.1","+0.2")),7.15,secondary,FALSE,"right")
  values_axis(x,y+h)
  for(k in 4:1) {
    b <- dat[[i]]$series[[k]]$b
    u <- x+w*b$direct
    v <- Yval(b$delta)
    stopifnot(all(v>=y & v<=y+h))
    j <- which(diff(b$bin)==1)
    line(u[j],v[j],u[j+1],v[j+1],colours[k],1.32)
    mark(u,v,k,1.65)
  }
}
scale_key <- function(y) {
  for(k in 1:4) {
    x <- 33+32*(k-1)
    line(x,y,x+9,y,colours[k],1.3)
    mark(x+4.5,y,k,2.2)
    label(x+11,y,paste(sizes[k],"km"),8.2,ink,FALSE,"left")
  }
}

spread <- function(y) {
  label(1,y+4,"g",11.8,ink,TRUE,"left")
  yy <- y+13.1+(0:3)*6.4
  label(13.5,yy,paste(sizes,"km"),7.8,ink,TRUE,"right")
  for(i in 1:3) {
    x <- x0[i]; width <- 36
    X <- function(t) x+(t+.4)/.8*width
    label(x+w/2,y+4,indices[i],9.4,tones[i],TRUE)
    label(x+42.7,y+4,"Mean |\u0394|",7.65,ink,TRUE)
    line(x,y+7.5,x+48,y+7.5,rule,.7)
    ticks <- c(-.4,0,.4)
    line(X(ticks),y+9.2,X(ticks),y+35,rule,.6)
    line(X(0),y+9.2,X(0),y+35,secondary,.87,"33")
    for(j in 1:4) {
      s <- dat[[i]]$series[[j]]
      q <- X(s$q)
      stopifnot(min(q)>=x,max(q)<=x+width)
      line(q[1],yy[j],q[5],yy[j],colours[j],.97)
      line(q[c(1,5)],yy[j]-.9,q[c(1,5)],yy[j]+.9,colours[j],.87)
      rect(q[2],yy[j]-1.4,q[4]-q[2],2.8,colours[j])
      line(q[3],yy[j]-1.77,q[3],yy[j]+1.77,"white",1.75)
      line(q[3],yy[j]-1.65,q[3],yy[j]+1.65,ink,.86)
      label(x+42.7,yy[j],sprintf("%.3f",s$mae),8,ink)
    }
    label(X(ticks),y+37.6,minus(c("-0.4","0","+0.4")),7,secondary)
  }
  label(96,y+43.3,"\u0394 = finer-scale mean \u2212 direct 40 km index",8.4)
}
render <- function() {
  on.exit(dev.off())
  grid.newpage()
  for(i in 1:3) density_plot(i)
  label(3,33,"Mean of 1 km cells",8.4,ink,angle=90)
  label(96,64.2,"Direct 40 km index",8.4)
  density_key(69.8)
  line(1,77.4,179,77.4,"#9FB6B7",.72)
  for(i in 1:3) profiles(i)
  label(3,107.5,"Mean difference (\u0394)",8.4,ink,angle=90)
  label(96,135,"Direct 40 km index",8.4)
  scale_key(140.7)
  line(1,145.2,179,145.2,"#9FB6B7",.72)
  spread(146)
}

stem <- file.path(Sys.getenv("FIGURE_OUT","figures"),"Fig_05_scales_science")
dir.create(dirname(stem),showWarnings=FALSE,recursive=TRUE)
cairo_pdf(paste0(stem,".pdf"),width=W/25.4,height=H/25.4,family="Arial",fallback_resolution=600)
render()
ragg::agg_png(paste0(stem,".png"),W,H,units="mm",res=300,background="white")
render()
if(!"--proof" %in% commandArgs(TRUE)) {
  ragg::agg_tiff(paste0(stem,".tif"),W,H,units="mm",res=600,background="white",compression="lzw")
  render()
  if(requireNamespace("svglite",quietly=TRUE)) {
    svglite::svglite(paste0(stem,".svg"),width=W/25.4,height=H/25.4)
    render()
  }
}
