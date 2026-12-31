# Figure 2. From this directory: Rscript --vanilla Figure_2.R
# The bundled inputs are sufficient to redraw all four formats.
library(grid)
a <- readRDS("inputs/maps.rds")
dist <- read.csv("inputs/distributions.csv")
trend <- read.csv("inputs/regional_means.csv")
vars <- c("cover","CFI","SFI","AFI")
years <- seq(2000,2020,5)
for(key in vars) {
  d <- dist[dist$metric==key,]
  t <- trend[trend$metric==key,]
  stopifnot(identical(dim(a$global[[key]]),dim(a$land)),
            identical(dim(a$global[[key]]),c(1070L,2310L)),
            all(vapply(a$regional[[key]],function(v) identical(dim(v),c(480L,480L)),logical(1))),
            identical(names(a$regional[[key]]),as.character(years)),
            all(t$year==years),nrow(t)==5,length(unique(t$n_common))==1L,
            all(t$n_valid>=t$n_common),all(t$weighted_mean>=0 & t$weighted_mean<=1),
            nrow(d)==40, abs(sum(d$fraction)-1)<1e-10,
            max(abs(d$n/sum(d$n)-d$fraction))<1e-10)
}
W <- 180
H <- 209
ink <- "#132F38"
secondary <- "#38545F"
rule <- "#C8D6D7"
source("science_palette.R", local=TRUE)
tones <- c(cover="#116145", index_colours)[vars]
stopifnot(!anyNA(tones))
cover_pal <- colorRampPalette(c("#FFF6C5","#D4E793","#73BF83","#28836B","#004139"),space="Lab")(256)
index_pal <- colorRampPalette(c("#FFF1CF","#F6BD64","#E57E44","#BD404F","#772A60","#321942"),space="Lab")(256)
missing_colour <- "#CED9DD"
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
dot <- function(x,y,r,fill,edge=NA,width=.6) {
  grid.circle(mm(x),Y(y),mm(r),gp=gpar(fill=fill,col=edge,lwd=width))
}

raster_map <- function(v,x,y,w,h,ramp,global=FALSE) {
  good <- is.finite(v)
  stopifnot(all(v[good]>=0),all(v[good]<=1))
  img <- matrix(ramp[1L+round(v*255)],nrow=nrow(v))
  img[!good] <- missing_colour
  if(global) {
    mask <- a$land
    north <- a$parallels[[6]][1,2]
    centres <- a$bbox[4]-(seq_len(nrow(v))-.5)*diff(a$bbox[3:4])/nrow(v)
    mask[centres>north,] <- FALSE
    img[!good & !mask] <- "transparent"
  }
  # Preserve native pixels at print resolution, antialias the smaller preview.
  preview <- names(dev.cur())=="agg_png"
  grid.raster(as.raster(img),mm(x+w/2),Y(y+h/2),mm(w),mm(h),interpolate=preview)
}
globe <- function(i,x,y,w,ramp) {
  b <- a$bbox
  k <- w/(b[2]-b[1])
  gx <- function(u) x+(u-b[1])*k
  gy <- function(v) y+(b[4]-v)*k
  # The graticule is drawn behind the land and data, in the same projection.
  frame <- rbind(a$meridians[[1]],a$meridians[[7]][nrow(a$meridians[[7]]):1,])
  grid.polygon(mm(gx(frame[,1])),Y(gy(frame[,2])),
    gp=gpar(fill="#F8FBFC",col="#C9D6DA",lwd=.55))
  for(curve in c(a$meridians[2:6],a$parallels[2:5])) {
    grid.lines(mm(gx(curve[,1])),Y(gy(curve[,2])),
      gp=gpar(col="#DDE7EA",lwd=.47))
  }
  raster_map(a$global[[i]],x,y,w,(b[4]-b[3])*k,ramp,TRUE)
  if(i==1) {
    # Enlarged outline around the centre of the regional footprint.
    atx <- gx(mean(a$region[1:2]))
    aty <- gy(mean(a$region[3:4]))
    for(j in 1:2) rect(atx-1.35,aty-1.35,2.7,2.7,NA,c("white",ink)[j],c(2.4,.95)[j])
  }
}
key <- function(i,x,y,w,ramp) {
  d <- dist[dist$metric==vars[i],]
  heights <- d$fraction*21
  dx <- w/nrow(d)
  rect(x+d$lower*w,y-heights,dx*.88,heights,"#637C85")
  grid.raster(as.raster(matrix(ramp,1)),mm(x+w/2),Y(y+1.29),mm(w),mm(2.2),interpolate=TRUE)
  marks <- x+w*(0:4)/4
  line(marks,y+2.4,marks,y+3.07,secondary,.5)
  label(marks,y+4.95,if(i==1)c("0","25","50","75","100%") else
          c("0","0.25","0.5","0.75","1"),6.85,secondary)
}
series <- function(i,xs,y,w,ramp) {
  h <- w*diff(a$region[3:4])/diff(a$region[1:2])
  key <- vars[i]
  for(j in 1:5) {
    x <- xs[j]-w/2
    raster_map(a$regional[[key]][[j]],x,y,w,h,ramp)
    rect(x,y,w,h,NA,rule,.42)
  }
  # Use identical vertical units for all rows, shifting only the origin.
  z <- trend$weighted_mean[trend$metric==key]
  at <- y+h+10.3-75*(z-mean(range(z)))
  line(xs,y+h+.6,xs,at-1.5,"#D4E0E2",.5,"22")
  grid.lines(mm(xs),Y(at),gp=gpar(col=tones[i],lwd=1.45,linejoin="round"))
  dot(xs,at,1.07,tones[i],"white",.7)
  labels <- if(i==1) sprintf("%.1f%%",100*z) else sprintf("%.3f",z)
  label(xs,at+3.6,labels,7.75,tones[i],TRUE)
}
render <- function() {
  on.exit(dev.off())
  grid.newpage()
  xs <- seq(87.7,169.1,length.out=5)
  label(c(37.9,mean(xs)),4.2,c("Global","Southern Amazon"),9.9,ink,TRUE)
  line(c(1.5,78.2),7.3,c(74.5,178.6),7.3,rule,.65)
  label(c(37.9,xs),10.7,c(2020,years),8.65,secondary,TRUE)
  for(i in 1:4) {
    y <- 14+(i-1)*48.6
    ramp <- if(i==1) cover_pal else index_pal
    line(1.4,y,178.6,y,rule,.72)
    label(1.25,y+6.45,letters[i],11.8,ink,TRUE,"left")
    label(7.7,y+6.45,c("Forest cover","CFI","SFI","AFI")[i],9.65,tones[i],TRUE,"left")
    key(i,33.2,y+5.75,38.8,ramp)
    globe(i,1.5,y+12.9,73,ramp)
    series(i,xs,y+2.6,19,ramp)
  }
}
stem <- file.path(Sys.getenv("FIGURE_OUT","figures"),"Fig_02_atlas_science")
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
