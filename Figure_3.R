# Run here with Rscript --vanilla Figure_3.R. No external maps required.
library(grid)
region <- readRDS("inputs/region.rds")
dist <- readRDS("inputs/distributions.rds")
avail <- readRDS("inputs/coverage.rds")
s <- readRDS("inputs/sample.rds")
km <- c(1,5,10,20,40)
index <- c("CFI","SFI","AFI")
stopifnot(identical(region$centre,c(116,29)),region$year==2020,
          all(diff(region$box[1:2])==480000,diff(region$box[3:4])==480000),
          all(avail$km==km),all(avail$forest_all>=avail$afi_all),
          all(avail$afi_all>=avail$enn_all),nrow(dist)==600)
numerator <- as.matrix(avail[c("enn_years","enn_all","afi_years","afi_all")])
denominator <- as.matrix(avail[c("forest_years","forest_all","forest_years","forest_all")])
shown <- as.matrix(avail[c("ENN_pooled","ENN_complete","AFI_pooled","AFI_complete")])
stopifnot(max(abs(100*numerator/denominator-shown))<1e-10)
for(key in index) for(j in 1:5) {
  v <- region$maps[[key]][[j]]
  d <- dist[dist$index==key & dist$km==km[j],]
  stopifnot(identical(dim(v),c(720L,720L)),min(v,na.rm=TRUE)>=0,
            max(v,na.rm=TRUE)<=1,nrow(d)==40,
            all(d$lower==(0:39)/40),all(d$upper==(1:40)/40),
            all(abs(100*d$n/sum(d$n)-d$percent)<1e-9),
            abs(sum(d$percent)-100)<1e-7)
}
# Three real windows, selected for legibility, from the same Amazon tile.
ids <- with(s$test,which(tile=="00N_060W"))
sel <- ids[match(c("2000 414625","2010 384602","2010 384601"),
                 with(s$test,paste(year[ids],cell[ids])))]
masks <- s$masks[sel]
stopifnot(all(s$test$ref_np[sel]==c(16,1,1)),
          all(vapply(masks,all,logical(1))==c(FALSE,TRUE,FALSE)))
W <- 180
H <- 221
ink <- "#132F38"
secondary <- "#38545F"
rule <- "#C8D6D7"
source("science_palette.R", local=TRUE)
tones <- index_colours[index]
stopifnot(!anyNA(tones))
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

left <- 16.4
size <- 31.2
X <- left+(0:4)*32.8
maps <- function() {
  label(1,3.8,"a",11.8,ink,TRUE,"left")
  label(6.3,3.8,"Regional",8.5,ink,TRUE,"left")
  label(X+size/2,3.8,paste(km,"km"),9,ink,TRUE)
  for(i in 1:3) {
    y <- 8+(i-1)*32.4
    label(7.7,y+size/2,index[i],9.1,tones[i],TRUE)
    for(j in 1:5) {
      z <- region$maps[[i]][[j]]
      img <- matrix(index_pal[1L+round(z*255)],nrow=nrow(z))
      img[!is.finite(z)] <- missing_colour
      grid.raster(as.raster(img),mm(X[j]+size/2),Y(y+size/2),mm(size),mm(size),
                  interpolate=names(dev.cur())=="agg_png")
    }
  }
  at <- 42+seq(0,78,length.out=5)
  grid.raster(as.raster(matrix(index_pal,1)),mm(81),Y(108.1),
              mm(78),mm(2.6),interpolate=TRUE)
  line(at,109.4,at,110.3,secondary,.58)
  label(at,112.8,c("0","0.25","0.5","0.75","1"),7.25,secondary)
  rect(132,107.5,4.4,3.6,missing_colour)
  label(138.3,109.3,"No data",7.9,secondary,FALSE,"left")
}
histograms <- function() {
  label(1,120.4,"b",11.8,ink,TRUE,"left")
  label(6.3,120.4,"Global",8.5,ink,TRUE,"left")
  label(X+size/2,120.4,paste(km,"km"),8.6,ink,TRUE)
  tops <- c(50,30,40)
  for(i in 1:3) {
    h <- 11.35; bottom <- 136.5+(i-1)*15.0
    label(1,bottom-h/2,index[i],8.25,tones[i],TRUE,"left")
    label(left-1.6,bottom-h,paste0(tops[i],"%"),7.05,secondary,FALSE,"right")
    label(left-1.6,bottom,"0",7.05,secondary,FALSE,"right")
    for(j in 1:5) {
      x <- X[j]+.85; w <- size-1.7
      d <- dist[dist$index==index[i] & dist$km==km[j],]
      # Combine adjacent 0.025 intervals into 20 bars at print size.
      heights <- h*colSums(matrix(d$percent,2))/tops[i]
      stopifnot(max(heights)<=h)
      line(x,bottom-h,x+w,bottom-h,"#DBE5E7",.56)
      line(x,bottom,x+w,bottom,"#90A8AD",.58)
      rect(x+w*(0:19)/20,bottom-heights,.91*w/20,heights,tones[i])
      if(i==3) {
        at <- x+w*c(0,.5,1)
        line(at,bottom,at,bottom+.82,secondary,.56)
        label(at+c(.36,0,-.36),bottom+3.25,c("0","0.5","1"),7.1,secondary)
      }
    }
  }
}
# Draw true cell extents with horizontal runs for editable, compact vectors.
thumbnail <- function(z,x,y,size,colour) {
  nr <- nrow(z); nc <- ncol(z)
  rect(x,y,size,size,"#EDF2F1")
  for(i in seq_len(nr)) {
    r <- rle(z[i,])
    b <- cumsum(r$lengths)
    a <- (b-r$lengths)[r$values]
    if(length(a)>0) rect(x+size*a/nc,y+size*(i-1)/nr,size*r$lengths[r$values]/nc,
                          size/nr,colour,colour,.08)
  }
  rect(x,y,size,size,NA,"#9FB3B2",.48)
}
yes <- function(x,y) {
  line(x-1.18,y,x-.34,y+.9,ink,1.45,cap="round")
  line(x-.34,y+.9,x+1.38,y-1.1,ink,1.45,cap="round")
}
no <- function(x,y) line(x-1.05,y,x+1.05,y,"#72898E",1.15)
examples <- function(t) {
  label(1,t+4,"c",11.8,ink,TRUE,"left")
  label(18,t+4,"Patch pattern",8.1,ink,TRUE,"left")
  label(c(48,59),t+4,c("ENN","AFI"),8.1,ink,TRUE)
  line(1,t+7.6,64,t+7.6,rule,.7)
  y <- t+c(14.3,26.5,38.7)
  for(i in 1:3) {
    thumbnail(masks[[i]],3,y[i]-5.25,10.5,"#10644E")
    label(18,y[i],c("Multiple\npatches","Full cover","One patch,\npartial cover")[i],8,ink,FALSE,"left")
  }
  yes(c(48,59),y[1])
  label(c(48,59),y[2],"0",8.6,ink,TRUE)
  label(48,y[3],"0",8.6,ink,TRUE)
  stopifnot(sum(masks[[3]])>1)
  yes(59,y[3])
}
coverage <- function(t) {
  label(69,t+4,"d",11.8,ink,TRUE,"left")
  vals <- as.matrix(avail[c("ENN_pooled","ENN_complete","AFI_pooled","AFI_complete")])
  stopifnot(min(vals)>=50,max(vals)<=100)
  xx <- c(97,119,145,167)
  label(c(108,156),t+3.5,c("Measured ENN (%)","Valid AFI (%)"),8.7,ink,TRUE)
  line(c(86,134),t+6.8,c(130,178),t+6.8,rule,.8)
  label(xx,t+10.1,rep(c("Pooled","All five dates"),2),7.7,secondary)
  yy <- t+15.9+(0:4)*6.24
  label(84,yy,paste(km,"km"),8.1,ink,TRUE,"right")
  ramp <- colorRampPalette(c("#F1F6F5","#A8D5D0","#399592","#045C62"),space="Lab")(501)
  for(j in 1:4) {
    p <- vals[,j]
    bg <- ramp[1L+round(10*(p-50))]
    rect(xx[j]-10.8,yy-2.92,21.6,5.84,bg)
    label(xx[j],yy,sprintf("%.2f",p),8.1,ifelse(p>84,"white",ink),TRUE)
  }
}
render <- function() {
  on.exit(dev.off())
  grid.newpage()
  maps()
  line(1,116,179,116,"#9FBABC",.68)
  histograms()
  line(1,173.6,179,173.6,"#9FBABC",.68)
  examples(174.1)
  line(66.4,175.5,66.4,217.5,rule,.7)
  coverage(174.1)
}
stem <- file.path(Sys.getenv("FIGURE_OUT","figures"),"Fig_03_multiscale_science")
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
