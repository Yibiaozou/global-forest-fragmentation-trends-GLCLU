# Figure 1. Run from the folder containing this script:
#   Rscript --vanilla Figure_1.R
# The figure and all numerical checks use one saved 2020 window.
library(grid)
ex <- readRDS("inputs/window.rds")
s <- ex$s
m <- ex$limits
m$raw <- as.numeric(s[1,m$metric])
m$physical <- m$raw
pos <- match(names(ex$area),m$metric)
m$raw[pos] <- m$raw[pos]/ex$area
m$score <- pmax(0, pmin(1, (m$raw-m$scale_min)/(m$scale_max-m$scale_min)))
m$score[m$direction==0] <- 1-m$score[m$direction==0]
groups <- c("CFI","SFI","AFI")
results <- as.numeric(tapply(m$score,m$index_group,mean)[groups])
id <- ex$id
z <- !is.na(id)
# Core membership is evaluated on the full window before zooming in.
p <- rbind(FALSE,cbind(FALSE,z,FALSE),FALSE)
core <- z & p[1:33,2:34] & p[3:35,2:34] & p[2:34,1:33] & p[2:34,3:35]
stopifnot(identical(m$metric,c("TCA","LPI","LDI","NP","ED","MPA","AI","ENN","PLADJ")),
          all(m$index_group==rep(groups,each=3)), all(m$scale_max>m$scale_min),
          identical(unname(z),unname(ex$mask[(ex$yb[4]+1):ex$yb[5],(ex$xb[10]+1):ex$xb[11]])),
          identical(as.numeric(table(id)),ex$n),
          sum(z)==sum(ex$n), length(ex$n)==s$NP, abs(mean(z)-s$ForestCover)<1e-9,
          abs(100*max(ex$n)/length(z)-s$LPI)<1e-8,
          abs(1-sum((ex$n/length(z))^2)-s$LDI)<1e-9,
          abs(mean(ex$links$metres)-s$ENN)<1e-7,
          max(abs(results-as.numeric(s[1,groups])))<1e-10,
          max(abs(ex$score-m$score[1:3]))<1e-10,
          abs(ex$map[4,10]-results[1])<1e-10)

# Coordinates are millimetres from the top left of a two-column figure.
W <- 180
H <- 169
ink <- "#132F38"
secondary <- "#38545F"
rule <- "#C8D6D7"
source("science_palette.R", local=TRUE)
tones <- index_colours[groups]
stopifnot(!anyNA(tones))
patch_col <- c("#087768","#CA603A","#4768A5","#D79A25","#9B467E")
land <- "#E9EFEB"
mask_col <- "#126555"
highlight <- "#CE391D"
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
panel <- function(y,letter) label(1.2,y,letter,12,ink,TRUE,"left")
# Consecutive cells of the same colour share a single rectangle. This
# preserves the original cell boundaries even when magnifying the PDF.
cells <- function(mat,x,y,w,h=w) {
  cw <- w/ncol(mat)
  ch <- h/nrow(mat)
  for (i in seq_len(nrow(mat))) {
    runs <- rle(mat[i,])
    starts <- cumsum(runs$lengths)-runs$lengths
    rect(x+starts*cw,y+(i-1)*ch,runs$lengths*cw,ch,runs$values,
         runs$values,.14)
  }
}
cell_grid <- function(x,y,w,n,col="#FFFFFF80",width=.4) {
  at <- w*seq_len(n-1)/n
  line(x+at,y,x+at,y+w,col,width)
  line(x,y+at,x+w,y+at,col,width)
}
# The same 10 x 10 native-cell detail is shown in all three metric columns.
rows <- 5:14
cols <- 23:32
local_id <- id[rows,cols]
link <- subset(ex$links,r1 %in% rows & r2 %in% rows & c1 %in% cols & c2 %in% cols)
stopifnot(nrow(link)==1, core[rows[2],cols[9]], !core[rows[8],cols[9]],
          !is.na(local_id[8,9]), is.na(local_id[4,9]), !is.na(local_id[3,9]),
          local_id[8,8]==local_id[8,9], ex$n[local_id[7,8]]==7)
panel_a <- function() {
  panel(4.6,"a")
  x <- 1.5; y <- 9; w <- 63; h <- 42; u <- 75
  label(x+w/2,4.6,"30 m forest mask",9.3,ink,TRUE)
  label(u+h/2,4.6,"1 km window",9.3,ink,TRUE)
  mat <- ifelse(ex$mask,mask_col,land)
  # This is the only large raster. Nearest-cell rendering keeps it crisp.
  if(names(dev.cur())=="cairo_pdf") {
    mat <- mat[rep(seq_len(nrow(mat)),each=3),rep(seq_len(ncol(mat)),each=3)]
  }
  grid.raster(as.raster(mat),mm(x+w/2),Y(y+h/2),mm(w),mm(h),interpolate=FALSE)
  xa <- x+w*ex$xb/max(ex$xb)
  ya <- y+h*ex$yb/max(ex$yb)
  line(xa,y,xa,y+h,"#FFFFFFB5",.56)
  line(x,ya,x+w,ya,"#FFFFFFB5",.56)
  rect(x,y,w,h,NA,"#A0B2A8")
  for(i in 0:1) {
    line(xa[11],ya[4+i],u,y+h*i,"white",1.65)
    line(xa[11],ya[4+i],u,y+h*i,highlight,.68)
  }
  for(i in 1:2) rect(xa[10],ya[4],diff(xa[10:11]),diff(ya[4:5]),NA,
                       c("white",highlight)[i],c(3.3,1.78)[i])
  fill <- matrix(patch_col[match(id,order(ex$n,decreasing=TRUE))],nrow(id))
  fill[!z] <- land
  cells(fill,u,y,h)
  cell_grid(u,y,h,33,"#FFFFFF43",.32)
  rect(u,y,h,h,NA,highlight,.76)
  step <- h/ncol(id)
  for(i in 1:2) rect(u+(min(cols)-1)*step,y+(min(rows)-1)*step,
                     length(cols)*step,length(rows)*step,NA,c("white",ink)[i],
                     c(1.9,1.07)[i],c("solid","43")[i])
  n <- sort(ex$n,decreasing=TRUE)
  label(151.5,4.6,"Patch size (cells)",9.3,ink,TRUE)
  yy <- seq(y+3.7,y+h-3.7,length.out=5)
  xx <- 124.5
  rect(xx,yy-2.2,42*n/max(n),4.4,patch_col)
  label(xx+42*n/max(n)+1.9,yy,n,8.9,ink,TRUE,"left")
}

detail <- function(x,y,w,i) {
  col <- tones[i]
  zone <- z[rows,cols]
  n <- length(rows)
  step <- w/n
  fills <- ifelse(zone,"#A3BEB4","#F1F4F1")
  if(i==1) fills[core[rows,cols]] <- col
  cells(fills,x,y,w)
  cell_grid(x,y,w,n,"#FFFFFFCA",.49)
  if(i==2) {
    # Trace only interfaces between forest and other cells, not the frame.
    ew <- which(zone[,-1]!=zone[,-n],arr.ind=TRUE)
    ns <- which(zone[-1,]!=zone[-n,],arr.ind=TRUE)
    a <- x+step*ew[,2]; b <- y+step*(ew[,1]-1)
    line(a,b,a,b+step,col,1.73,cap="square")
    a <- x+step*(ns[,2]-1); b <- y+step*ns[,1]
    line(a,b,a+step,b,col,1.73,cap="square")
  }
  if(i==3) {
    # Centre to centre: one of the five terms in mean nearest distance.
    a <- x+step*(match(c(link$c1,link$c2),cols)-.5)
    b <- y+step*(match(c(link$r1,link$r2),rows)-.5)
    line(a[1],b[1],a[2],b[2],"white",3.2)
    line(a[1],b[1],a[2],b[2],col,1.7)
    dot(a,b,.89,col,"white",.64)
  }
  rect(x,y,w,w,NA,"#B4C6C1")
}
slope <- function(x,y,direct,col) {
  sgn <- if(direct) 1 else -1
  grid.segments(mm(x-2.05),Y(y+1.13*sgn),mm(x+2.05),Y(y-1.13*sgn),
                arrow=arrow(type="closed",length=mm(1.17),angle=24),
                gp=gpar(col=col,fill=col,lwd=1.05,lineend="round"))
}
diagram <- function(x,y,w,i) {
  detail(x,y,w,i)
  unit <- w/10
  # Leader lines point to specific cells, interfaces and patch minima.
  note <- function(cx,cy,level,title,marker=TRUE) {
    a <- x+cx*unit; b <- y+cy*unit
    end <- x+31.5
    for(k in 1:2) {
      grid.lines(mm(c(a,x+w+2.4,end)),Y(c(b,y+level,y+level)),
                 gp=gpar(col=c("white",ink)[k],lwd=c(1.6,.67)[k],linejoin="round"))
    }
    if(marker) dot(a,b,.62,ink,"white",.46)
    label(end+1.25,y+level,title,7.9,ink,FALSE,"left")
  }
  if(i==1) {
    note(8.5,1.5,5.2,"Core cell")
    note(8.5,7.5,19.8,"Edge cell")
  } else if(i==2) {
    note(8.5,3,5.2,"Forest edge")
    note(7.5,6.5,19.8,"7-cell patch")
  } else {
    note(5.5,5,4.8,sprintf("%.1f m",link$metres),FALSE)
    line(x+8*unit,y+7*unit,x+8*unit,y+8*unit,tones[3],2.28)
    note(8,7.5,19.8,"Shared side",FALSE)
  }
}
panel_b <- function() {
  panel(60.6,"b")
  line(c(60,120),58.6,c(60,120),123.3,rule,.6)
  for(i in 1:3) {
    x <- 3.5+60*(i-1)
    tone <- tones[i]
    label(x+26.5,60.6,c("Connectivity","Structure","Aggregation")[i],9.95,tone,TRUE)
    diagram(x+1.2,65.1,25,i)
    idx <- which(m$index_group==groups[i])
    yy <- c(96.5,103,109.5)
    key <- m$metric[idx]
    label(x+.5,yy,key,8.4,tone,TRUE,"left")
    for(j in 1:3) slope(x+14.5,yy[j],m$direction[idx[j]],tone)
    # All nine bars use the same full width for a score of one.
    rect(x+19.4,yy-1.28,22,2.56,"#E5ECEC")
    rect(x+19.4,yy-1.28,22*m$score[idx],2.56,tone)
    label(x+52.5,yy,sprintf("%.3f",m$score[idx]),8.35,ink,FALSE,"right")
    grid.lines(mm(x+c(.5,.5,24.9,26.5,28.1,52.5,52.5)),
               Y(c(113,114.3,114.3,116.4,114.3,114.3,113)),
               gp=gpar(col=tone,lwd=.94,linejoin="round"))
    label(x+26.5,121.4,sprintf("%s = %.3f",groups[i],results[i]),11.1,tone,TRUE)
  }
}

panel_c <- function() {
  panel(132.2,"c")
  # Plot the linear portion between the fitted limits. Values outside
  # the interval are clipped, not discarded.
  tone <- tones[1]
  y <- 136.7; w <- 29.9; h <- 23.4
  label(2.6,y+h/2,"Score",8,secondary,angle=90)
  for(i in 1:3) {
    x <- 10.7+42.2*(i-1)
    label(x+w/2,132.2,c("TCA","LPI (%)","LDI")[i],8.6,ink,TRUE)
    direct <- m$direction[i]==1
    dx <- (m$raw[i]-m$scale_min[i])/(m$scale_max[i]-m$scale_min[i])
    xx <- x+w*dx; yy <- y+h*(1-m$score[i])
    line(x,y,x+w,y,"#DBE6E3",.62)
    line(x+w,y,x+w,y+h,"#DBE6E3",.62)
    line(x,y,x,y+h,secondary,.69)
    line(x,y+h,x+w,y+h,secondary,.69)
    line(x,y+h*direct,x+w,y+h*(!direct),tone,1.38)
    label(x-1.45,c(y,y+h),c("1","0"),7.3,secondary,FALSE,"right")
    limits <- round(c(m$scale_min[i],m$scale_max[i]),3)
    label(c(x,x+w),y+h+3.32,as.character(limits),7.45,secondary)
    label(xx-c(0,0,1.15)[i],y+h+3.32,sprintf("%.3f",m$raw[i]),7.35,tone,TRUE)
    line(x,yy,xx,yy,secondary,.76,"32")
    line(xx,yy,xx,y+h,secondary,.76,"32")
    dot(xx,yy,1.29,tone,"white",.82)
    if(direct) label(xx-2,yy-1.85,sprintf("%.3f",m$score[i]),8,tone,TRUE,"right")
    else label(xx+2.2,yy-1.75,sprintf("%.3f",m$score[i]),8,tone,TRUE,"left")
  }
  # This is the released CFI raster for exactly the 12 x 8 footprint in a.
  grid.segments(mm(127.5),Y(y+h/2),mm(137.25),Y(y+h/2),
    arrow=arrow(type="closed",length=mm(1.6)),gp=gpar(col=ink,fill=ink,lwd=.95))
  x <- 140.1; w <- h*1.5
  label(x+w/2,132.2,"CFI (1 km)",9,tone,TRUE)
  ramp <- colorRampPalette(c("#FFF1CF","#F6BD64","#E57E44","#BD404F","#772A60","#321942"),space="Lab")(256)
  with_na <- matrix(ramp[1+round(ex$map*255)],nrow=8)
  with_na[is.na(ex$map)] <- "#D7DFE1"
  cells(with_na,x,y,w,h)
  cell <- w/12
  for(k in 1:2) rect(x+9*cell,y+3*cell,cell,cell,NA,c("white",ink)[k],c(2.1,.9)[k])
  label(x-1,y+h+3.45,"0",7.4,secondary,FALSE,"right")
  label(x+w+1,y+h+3.45,"1",7.4,secondary,FALSE,"left")
  grid.raster(as.raster(matrix(ramp,1)),mm(x+w/2),Y(y+h+3.45),mm(w),mm(2.2),interpolate=FALSE)
}
render <- function() {
  on.exit(dev.off())
  grid.newpage()
  panel_a()
  line(1.5,55.5,178.5,55.5,"#9DB5B7",.77)
  panel_b()
  line(1.5,127.2,178.5,127.2,"#9DB5B7",.77)
  panel_c()
}
stem <- file.path(Sys.getenv("FIGURE_OUT","figures"),"Fig_01_workflow_science")
dir.create(dirname(stem),showWarnings=FALSE,recursive=TRUE)
cairo_pdf(paste0(stem,".pdf"),width=W/25.4,height=H/25.4,family="Arial",fallback_resolution=600)
render()
ragg::agg_png(paste0(stem,".png"),W,H,units="mm",res=200,background="white")
render()
if(!"--proof" %in% commandArgs(TRUE)) {
  ragg::agg_tiff(paste0(stem,".tif"),W,H,units="mm",res=600,background="white",compression="lzw")
  render()
  if(requireNamespace("svglite",quietly=TRUE)) {
    svglite::svglite(paste0(stem,".svg"),width=W/25.4,height=H/25.4)
    render()
  }
}
# Keep the unrounded values with the figure for later caption edits.
values <- data.frame(index=m$index_group, metric=m$metric,
                     unit=c("km2","%","fraction","count","m/ha","km2","%","m","%"),
                     raw=m$physical, scoring_input=m$raw, lower=m$scale_min, upper=m$scale_max,
                     scaling=ifelse(m$direction==1,"direct","reversed"),
                     score=m$score, mean_score=results[match(m$index_group,groups)])
write.csv(values,file.path(dirname(stem),"component_scores.csv"),row.names=FALSE)
print(data.frame(index=groups,value=results))
