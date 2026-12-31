# From this folder: Rscript --vanilla Figure_4.R
library(grid)
source_data <- readRDS("inputs/agreement.rds")
idx <- c("CFI","SFI","AFI")
when <- c("2000","2020","change")
panels <- source_data$panels
stats <- source_data$stats
ang <- source_data$angular
# Use the release definitions: relative core area and mean patch area in km2.
stats <- stats[!stats$metric %in% c("tca","CFI","mpa_rel","SFI_rel","enn_all"),]
stats$metric[stats$metric=="tca_rel"] <- "tca"
stats$metric[stats$metric=="CFI_rel"] <- "CFI"
stopifnot(identical(idx,names(panels)),source_data$cohort==3151128L,
          identical(ang$n[match(when,ang$period)],
                    stats$n[stats$metric=="enn"][match(when,stats$period[stats$metric=="enn"])]))
for(key in idx) {
  stopifnot(identical(names(panels[[key]]),when))
  for(period in when) {
    p <- panels[[key]][[period]]
    s <- stats[stats$metric==key & stats$period==period,]
    stopifnot(nrow(s)==1,p$n==s$n,sum(p$z)==p$n,
              all(dim(p$z)==84*diff(p$limits)),max(p$z)<=1e6,min(p$z)>=0,
              sum(p$means$n)==p$n,abs(p$r-s$pearson)<1e-10,
              abs(p$difference-s$bias)<1e-10,
              abs(weighted.mean(p$means$ymean-p$means$xmean,p$means$n)-p$difference)<1e-10)
  }
}
# The three disjoint classes exclude the additional "equal" and "(0,1]"
# diagnostics. Changing the group order would alter the interpretation.
bins <- c("[0,1]","(1,5]",">5")
g <- as.data.frame(readRDS("inputs/GLAD_agreement.rds"))
g <- g[g$variable %in% idx & g$period %in% when & g$gap_pp %in% bins,]
stopifnot(nrow(g)==27L, !anyDuplicated(g[c("period","variable","gap_pp")]),
          all(g$n_without_gap==0),all(is.finite(g$r)),all(g$r>=0 & g$r<=1))
g <- g[order(match(g$period,when), match(g$gap_pp,bins), match(g$variable,idx)),]
for (key in idx) for(period in when) {
  z <- g[g$variable==key & g$period==period,]
  p <- panels[[key]][[period]]
  stopifnot(identical(z$gap_pp,bins),sum(z$n)==p$n,
            abs(weighted.mean(z$mean_delta,z$n)-p$difference)<1e-9)
}
W <- 180
H <- 255
ink <- "#132F38"
secondary <- "#38545F"
rule <- "#C8D6D7"
source("science_palette.R", local=TRUE)
tones <- index_colours[idx]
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

density_plot <- function(d,x,y,w,show_x) {
  # Input array rows are reference bins. The displayed image has its
  # top row at the high end of the release axis.
  ids <- 1L+floor(255*log10(pmax(1,d$z))/6)
  img <- matrix(pal[ids],nrow=nrow(d$z))
  img[d$z==0] <- "white"
  img <- t(img)[ncol(img):1L,,drop=FALSE]
  raster_at(img,x,y,w,w)
  if(d$limits[1]<0) {
    line(x,y+w/2,x+w,y+w/2,"#88A2A8",.53)
    line(x+w/2,y,x+w/2,y+w,"#88A2A8",.53)
  }
  rect(x,y,w,w,NA,secondary,.65)
  line(x,y+w,x+w,y,"#B5401D",1.05,"43")
  b <- d$means[d$means$n>=100,]
  pos <- function(v) w*(v-d$limits[1])/diff(d$limits)
  dot(x+pos(b$xmean),y+w-pos(b$ymean),.455)
  t <- c(0,.5,1)
  val <- minus(as.character(d$limits[1]+t*diff(d$limits)))
  line(x+t*w,y+w,x+t*w,y+w+.86,secondary,.6)
  if(show_x) label(x+t*w,y+w+3.22,val,7.4,secondary)
  line(x-.86,y+(1-t)*w,x,y+(1-t)*w,secondary,.6)
  label(x-1.72,y+(1-t)*w,val,7.4,secondary,FALSE,"right")
  label(x+w/2,y-3.35,sprintf("r = %.3f",d$r),8.5,ink,TRUE)
}
comparisons <- function() {
  xs <- c(23,79.5,136)
  w <- 39
  label(xs+w/2,3.7,c("2000","2020","Change (2020 \u2212 2000)"),9.4,ink,TRUE)
  for(i in 1:3) {
    y <- 13+48*(i-1)
    label(1,y-3.65,letters[i],11.8,ink,TRUE,"left")
    label(6.5,y-3.55,idx[i],9.8,tones[i],TRUE,"left")
    if(i==2) label(6.2,y+w/2,"This release",9.1,ink,angle=90)
    for(j in 1:3) density_plot(panels[[i]][[j]],xs[j],y,w,i==3)
  }
  label(xs[2]+w/2,155.1,"Zou et al. (2025)",8.9)
}
density_key <- function(y) {
  label(1.1,y,"Cells per bin",7.9,ink,TRUE,"left")
  raster_at(matrix(pal,1),23,y-1.75,81,3.5)
  at <- 23+81*(0:6)/6
  line(at,y+1.75,at,y+2.5,secondary,.6)
  label(at,y+4.8,c("1","10","100","1k","10k","100k","1M"),7.2,secondary)
  line(118,y+.35,128,y+.35,"#B5401D",1.1,"43")
  label(130.2,y+.35,"1:1",8,ink,FALSE,"left")
  dot(149,y+.35,.77)
  label(151.7,y+.35,"Bin mean",8,ink,FALSE,"left")
}

# Use separate shapes and horizontal offsets within each category, so
# near-identical r values remain visible without moving them vertically.
marker <- function(x,y,i) {
  grid.points(mm(x),Y(y),pch=c(21,22,23)[i],size=mm(c(3.45,3.12,3.75)[i]),
    gp=gpar(fill=tones[i],col="white",lwd=.8))
}
cover_panel <- function(y) {
  label(1,y,"d",11.8,ink,TRUE,"left")
  label(6.3,y,"V1\u2013V2 cover gap (percentage points)",8.75,ink,TRUE,"left")
  for(i in 1:3) {
    x <- 111+25*(i-1)
    line(x-3.5,y,x+3.5,y,tones[i],1.35)
    marker(x,y,i)
    label(x+5,y,idx[i],8.3,tones[i],TRUE,"left")
  }
  centres <- c(42.5,99,155.5)
  top <- y+11.5
  bottom <- top+25.5
  low <- min(.5,floor(min(g$r)*10)/10)
  y_at <- function(r) bottom-(r-low)*(bottom-top)/(1-low)
  ticks <- seq(low,1,.1)
  label(5,(top+bottom)/2,"Pearson r",8.7,ink,TRUE,angle=90)
  label(15.9,y_at(ticks),sprintf("%.1f",ticks),7.5,secondary,FALSE,"right")
  for(j in 1:3) {
    cx <- centres[j]
    label(cx,y+6.3,c("2000","2020","Change")[j],8.9,ink,TRUE)
    line(cx-22,y_at(ticks),cx+22,y_at(ticks),"#D8E3E5",.67)
    line(cx-22,bottom,cx+22,bottom,"#82989F",.8)
    xx <- cx+c(-17,0,17)
    label(xx,bottom+3.7,c("\u22641",">1 to 5",">5"),7.7,ink)
    pts <- lapply(seq_along(idx),function(i) {
      a <- g[g$variable==idx[i] & g$period==when[j],]
      list(x=xx+c(0,2.65,-2.65)[i], y=y_at(a$r))
    })
    for(i in 1:3) {
      grid.lines(mm(pts[[i]]$x),Y(pts[[i]]$y),
        gp=gpar(col=tones[i],lwd=1.48,linejoin="round"))
    }
    for(i in 1:3) marker(pts[[i]]$x,pts[[i]]$y,i)
  }
}

rank_summary <- function(y) {
  # Use a common fill scale within the rank matrix, including both ENN versions.
  keys <- c("cover","tca","lpi","ldi","CFI","np","ed","mpa","SFI","ai","enn_deg","enn","pladj","AFI")
  labs <- c("Cover","TCA","LPI","LDI","CFI","NP","ED","MPA","SFI","AI","ENN\n(\u00b0)","ENN\n(m)","PLADJ","AFI")
  groups <- list(1,2:5,6:9,10:14)
  headings <- c("Forest","Connectivity","Structure","Aggregation")
  colours <- c(secondary,tones)
  tab <- vapply(keys,function(key) {
    d <- if(key=="enn_deg") ang else stats[stats$metric==key,]
    stopifnot(nrow(d)==3,all(when %in% d$period))
    d$spearman[match(when,d$period)]
  },numeric(3))
  stopifnot(min(tab)>=.60,max(tab)<=1)
  ramp <- colorRampPalette(c("#F5F8F8","#C5E4DE","#80C1BC","#2D8585","#03545E"),
                           space="Lab")(401)
  xx <- 21.2+11.4*(0:13)+rep(c(0,1.4,2.8,4.2),lengths(groups))
  yy <- y+19.6+6.25*(0:2)
  label(1,y+3.5,"e",11.8,ink,TRUE,"left")
  label(6.3,y+3.5,"Spearman \u03c1",8.35,ink,TRUE,"left")
  label(1,y+12.0,"Period",7.35,secondary,TRUE,"left")
  line(1,y+6.7,xx[1]+5.52,y+6.7,secondary,.86)
  label(1,yy,c("2000","2020","Change"),7.65,ink,TRUE,"left")
  for(i in 1:4) {
    x <- xx[groups[[i]]]
    if(i>1) label(mean(x),y+3.5,headings[i],8.35,colours[i],TRUE)
    if(i>1) line(min(x)-5.52,y+6.7,max(x)+5.52,y+6.7,colours[i],1)
    label(x,y+12.0,labs[groups[[i]]],7.7,colours[i],TRUE)
  }
  for(i in seq_along(keys)) {
    v <- tab[,i]
    fills <- ramp[1L+round(1000*(v-.6))]
    rect(xx[i]-5.52,yy-2.95,11.04,5.9,fills)
    label(xx[i],yy,sprintf("%.3f",v),7.65,ifelse(v>.89,"white","#07191D"),TRUE)
  }
}
render <- function() {
  on.exit(dev.off())
  grid.newpage()
  comparisons()
  density_key(161.3)
  line(1,169,179,169,"#9EB7BC",.75)
  cover_panel(174.1)
  rank_summary(217.5)
}

stem <- file.path(Sys.getenv("FIGURE_OUT","figures"),"Fig_04_agreement_science")
dir.create(dirname(stem),showWarnings=FALSE,recursive=TRUE)
source_table <- data.frame(period=g$period,index=g$variable,
  absolute_cover_gap_pp=g$gap_pp, paired_windows=g$n, pearson_r=g$r,
  mean_difference=g$mean_delta,mean_absolute_difference=g$mae)
write.csv(rbind(stats[,c("metric","period","n","pearson","spearman")],data.frame(metric=ang$metric,period=ang$period,n=ang$n,pearson=if("pearson"%in%names(ang)) ang$pearson else NA_real_,spearman=ang$spearman)),file.path(dirname(stem),"Fig_04_correlations.csv"),row.names=FALSE)
write.csv(source_table,file.path(dirname(stem),"Fig_04d_source.csv"),row.names=FALSE)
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
