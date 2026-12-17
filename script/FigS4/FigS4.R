# Preview typography at the original canvas size, in PostScript points.
figure_text <- function(x,y,labels,adj,cex,family,font,col,srt=0,...) {
  lab <- as.character(labels)
  old_pt <- round(18*cex,2)
  sz <- if (font==2 && old_pt>=23) 32 else if(old_pt>=18) 22 else if(old_pt>=17) 20 else if(old_pt>=16) 18 else old_pt+2
  if (any(lab %in% c("Shannon index","Simpson index","Distance rank / total sample pairs","False positive rate","True positive rate","Genomes (count)","Genome size (kb)","Reference sequences","Carrier coordinate (kb)","Detection (%)","Number of vOTUs","Detection frequency (%)","Relative abundance (%)","Assembly length (kb)","Sequencing runs","Cumulative vOTUs","Observed vOTUs per run","Relative abundance","Absolute latitude (°)","Carrier vOTUs per run","Difference (percentage points)"))) sz <- 24
  if (srt==90 && length(lab)==1 && old_pt==18) sz <- 24
  # Rules for the most crowded labels in this figure
  if(y[1]==29 && font==1) sz<-24
  graphics::text(x,y,labels=lab,adj=adj,cex=sz/18,family=family,font=font,col=col,srt=srt,...)
}
# Figure S4. Run Rscript --vanilla FigS4.R. Requires installed Arial Regular and Bold.
args <- commandArgs(FALSE)
script <- sub("^--file=","",grep("^--file=",args,value=TRUE))
root <- if(length(script))dirname(script[1]) else "."
tbl <- function(panel)read.delim(file.path(root,"data",paste0("Fig_S4",panel,".tsv")),stringsAsFactors=FALSE)
a <- tbl("a"); b <- tbl("b")
pa <- c(Unknown="#CDD4DA",Bacteria="#3B7EA8",Archaea="#D4A24C")
pb <- c(Species="#3B7EA8",Genus="#42999A",Family="#7466A3",Others="#CDD4DA")
stopifnot(identical(a$category,names(pa)),identical(b$category,names(pb)),
          sum(a$count)==21546,sum(b$count)==8229,sum(a$count[-1])==sum(b$count))
a$label <- sprintf("%s (%.1f%%)",format(a$count,trim=TRUE,big.mark=",",scientific=FALSE),100*a$count/sum(a$count))
b$label <- sprintf("%.2f%%",100*b$count/sum(b$count))
stopifnot(a$label[3]=="101 (0.5%)")
W <- 1280; H <- 480
ink <- "#1F303C"
txt <- function(x,y,lab,bold=FALSE){
 figure_text(x,y,labels=lab,adj=c(0,.5),family="Arial",cex=if(bold)24/18 else 1,
      font=if(bold)2 else 1,col=if(bold)"#141A1F" else ink)
}
title_line <- function(x,id,title){
 txt(x,29,id,TRUE)
 txt(x+39,29,title)
}
# One vector sector per row. Use the midpoint of the small sector for its leader.
donut <- function(cx,cy,d,palette) {
 outer <- 150;inner <- 94
 bounds <- -pi/2+2*pi*c(0,cumsum(d$count)/sum(d$count))
 for(i in seq_len(nrow(d))){
  from <- bounds[i];to <- bounds[i+1]
  ang <- seq(from,to,length.out=max(5,1+ceiling((to-from)*75)))
  polygon(cx+c(outer*cos(ang),inner*cos(rev(ang))),cy+c(outer*sin(ang),inner*sin(rev(ang))),
          col=palette[i],border="white",lwd=.72,ljoin="round")
 }
 ang <- (head(bounds,-1)+tail(bounds,-1))/2
 data.frame(x=cx+outer*cos(ang),y=cy+outer*sin(ang))
}
legend_rows <- function(x,ys,d,palette){
 for(i in seq_along(ys)){
   y <- ys[i]
   rect(x,y-8,x+16,y+8,col=palette[i],border=NA)
   txt(x+28,y,d$category[i])
   txt(x+28,y+27,d$label[i])
 }
}
draw <- function(){
 par(mar=rep(0,4),xpd=NA,family="Arial",ps=18,xaxs="i",yaxs="i")
 plot.new();plot.window(xlim=c(0,W),ylim=c(H,0))
 title_line(22,"a","Host assignment")
 anchors <- donut(211,280,a,pa)
 legend_rows(410,c(188,267,346),a,pa)
 k <- match("Archaea",a$category)
 lines(c(anchors$x[k],anchors$x[k],257),c(anchors$y[k],82,82),col=pa[k],lwd=1.9,lend="butt",ljoin="mitre")
 txt(270,69,a$category[k]);txt(270,96,a$label[k])
 title_line(662,"b","Taxonomic resolution")
 donut(851,280,b,pb)
 legend_rows(1050,c(148.5,227.5,306.5,385.5),b,pb)
}
render <- function(jpg=FALSE){
 if(jpg)jpeg(file.path(root,"FigS4_300dpi.jpg"),width=W/72,height=H/72,units="in",res=300,quality=98,type="cairo",pointsize=18,bg="white")
 else cairo_pdf(file.path(root,"FigS4.pdf"),width=W/72,height=H/72,family="Arial",pointsize=18,bg="transparent")
 on.exit(invisible(dev.off()))
 draw()
}
render();render(TRUE)

