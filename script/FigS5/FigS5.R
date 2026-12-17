# Preview typography at the original canvas size, in PostScript points.
figure_text <- function(x,y,labels,adj,cex,family,font,col,srt=0,...) {
  lab <- as.character(labels)
  old_pt <- round(18*cex,2)
  sz <- if (font==2 && old_pt>=23) 32 else if(old_pt>=18) 22 else if(old_pt>=17) 20 else if(old_pt>=16) 18 else old_pt+2
  if (any(lab %in% c("Shannon index","Simpson index","Distance rank / total sample pairs","False positive rate","True positive rate","Genomes (count)","Genome size (kb)","Reference sequences","Carrier coordinate (kb)","Detection (%)","Number of vOTUs","Detection frequency (%)","Relative abundance (%)","Assembly length (kb)","Sequencing runs","Cumulative vOTUs","Observed vOTUs per run","Relative abundance","Absolute latitude (°)","Carrier vOTUs per run","Difference (percentage points)"))) sz <- 24
  if (srt==90 && length(lab)==1 && old_pt==18) sz <- 24
  # Rules for the most crowded labels in this figure
  if(x[1]==205 && y[1]==34) sz<-21
  if(y[1]>60 && x[1]>400 && adj[1]==1) sz<-min(21,18*214/max(strwidth(lab)))
  if (y[1]==34 && lab[1]=="Predicted host phylum") sz<-19
  graphics::text(x,y,labels=lab,adj=adj,cex=sz/18,family=family,font=font,col=col,srt=srt,...)
}
# Figure S5. Run Rscript --vanilla FigS5.R. Only base R, Cairo and installed Arial are needed.
args <- commandArgs(FALSE)
script <- sub("^--file=","",grep("^--file=",args,value=TRUE))
root <- if(length(script))dirname(script[1]) else "."
readtab <- function(name)read.delim(file.path(root,"data",paste0(name,".tsv")),fileEncoding="UTF-8-BOM",
                                     stringsAsFactors=FALSE,check.names=FALSE)
a <- readtab("Panel_A_pie")
b <- readtab("Panel_B_family_wide")
cdata <- readtab("Panel_C_host_phylum_wide")
types <- c("Shared","Urban only","INPHARED only")
# The three panels use the final manuscript palette, overriding the historical color column.
pal <- c(Shared="#D4A24C","Urban only"="#3B7EA8","INPHARED only"="#7466A3")
cols <- c("shared_length","urban_only_length","reference_only_length")
total <- sum(a$branch_length)
stopifnot(identical(a$branch_type,types),nrow(b)==12,nrow(cdata)==13,abs(total-19449.809643733)<1e-6)
for(d in list(b,cdata)){
 stopifnot(sum(d$n_urban)==7774,sum(d$n_reference)==9773,sum(d$n_tips)==17547,
           max(abs(colSums(d[,cols])-a$branch_length))<1e-6,
           max(abs(rowSums(d[,cols])-d$total_length))<1e-6,
           max(abs(d$total_length/total-d$total_fraction))<1e-9,
           identical(d$row_order,seq_len(nrow(d))))
}
W <- 2040;H <- 578
ink <- "#1E323E";rule <- "#D0DBE1";grey <- "#A6B6C1"
txt <- function(x,y,s,align=.5,col=ink,bold=FALSE)
 figure_text(x,y,labels=s,adj=c(align,.5),cex=if(bold)24/18 else 1,family="Arial",font=if(bold)2 else 1,col=col)
tag <- function(x,k)txt(x,34,k,0,"#121820",TRUE)
tile <- function(x,y,u,v,col)rect(x,y,u,v,col=col,border=NA)
seg <- function(x,y,u,v,col=rule,lw=1.1)segments(x,y,u,v,col=col,lend="butt",lwd=lw*4/3)
panel_a <- function(){
 tag(22,"a");txt(205,34,"TerL phylogenetic diversity")
 cx <- 205;cy <- 233;r <- 153
 frac <- a$branch_length/total
 bounds <- -pi/2+2*pi*c(0,cumsum(frac))
 for(i in seq_along(types)){
   angle <- seq(bounds[i],bounds[i+1],length.out=max(12,ceiling(frac[i]*540)))
   polygon(c(cx,cx+r*cos(angle)),c(cy,cy+r*sin(angle)),col=pal[i],border="white",lwd=1.2,ljoin="round")
 }
 mid <- (head(bounds,-1)+tail(bounds,-1))/2
 rad <- c(.725,.565,.655)*r
 for(i in seq_along(types)) txt(cx+rad[i]*cos(mid[i]),cy+rad[i]*sin(mid[i]),
                              sprintf("%.1f%%",100*frac[i]),col=if(i==1) "#192E3A" else "white")
 for(i in 1:3){
  yy <- 435+(i-1)*43
  tile(75,yy-8.5,92,yy+8.5,pal[i]);txt(106,yy,c("Shared by both","Urban only","INPHARED only")[i],0)
 }
}
allocation <- function(d,left,k,label){
 tag(left,k)
 x <- left+252;rw <- 246; gx <- x+rw+30;gw <- 162;end <- gx+gw+81
 txt(x-17,34,label,1)
 seg(left+34,59,x,59)
 txt(x+rw/2,34,"Within-group PD*")
 seg(x,59,end,59)
 txt((gx+end)/2,34,"Share of total PD*")

 # Colored segments use the sum of the row, whereas gray bars use the whole TerL tree.
 y <- seq(92,540,length.out=nrow(d))
 vals <- as.matrix(d[,cols])/d$total_length
 for(i in seq_len(nrow(d))){
   yc <- y[i];dy <- 13.9
   txt(x-17,yc,d$category[i],1)
   q <- x+rw*c(0,cumsum(vals[i,]))
   for(j in which(vals[i,]>0))tile(q[j],yc-dy,q[j+1],yc+dy,pal[j])
   p <- d$total_length[i]/total
   # Use the same 0-70% gray-bar scale in b and c.
   stopifnot(p<=.70)
   tile(gx,yc-dy,gx+(p/.70)*gw,yc+dy,grey)
   txt(end,yc,sprintf("%.2f%%",100*p),1)
 }
}
draw <- function(){
 par(mar=rep(0,4),xpd=NA,family="Arial",ps=18,xaxs="i",yaxs="i")
 plot.new();plot.window(xlim=c(0,W),ylim=c(H,0))
 panel_a(); allocation(b,419,"b","Viral family");allocation(cdata,1228,"c","Predicted host phylum")
}
render <- function(jpg=FALSE){
 if(jpg)jpeg(file.path(root,"FigS5_300dpi.jpg"),width=W/72,height=H/72,units="in",res=300,
             quality=98,type="cairo",pointsize=18,bg="white")
 else cairo_pdf(file.path(root,"FigS5.pdf"),width=W/72,height=H/72,
                family="Arial",pointsize=18,bg="transparent")
 on.exit(invisible(dev.off()))
 draw()
}
render();render(TRUE)


