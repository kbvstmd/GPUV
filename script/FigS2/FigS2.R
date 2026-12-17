# Preview typography at the original canvas size, in PostScript points.
figure_text <- function(x,y,labels,adj,cex,family,font,col,srt=0,...) {
  lab <- as.character(labels)
  old_pt <- round(18*cex,2)
  sz <- if (font==2 && old_pt>=23) 32 else if(old_pt>=18) 22 else if(old_pt>=17) 20 else if(old_pt>=16) 18 else old_pt+2
  if (any(lab %in% c("Shannon index","Simpson index","Distance rank / total sample pairs","False positive rate","True positive rate","Genomes (count)","Genome size (kb)","Reference sequences","Carrier coordinate (kb)","Detection (%)","Number of vOTUs","Detection frequency (%)","Relative abundance (%)","Assembly length (kb)","Sequencing runs","Cumulative vOTUs","Observed vOTUs per run","Relative abundance","Absolute latitude (°)","Carrier vOTUs per run","Difference (percentage points)"))) sz <- 24
  if (srt==90 && length(lab)==1 && old_pt==18) sz <- 24
  # Rules for the most crowded labels in this figure
  if(srt!=0 && srt!=90) sz<-21
  graphics::text(x,y,labels=lab,adj=adj,cex=sz/18,family=family,font=font,col=col,srt=srt,...)
}
# Figure S2. Run Rscript --vanilla FigS2.R in the figure directory.
# Rendering uses base R and grDevices.
args <- commandArgs(FALSE)
script <- sub("^--file=", "", grep("^--file=", args, value=TRUE))
root <- if(length(script))dirname(script[1]) else "."
options(scipen=999)
getdata <- function(s)read.delim(file.path(root,"data",paste0(s,".tsv")),check.names=FALSE,quote="",comment.char="",stringsAsFactors=FALSE)
save_data <- function(d,n)write.table(d,file.path(root,"data",paste0(n,".tsv")),quote=FALSE,sep="\t",row.names=FALSE)
alpha <- getdata("a_Simpson")
b <- getdata("b_prevalence")
cc <- getdata("c_class_proportions")
hab <- c(Air="#E8B65B", Biofilm="#7385B3", Bioreactor="#B7AD54", Coast="#B39BC8",
              Freshwater="#42999A", Hospital="#AE587A", Indoor="#C87999", "Indoor air"="#6E9B67",
              Outdoor="#4BA8B0", Sludge="#7466A3", Soil="#A9BC82",
              Transportation="#D98266", WWTP="#3B7EA8")
env <- names(hab)
vc <- c(Caudoviricetes="#2B6777",Faserviricetes="#D4A24C",Megaviricetes="#4C9A8C",Malgrandaviricetes="#7A709F",
        Arfiviricetes="#A46B96",Maveriviricetes="#A65A57",Papovaviricetes="#C78355",Repensiviricetes="#678FAF",
        Herviviricetes="#C97778",Quintoviricetes="#B3A44B",Pokkesviricetes="#8DAFC4",Tectiliviricetes="#937769",
        Polintoviricetes="#8DB4A0",Laserviricetes="#6FA7AD")
freq <- as.matrix(b[,env]); val <- as.matrix(cc[,names(vc)])
stopifnot(nrow(alpha)==9520,nrow(b)==1734,nrow(cc)==9518, all(is.finite(alpha$Simpson)),
 all(alpha$Simpson>=0 & alpha$Simpson<=1), all(freq>=0 & freq<=1),max(abs(rowSums(val)-1))<1e-10,
 !anyDuplicated(b$vOTU),!anyDuplicated(alpha$Run),!anyDuplicated(cc$Run),
 identical(alpha$Environment[match(cc$Run,alpha$Run)],cc$Environment),identical(unique(cc$Environment),env),
 identical(unique(b$Environment),rev(env)))
group <- split(alpha$Simpson,alpha$Environment)
ord <- names(sort(sapply(group,median),decreasing=TRUE))
an <- summary(aov(Simpson~Environment,alpha))[[1]]
Fstat <- an[1,"F value"]
stopifnot(an[1,"Pr(>F)"]<0.001)
save_data(data.frame(F=Fstat,df1=an[1,1],df2=an[2,1],log10_p=pf(Fstat,an[1,1],an[2,1],log.p=TRUE,lower.tail=FALSE)/log(10)),"a_ANOVA")
st <- data.frame(Environment=ord,a_runs=lengths(group[ord]),a_median=sapply(group[ord],median),
 b_vOTUs=as.integer(table(factor(b$Environment,levels=ord))),c_runs=as.integer(table(factor(cc$Environment,levels=ord))))
save_data(st,"panel_counts")
save_data(alpha[!alpha$Run%in%cc$Run,],"c_unclassified_runs")
W <- 1920;H <- 1652
ink <- "#203442"; rule <- "#354A57"; grid <- "#DCE4E8"
txt <- function(x,y,z,size=18,a=.5,col=ink,ang=0,bold=FALSE)
 figure_text(x,y,labels=z,adj=c(a,.5),cex=size/18,family="Arial",font=if(bold)2 else 1,col=col,srt=ang)
panel <- function(x,y,id)txt(x,y,id,24,0,"#111920",bold=TRUE)
line <- function(x,y,col=rule,w=1.35)lines(x,y,col=col,lwd=w*4/3,lend="butt",ljoin="round")
seg <- function(x,y,u,v,col=rule,w=1.35)segments(x,y,u,v,col=col,lwd=w*4/3,lend="butt")
tile <- function(x,y,u,v,fill=NA,stroke=NA,w=1)rect(x,y,u,v,col=fill,border=stroke,lwd=w*4/3)
dot <- function(x,y,r,col)symbols(x,y,circles=rep_len(r,length(x)),inches=FALSE,add=TRUE,bg=col,fg=NA)
mix <- function(col,t)rgb(t(t*col2rgb(col)+(1-t)*255),maxColorValue=255)
shade <- function(col,t)rgb(t(t*col2rgb(col)),maxColorValue=255)
strip <- function(x0,x1,y,height,z) {
 rr <- rle(z);edges <- x0+(x1-x0)*c(0,cumsum(rr$lengths))/length(z)
 tile(head(edges,-1),y,tail(edges,-1),y+height,hab[rr$values])
}
panel_a <- function(){
 panel(22,30,"a")
 txt(101,33,"ANOVA  P < 0.001",a=0)
 X <- seq(141,1017,length.out=13)
 y <- function(z) 564-478*z
 ticks <- seq(0,1,.2)
 seg(98,y(ticks[-1]),1059,y(ticks[-1]),grid,1)
 for (i in seq_along(ord)){
   z <- group[[ord[i]]];x <- X[i];col <- hab[[ord[i]]]
   d <- density(z,n=512,from=min(z),to=max(z))
   w <- 28*d$y/max(d$y)
   polygon(c(x-w,x+rev(w)),y(c(d$x,rev(d$x))),col=mix(col,.80),border=shade(col,.89),lwd=1.1)
   q <- quantile(z,c(.25,.5,.75));wh <- range(z[z>=q[1]-1.5*IQR(z) & z<=q[3]+1.5*IQR(z)])
   o <- z[z<wh[1]|z>wh[2]]
   if(length(o))dot(rep(x,length(o)),y(o),1.12,shade(col,.54))
   seg(x,y(wh[1]),x,y(wh[2]),ink,1.5)
   seg(x-4,y(wh),x+4,y(wh),ink,1.2)
   tile(x-6.7,y(q[3]),x+6.7,y(q[1]),"white",ink,1.25)
   seg(x-7.3,y(q[2]),x+7.3,y(q[2]),ink,2.65)
   seg(x,y(0),x,y(0)+6)
   txt(x+4,585,ord[i],a=1,ang=44)
 }
 line(c(98,98,1059),c(76,564,564))
 seg(91,y(ticks),98,y(ticks));txt(81,y(ticks),sprintf("%.1f",ticks),a=1)
 txt(23,325,"Simpson index",ang=90)
}
panel_b <- function(){
 panel(1096,30,"b")
 x0 <- 1141; x1 <- 1735;top <- 86; bottom <- 564
 Y <- seq(top,bottom,length.out=14)
 X <- function(j)x0+(x1-x0)*j/nrow(freq)
 ramp <- colorRampPalette(c("#3B7EA8","#F0EDE2","#D4A24C"))(11)
 # Cap display only. The TSV retains the numerical values above 0.5.
 z <- 1L+floor(pmin(freq,.50)*20+.5)
 strip(x0,x1,56,18,b$Environment)
 tile(x0,top,x1,bottom,ramp[1])
 for(i in seq_along(env)){
   rr <- rle(z[,i]);ends <- cumsum(rr$lengths);starts <- ends-rr$lengths
   u <- rr$values!=1
   if(any(u))tile(X(starts[u]),Y[i],X(ends[u]),Y[i+1],ramp[rr$values[u]])
   txt(x1+13,mean(Y[i:(i+1)]),env[i],a=0)
 }
 txt(1141,620,"Prevalence",a=0)
 xx <- seq(1280,1735,length.out=12)
 tile(head(xx,-1),607,tail(xx,-1),632,ramp)
 ticks <- (xx[1:11]+xx[2:12])/2
 txt(ticks[seq(1,11,2)],654,c("0","0.1","0.2","0.3","0.4","0.5"))
}
# Each interval occupies one run. Adjacent class segments share boundaries,
# so that subpixel-width bars can be displayed without white hairlines.
panel_c <- function(){
 panel(22,714,"c")
 x0 <- 98;x1 <- 1882;top <- 758;bottom <- 1283
 X <- function(i)x0+(x1-x0)*i/nrow(val)
 Y <- function(p)bottom-p*(bottom-top)
 # Draw the exact stepwise cumulative boundaries. No averaging or subsampling.
 tile(x0,top,x1,bottom,vc[1])
 z <- rep(1,nrow(val))
 for(j in 2:ncol(val)){
   z <- pmax(0,z-val[,j-1])
   for(e in env) {
     ix <- which(cc$Environment==e)
     if(max(z[ix])<1e-13)next
     u <- z[ix]
     u[u<1e-13] <- 0
     for(first in seq(1,length(ix),by=3000)){
       ids <- first:min(length(ix),first+2999)
       vals <- rle(u[ids]);end <- cumsum(vals$lengths)+ix[first]-1;start <- end-vals$lengths
       # One vector path per contiguous set of positive steps.
       pos <- which(vals$values>0)
       if(!length(pos))next
       gr <- split(pos,cumsum(c(1,diff(pos)>1)))
       for(g in gr){
         xx <- X(as.vector(rbind(start[g],end[g])))
         yy <- Y(rep(vals$values[g],each=2))
         polygon(c(xx,tail(xx,1),xx[1]),c(yy,bottom,bottom),col=vc[j],border=NA)
       }
     }
   }
 }
 strip(x0,x1,bottom+13,30,cc$Environment)
 line(c(x0,x0,x1),c(top,bottom,bottom))
 tick <- seq(0,1,.25);seg(x0-7,Y(tick),x0,Y(tick))
 txt(x0-16,Y(tick),sprintf("%.2f",tick),a=1)
 txt(23,mean(c(top,bottom)),"Relative abundance",ang=90)
 skey <- function(x,y,color,name){tile(x,y-8.5,x+17,y+8.5,color);txt(x+28,y,name,a=0)}
 legend_block <- function(x,y,cols,title){
   txt(x,y,title,a=0)
   seg(x,y+20,x+848,y+20,grid,1.4)
   for(i in seq_along(cols))skey(x+(i-1)%%3*292,y+50+43*((i-1)%/%3),cols[i],names(cols)[i])
 }
 legend_block(98,1380,vc,"Virus class")
 legend_block(1034,1380,hab,"Environment")
}
draw <- function(){
 par(mar=rep(0,4),xpd=NA,family="Arial",ps=18,xaxs="i",yaxs="i")
 plot.new();plot.window(xlim=c(0,W),ylim=c(H,0))
 panel_a();panel_b();panel_c()
}
output <- function(jpg=FALSE){
 if(jpg)jpeg(file.path(root,"FigS2_300dpi.jpg"),width=W/72,height=H/72,units="in",res=300,quality=98,type="cairo",pointsize=18,bg="white")
 else cairo_pdf(file.path(root,"FigS2.pdf"),width=W/72,height=H/72,family="Arial",pointsize=18,bg="white",fallback_resolution=300)
 on.exit(invisible(dev.off()))
 draw()
}
output()
if(!"--preview"%in%commandArgs(TRUE))output(TRUE)
