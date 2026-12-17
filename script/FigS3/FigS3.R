# Preview typography at the original canvas size, in PostScript points.
figure_text <- function(x,y,labels,adj,cex,family,font,col,srt=0,...) {
  lab <- as.character(labels)
  old_pt <- round(18*cex,2)
  sz <- if (font==2 && old_pt>=23) 32 else if(old_pt>=18) 22 else if(old_pt>=17) 20 else if(old_pt>=16) 18 else old_pt+2
  if (any(lab %in% c("Shannon index","Simpson index","Distance rank / total sample pairs","False positive rate","True positive rate","Genomes (count)","Genome size (kb)","Reference sequences","Carrier coordinate (kb)","Detection (%)","Number of vOTUs","Detection frequency (%)","Relative abundance (%)","Assembly length (kb)","Sequencing runs","Cumulative vOTUs","Observed vOTUs per run","Relative abundance","Absolute latitude (°)","Carrier vOTUs per run","Difference (percentage points)"))) sz <- 24
  if (srt==90 && length(lab)==1 && old_pt==18) sz <- 24
  # Rules for the most crowded labels in this figure
  if (font==1 && x[1]>1650 && y[1]>1660) sz<-20
  if (font==1 && y[1]>1500 && length(lab)>5) sz<-20
  if (srt==47) sz<-19
  graphics::text(x,y,labels=lab,adj=adj,cex=sz/18,family=family,font=font,col=col,srt=srt,...)
}
# Rebuild from this directory with Rscript --vanilla FigS3.R
source("statistics.R",encoding="UTF-8")
W <- 2280;H <- 3164
ink <- "#192F3D";axis <- "#344B57";muted <- "#496271";grid <- "#DEE7EC"
cp <- c(Africa="#B38A37",Asia="#CE765E",Europe="#2A9492","North America"="#427BAA",Oceania="#8971A6","South America"="#6F995E")
clim <- c(Temperate="#417EAD",Subtropical="#77A46B",Tropical="#289E92",Continental="#DAA045",Cold="#9278AB",Mediterranean="#B87799",Arid="#B9794D")
mix <- function(cl,f)rgb(t(col2rgb(cl)*f+255*(1-f)),maxColorValue=255)
txt <- function(x,y,z,a=.5,col=ink,ang=0,sz=18,bold=FALSE)figure_text(x,y,z,adj=c(a,.5),cex=sz/18,family="Arial",font=if(bold)2 else 1,col=col,srt=ang)
tag <- function(x,y,z)txt(x,y,z,0,"#11191F",sz=24,bold=TRUE)
seg <- function(x,y,u,v,col=axis,lw=1.2)segments(x,y,u,v,col=col,lwd=lw*4/3,lend="butt")
ln <- function(x,y,col=axis,lw=1.2)lines(x,y,col=col,lwd=lw*4/3,ljoin="round",lend="butt")
rec <- function(x,y,u,v,c,edge=NA,lw=1)rect(x,y,u,v,col=c,border=edge,lwd=lw*4/3)
dot <- function(x,y,r,c,edge=NA)symbols(rep_len(x,max(length(x),length(y))),rep_len(y,max(length(x),length(y))),circles=rep_len(r,max(length(x),length(y))),inches=FALSE,add=TRUE,bg=c,fg=edge,lwd=1.2)
xt <- function(x,y,v){seg(x,y,x,y+7);txt(x,y+23,v)}
yt <- function(x,y,v){seg(x-7,y,x,y);txt(x-13,y,v,1)}
box <- function(x,m,w,fill="white"){
 seg(x,m[1],x,m[5]);seg(x-w*.68,m[c(1,5)],x+w*.68,m[c(1,5)])
 rec(x-w,m[4],x+w,m[2],fill,axis,1.05)
 seg(x-w,m[3],x+w,m[3],ink,2.25)
}
alpha <- function(left,right,q,cols,id){
 tag(left,25,id)
 x0 <- left+70; xx <- seq(x0+57,right-44,length.out=length(q))
 Y <- function(z)666-619*z/7
 yy <- seq(0,6,2)
 seg(x0,Y(yy),right,Y(yy),grid,.9)
 for(i in seq_along(q)){
   a <- q[[i]];x <- xx[i];cl <- cols[names(q)[i]]
   k <- density(a,n=300,from=0,to=max(a))
   polygon(c(x-5-41*k$y/max(k$y),x-5,x-5),c(Y(k$x),Y(max(a)),Y(0)),col=mix(cl,.8),border=NA)
   box(x+11,Y(boxplot.stats(a,do.conf=FALSE,do.out=FALSE)$stats),10,mix(cl,.54))
   seg(x,666,x,672);txt(x+6,685,names(q)[i],1,ang=45)
 }
 ln(c(x0,x0,right),c(47,666,666));yt(x0,Y(yy),yy)
 txt(left+16,357,"Shannon index",ang=90)
 txt(right,25,"P < 0.001",1)
}
pcoa <- function(){
 tag(744,25,"b")
 X <- function(a)826+(a+.445)/1.435*668
 Y <- function(a)666-(a+.635)*668/1.435
 ix <- seq(-.4,.8,.2);iy <- seq(-.6,.6,.2)
 seg(X(ix),47,X(ix),ifelse(X(ix)>1075,394,666),grid,.85);seg(826,Y(iy),ifelse(Y(iy)>394,1075,1494),Y(iy),grid,.85)
 set.seed(123);i <- sample.int(nrow(B))
 dot(X(B$PCoA1[i]),Y(B$PCoA2[i]),1.63,mix(cp[B$continent[i]],.63))
 ln(c(826,826,1494),c(47,666,666))
 xt(X(ix),666,sprintf("%.1f",ix));yt(826,Y(iy),sprintf("%.1f",ifelse(abs(iy)<.01,0,iy)))
 txt(751,357,sprintf("PCoA 2 (%.2f%%)",bt$axis2),ang=90)
 txt(1160,723,sprintf("PCoA 1 (%.2f%%)",bt$axis1))
 txt(1496,25,sprintf("ANOSIM R = %.4f     PERMANOVA R\u00b2 = %.4f     P = %.3f",bt$ANOSIM_R,bt$PERMANOVA_R2,bt$ANOSIM_p),1)
 # Each rank is divided by the total number of pairs.
 x0 <- 1170; xx <- seq(x0+26,1460,length.out=7)
 rr <- function(t)639-190*t/.85
 ln(c(x0,x0,1484),c(rr(.85),639,639))
 yt(x0,rr(c(0,.4,.8)),c("0","0.4","0.8"))
 txt(1100,545,"Distance rank",ang=90)
 for(j in seq_len(7)){
   box(xx[j],rr(as.numeric(br[j,c("min","q1","median","q3","max")])),12,c("#B2BBC4",mix(cp,.8))[j])
 }
 labs <- c("Between",names(cp));xx <- c(934,1077,1201,1300,916,1114,1259);yy <- c(rep(762,4),797,797,797)
 for(i in seq_along(labs)){
    dot(xx[i],yy[i],7,c("#B2BBC4",cp)[i]);txt(xx[i]+15,yy[i],labs[i],0)
 }
}
latitude <- function(){
 tag(22,641,"d")
 X <- function(z)103+z*584/80;Y <- function(z)1261-(z-.38)*573/4.1
 lx <- seq(0,80,20);ly <- 1:4
 seg(103,Y(ly[1:3]),687,Y(ly[1:3]),grid,.9)
 polygon(c(X(dg$lat),rev(X(dg$lat))),c(Y(dg$asymp.LCL),rev(Y(dg$asymp.UCL))),border=NA,col="#DFE7EC")
 r <- function(n)2.8+10.5*sqrt(n/1100)
 i <- order(-dc$n)
 dot(X(dc$abs_latitude[i]),Y(dc$adjusted[i]),r(dc$n[i]),mix(cp[dc$continent[i]],.89),"white")
 ln(X(dg$lat),Y(dg$emmean),ink,2.8)
 ln(c(103,103,687),c(688,1261,1261));xt(X(lx),1261,lx);yt(103,Y(ly),ly)
 txt(35,975,"Model-adjusted Shannon index",ang=90);txt(395,1317,"Absolute latitude (\u00b0)")
 txt(687,641,sprintf("\u03b2 = \u2212%.2f per 10\u00b0     P = %.2f",abs(sg$Estimate),sg[["Pr(>|t|)"]]),1)
 txt(330,701,"Runs",0);dot(c(411,501,590),701,r(c(100,500,1000)),muted)
 txt(c(429,520,612),701,c("100","500","1,000"),0)
 for(j in 1:6){
   x <- c(171,352,520)[(j-1)%%3+1]; y <- 747+((j-1)%/%3)*34
   dot(x,y,6.4,cp[j]);txt(x+15,y,names(cp)[j],0)
 }
}
composition <- function(){
 tag(744,641,"e")
 tc <- c("#256779","#E0AE4D","#4DA088","#9075A7","#C475AA","#A2534F","#CF8E67","#96B4C6","#CE5961","#E4C779","#628ECA","#926B5B","#8DBC9B","#5AB4BD")
 X <- function(n)827+1164*n/nrow(E);Y <- function(p)1261-573*p
 a <- as.matrix(E[,-(1:2)]);z <- nrow(a)
 # Exact step boundaries, split into editable vector paths of limited length.
 total <- rep(1,z)
 rec(827,688,1991,1261,tc[1])
 for(i in 2:ncol(a)){
   total <- pmax(total-a[,i-1],0)
   ix <- which(a[,i]>1e-14)
   if(!length(ix))next
   for(k in split(ix,cumsum(c(TRUE,diff(ix)>1 | (seq_along(ix)[-1]%%240)==0)))){
     # Fill from zero; for gaps left by a zero in the next class the prior boundary is unchanged.
     polygon(X(c(k[1]-1,as.vector(rbind(k-1,k)),tail(k,1))),Y(c(0,rep(total[k],each=2),0)),border=NA,col=tc[i])
   }
 }
 ln(c(827,827,1991),c(688,1261,1261))
 yt(827,Y(seq(0,1,.25)),seq(0,100,25));txt(761,975,"Relative abundance (%)",ang=90)
 for(j in seq_along(tc)){
    y <- 721+(j-1)*39
    rec(2016,y-9,2034,y+9,tc[j]);txt(2046,y,colnames(a)[j],0)
 }
 g <- rle(E$continent);xx <- X(c(0,cumsum(g$lengths)));md <- (xx[-1]+xx[-length(xx)])/2
 for(i in 1:6)rec(xx[i],1269,xx[i+1],1286,cp[g$values[i]])
 lab <- md;lab[5] <- 1879;lab[6] <- 2012
 seg(md,1286,lab,1301,cp[g$values],1.25)
 txt(lab,1318,g$values)
}
intersections <- function(){
 tag(22,1191,"f")
 coral <- "#CE765E";bg <- "#DFE6EB"
 # Draw all 47 nonempty exclusive combinations.
 X <- seq(425,2234,length.out=nrow(comb));Y <- function(n)1609-395*sqrt(n/330)
 yv <- c(0,25,100,225,300)
 seg(401,Y(yv),2255,Y(yv),grid,.9)
 rec(X-12,Y(comb$N),X+12,1609,ifelse(comb$degree==6,coral,"#395364"))
 txt(X,Y(comb$N)-15,comb$N)
 ln(c(401,401,2255),c(Y(330),1609,1609));yt(401,Y(yv),yv)
 txt(317,1411,"vOTUs (square-root scale)",ang=90)
 rows <- seq(1645,1840,39)
 for(i in seq_along(rows)){
    if(i%%2==1)rec(401,rows[i]-18,2255,rows[i]+18,"#F3F6F8")
    txt(386,rows[i],keys[i],1)
    dot(X,rows[i],5.4,"#CFD9DF")
 }
 for(i in seq_along(X)){
    u <- rows[as.logical(comb[i,keys])];co <- if(i==1)coral else ink
    seg(X[i],min(u),X[i],max(u),co,2.8);dot(rep(X[i],length(u)),u,7,co)
 }
 txt(118,1274,"Mean relative");txt(118,1300,"abundance")
 mid <- 1344+400*fraction/100
 rec(62,1344,173,mid,coral);rec(62,mid,173,1744,bg)
 txt(118,(1344+mid)/2,sprintf("%.1f%%",fraction),col="white")
 txt(118,(1744+mid)/2,sprintf("%.1f%%",100-fraction))
 rec(37,1792,53,1808,coral);txt(63,1800,"All six continents",0)
 rec(37,1832,53,1848,bg);txt(63,1840,"Other vOTUs",0)
}
# Equal Earth on the sphere. Use the same scale in both axes.
project <- function(lon,lat){
 m <- sqrt(3)/2; th <- asin(m*sin(lat*pi/180))
 a <- 1.340264;b <- -.081106;c <- .000893;d <- .003796
 u <- lon*pi/180*cos(th)/(m*(a+3*b*th^2+7*c*th^6+9*d*th^8))
 v <- th*(a+b*th^2+c*th^6+d*th^8)
 s <- 1625/(2*pi/(m*a))
 data.frame(x=845+s*u,y=2105-s*v)
}

world_parts <- split(seq_len(nrow(world)),interaction(world$country,world$part,world$ring,drop=TRUE))
drawmap <- function(){
 tag(22,1686,"g")
 geo <- project(world$lon,world$lat)
 for(k in world_parts){
   if(max(world$lat[k]) < -60)next
   x <- geo$x[k];y <- geo$y[k]
   if(diff(range(x))<.55&&diff(range(y))<.55)next
   polygon(x,y,col=if(world$ring[k[1]]==1)"#DFE7EA" else "white",border="white",lwd=.87,ljoin="round")
 }
 G <- G[order(G$City),]
 xy <- project(G$lon,G$lat)
 eu <- c(2,7,8,12,14,15,16,19,21,23,26,29,33)
 idx <- setdiff(1:33,eu)
 col <- "#246C91";edge <- "#445F71"
 rad <- function(n)2.2+14*sqrt(n/1102)
 # City labels remain anchored to the archived coordinates.
 lab <- matrix(c(485,1829, 1274,1837, 386,1836, 1119,1989, 330,1726,
                 1392,2012, 394,1960, 808,2029, 472,2223, 1280,1918, 606,1838,
                 919,2078, 295,1909, 581,2201, 720,2274, 1378,1848, 1253,2144,
                 1526,2342, 1427,1966, 1478,1875),ncol=2,byrow=TRUE)
 lbl <- function(x,y,to,N){
    dx <- to[,1]-x;dy <- to[,2]-y;l <- sqrt(dx^2+dy^2)
    seg(x,y,to[,1]-dx/l*19,to[,2]-dy/l*15,edge,1.15)
    dot(x,y,rad(N),col,"white");txt(to[,1],to[,2],format(N,big.mark=",",trim=TRUE))
 }
 dot(xy$x[eu],xy$y[eu],rad(G$Sample[eu]),col,"white")
 lbl(xy$x[idx],xy$y[idx],lab,G$Sample[idx])
 # Magnify the European region with the same map projection and equal scale factors.
 z <- function(x)(x-782)*2.02+46
 v <- function(y)(y-1745)*2.02+2085
 xx <- z(geo$x);yy <- v(geo$y)
 rec(36,2079,439,2396,"white","#B8C9D1",1.2)
 # Clip polygons to the inset using ordinary vector vertices.
 cut <- function(p,j,minval,s){
    ok <- s*(p[,j]-minval)>=0
    if(all(ok))return(p)
    if(!any(ok))return(NULL)
    nexti <- c(2:nrow(p),1)
    w <- which(ok!=ok[nexti])
    a <- p[w,,drop=FALSE];b <- p[nexti[w],,drop=FALSE]
    cross <- a+(b-a)*((minval-a[,j])/(b[,j]-a[,j]))
    rbind(p[ok,,drop=FALSE],cross)[order(c(which(ok),w+.5)),,drop=FALSE]
 }
 for(k in world_parts){
    if(max(xx[k])<38||min(xx[k])>437||max(yy[k])<2081||min(yy[k])>2394)next
    p <- cbind(xx[k],yy[k])
    for(j in 1:4){
      p <- cut(p,c(1,1,2,2)[j],c(38,437,2081,2394)[j],c(1,-1,1,-1)[j])
      if(is.null(p)||nrow(p)<3)break
    }
    if(!is.null(p)&&nrow(p)>=3)polygon(p,col=if(world$ring[k[1]]==1)"#DFE7EA" else "white",border="white",lwd=1.15)
 }
 txt(40,2055,"Europe",0)
 loc <- matrix(c(180,2366, 316,2232, 319,2181, 396,2289, 64,2373, 105,2227, 246,2351, 95,2158,
                 190,2111, 68,2276, 163,2283, 333,2118, 295,2308),ncol=2,byrow=TRUE)
 lbl(z(xy$x[eu]),v(xy$y[eu]),loc,G$Sample[eu])
 txt(757,2475,"Sequencing runs",0)
 dot(c(956,1078,1200),2475,rad(c(100,500,1000)),col)
 txt(c(976,1100,1228),2475,c("100","500","1,000"),0)
}
heatmap <- function(){
 tag(1715,1686,"h")
 colors <- colorRampPalette(c("#E9F3F5","#ACD6D5","#62ACA8","#257C80","#104966"))(201)
 cc <- function(t)colors[1+round(200*pmin(1,pmax(0,(t-.45)/.55)))]
 left <- 1937;cw <- 49.5;top <- 1725;rh <- 21
 labs <- c("Precision","Balanced acc.","Recall","F1","MCC","AUC")
 for(i in 1:nrow(hh)){
   y <- top+(i-1)*rh
   txt(left-14,y+rh/2,hh$city[i],1)
   for(j in 1:6){
     x <- left+cw*(j-1)
     rec(x,y,x+cw-1.6,y+rh-1,cc(hh[i,j+1]))
   }
 }
 txt(left+cw*((1:6)-.5)+4,top+33*rh+12,labs,1,ang=47)
 xx <- seq(1890,2154,length.out=201)
 rec(xx,1677,xx+1.5,1693,colors)
 txt(1877,1685,"0.45",1);txt(2168,1685,"1.00",0)
}
draw <- function(){
 par(mar=rep(0,4),xpd=NA,family="Arial",ps=18,xaxs="i",yaxs="i")
 plot.new();plot.window(xlim=c(0,W),ylim=c(H,0))
 alpha(22,677,aa,cp,"a");pcoa();alpha(1555,2251,cc,clim,"c")
 # Move each row without changing the units of the drawing coordinates.
 # Keep the map projection, point radii, line widths and fonts unchanged.
 shift <- function(dy)par(usr=c(0,W,H-dy,-dy))
 shift(217);latitude();composition()
 shift(400);intersections()
 shift(624);drawmap();heatmap()
}
output <- function(jpg=FALSE){
 if(jpg)jpeg("FigS3_300dpi.jpg",width=W/72,height=H/72,units="in",res=300,quality=98,type="cairo",pointsize=18,bg="white")
 else cairo_pdf("FigS3.pdf",width=W/72,height=H/72,family="Arial",pointsize=18,bg="white",fallback_resolution=300)
 on.exit(invisible(dev.off()));draw()
}
output()
if(!"--preview"%in%commandArgs(TRUE))output(TRUE)
