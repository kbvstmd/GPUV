# Preview typography at the original canvas size, in PostScript points.
figure_text <- function(x,y,labels,adj,cex,family,font,col,srt=0,...) {
  lab <- as.character(labels)
  old_pt <- round(18*cex,2)
  sz <- if (font==2 && old_pt>=23) 32 else if(old_pt>=18) 22 else if(old_pt>=17) 20 else if(old_pt>=16) 18 else old_pt+2
  if (any(lab %in% c("Shannon index","Simpson index","Distance rank / total sample pairs","False positive rate","True positive rate","Genomes (count)","Genome size (kb)","Reference sequences","Carrier coordinate (kb)","Detection (%)","Number of vOTUs","Detection frequency (%)","Relative abundance (%)","Assembly length (kb)","Sequencing runs","Cumulative vOTUs","Observed vOTUs per run","Relative abundance","Absolute latitude (°)","Carrier vOTUs per run","Difference (percentage points)"))) sz <- 24
  if (srt==90 && length(lab)==1 && old_pt==18) sz <- 24
  # Rules for the most crowded labels in this figure
  if(length(lab)==1 && lab=="-16") y<-73
  if (length(lab)==1 && y[1]>685 && y[1]<1280 && x[1]<1450) sz<-20
  if (srt!=0 && srt!=90) sz<-21
  if(length(lab)==1 && y[1]>=100 && y[1]<265 && x[1]>940 && x[1]<1250) sz<-20
  if (length(lab)==1 && x[1]==1240) sz<-min(21,18*130/strwidth(lab))
  if (length(lab)==1 && x[1]==1710) sz<-21
  if (old_pt<18 && old_pt>13 && y[1]<675 && x[1]<680) sz<-old_pt
  graphics::text(x,y,labels=lab,adj=adj,cex=sz/18,family=family,font=font,col=col,srt=srt,...)
}
# Figure 2 | DNA Virome
# Rscript --vanilla Fig2.R draws the manuscript chord diagram.
# Pass network to reproduce the alternative or both to compare.
# Uses only base R and grDevices.
# All positions and text sizes are in PostScript points; use Arial installed locally.
if (.Platform$OS.type=="windows" && !l10n_info()[["UTF-8"]]) {
  invisible(Sys.setlocale("LC_CTYPE","English_United States.utf8"))
}
args <- commandArgs(FALSE)
script <- sub("^--file=", "", grep("^--file=", args, value = TRUE))
root <- if (length(script)) dirname(script[1]) else "."
options(scipen = 999)
read_data <- function(name) {
  read.delim(file.path(root, "data", paste0(name, ".tsv")), quote = "", comment.char = "",
             fileEncoding = "UTF-8", stringsAsFactors = FALSE, check.names = FALSE)
}
habitats <- c(Air="#E8B65B", Biofilm="#7385B3", Bioreactor="#B7AD54", Coast="#B39BC8",
              Freshwater="#42999A", Hospital="#AE587A", Indoor="#C87999", "Indoor air"="#6E9B67",
              Outdoor="#4BA8B0", Sludge="#7466A3", Soil="#A9BC82",
              Transportation="#D98266", WWTP="#3B7EA8")
width_pt <- 1920
height_pt <- 2064
body_size <- 18
letter_size <- 24
family <- "Arial"
ink <- "#202327"
rule <- "#34383B"
light <- "#E4E7E9"
# R's line width unit is 1/96 inch.
line <- function(x, y, col=rule, weight=1.35, style=1) {
  lines(x, y, col=col, lwd=weight*4/3, lty=style, lend="butt", ljoin="round")
}
label <- function(x, y, s, size=body_size, align=.5, col=ink, angle=0, bold=FALSE) {
  figure_text(x, y, labels=s, adj=c(align,.5), cex=size/body_size, srt=angle, col=col,
       family=family, font=if(bold) 2 else 1)
}
panel <- function(x,y,id) label(x,y,id,letter_size,0,"#101010",bold=TRUE)
boxfill <- function(x1,y1,x2,y2,fill) rect(x1,y1,x2,y2,col=fill,border=NA)
disc <- function(x,y,r,col,border=NA) {
  symbols(x,y,circles=rep_len(r,length(x)), bg=col, fg=border,
          inches=FALSE, add=TRUE, lwd=1.2)
}
number <- function(n) format(n,big.mark=",",trim=TRUE,scientific=FALSE)
tint <- function(col, fraction) {
  rgb(t(fraction*col2rgb(col)+(1-fraction)*255), maxColorValue=255)
}
yticks <- function(x,y,values,size=18) {
  segments(x-6,y,x,y,col=rule,lwd=1.6)
  label(x-11,y,values,size,1)
}
xticks <- function(x,y,values,size=18) {
  segments(x,y,x,y+6,col=rule,lwd=1.6)
  label(x,y+22,values,size)
}


clean <- function(x) {
 x <- tolower(gsub(" +"," ",trimws(x)))
 x[x=="transportation or hubs"] <- "transportation"
 x[x=="fresh water"] <- "freshwater"
 names(habitats)[match(x,tolower(names(habitats)))]
}
alpha <- read_data("a_Shannon")
alpha$hab <- clean(alpha$type)
pc <- read_data("b_PCoA")
pc$hab <- clean(pc$group)
tests <- read_data("b_tests")
vari <- read_data("b_variance")
ranks <- read_data("c_distance_ranks")
ranks$hab <- c("Between",clean(ranks$group[-1]))
world <- read_data("d_world")
nodes <- read_data("network_template_nodes")
links <- read_data("network_template_edges")
runs <- read_data("e_runs")
n <- setNames(runs$runs,clean(runs$Var1))
edges <- read_data("environment_environment_significant_edges_FDR0.05")
edges$u <- clean(edges$from)
edges$v <- clean(edges$to)
core <- read_data("Fig_2f_habitat_means")
source(file.path(root,"recompute_2g.R"),encoding="UTF-8")
roc <- read_data("g_city_ROC")
avg <- read_data("g_mean_ROC")
auc <- read_data("g_AUC")
stopifnot(identical(sort(pc$Run),sort(alpha$Run)),nrow(pc)==9520,all(table(pc$hab)==n[names(table(pc$hab))]),
 nrow(nodes)==84,nrow(links)==579,all(links$FDR<.05),all(edges$FDR<.05),nrow(edges)==19,
 all(edges$SES>0),nrow(auc)==33,nrow(core)==13,ncol(core)==68,
 all(table(c(links$to,links$from))[nodes$node]==nodes$degree))
logN <- (log10(n+1)-min(log10(n+1)))/diff(range(log10(n+1)))
shade <- function(col,s) rgb(t(col2rgb(col)*s),maxColorValue=255)
a_panel <- function(){
 panel(22,29,"a")
 bygroup <- split(alpha$shannon,alpha$hab)
 ord <- names(sort(sapply(bygroup,median),decreasing=TRUE))
 y <- function(v) 508-v*54
 x <- seq(144,648,by=42)
 for(i in seq_along(ord)){
   z <- bygroup[[ord[i]]]; col <- habitats[ord[i]]
   den <- density(z,from=min(z),to=max(z),n=320)
   polygon(c(x[i],x[i]-4-20*den$y/max(den$y),x[i]),y(c(min(z),den$x,max(z))),col=tint(col,.82),border=NA)
   qs <- quantile(z,c(.25,.5,.75)); whisk <- range(z[z>=qs[1]-1.5*IQR(z) & z<=qs[3]+1.5*IQR(z)])
   line(rep(x[i]+5,2),y(whisk),shade(col,.65),1.6)
   rect(x[i]-1,y(qs[1]),x[i]+11,y(qs[3]),col=col,border=shade(col,.65),lwd=1)
   line(x[i]+c(-2,12),rep(y(qs[2]),2),ink,2.6)
   label(x[i]+9,540,ord[i],18,1,angle=48)
 }
 line(c(101,101,675),c(74,525,525))
 v <- c(0,2.5,5,7.5);yticks(101,y(v),sprintf("%.1f",v))
 label(31,292,"Shannon index",angle=90)
 p <- summary(aov(shannon~hab,data=alpha))[[1]][1,5]
 stopifnot(p<2e-16,max(alpha$shannon)<8)
 label(119,82,"ANOVA  P < 2 \u00d7 10",18,0)
 label(119+strwidth("ANOVA  P < 2 \u00d7 10",cex=22/18)+1,75,"-16",13,0)
}
b_panel <- function(){
 panel(693,29,"b")
 x <- function(t) 782+(t+.48)*316
 y <- function(t) 525-(t+.65)*316
 line(c(782,782,x(1.00)),c(y(.76),525,525))
 tx <- seq(-.4,1,.2);ty <- seq(-.6,.6,.2)
 xticks(x(tx),525,sprintf("%.1f",tx+1e-8))
 yticks(782,y(ty),sprintf("%.1f",ty+1e-8))
 label(1015,597,sprintf("PCoA 1 (%.2f%%)",vari$percent[1]))
 label(707,306,sprintf("PCoA 2 (%.2f%%)",vari$percent[2]),angle=90)
 # No border or backing rectangle around the two results.
 label(1019,47,sprintf("ANOSIM R = %.4f, P = %.3f",tests$ANOSIM_R,tests$ANOSIM_p))
 label(1019,71,sprintf("PERMANOVA R\u00b2 = %.4f, P = %.3f",tests$PERMANOVA_R2,tests$PERMANOVA_p))
 set.seed(20261214)
 idx <- sample.int(nrow(pc))
 disc(x(pc$PCoA1[idx]),y(pc$PCoA2[idx]),1.45,tint(habitats[pc$hab[idx]],.69))
 for(i in seq_len(13)){
   nm <- ranks$hab[i+1];k <- pc$hab==nm
   xx <- x(mean(pc$PCoA1[k]));yy <- y(mean(pc$PCoA2[k]))
   for(l in c(-1,1)){
     line(xx+c(-4,4),yy+c(-4,4)*l,"white",4.2)
     line(xx+c(-4,4),yy+c(-4,4)*l,shade(habitats[nm],.68),2.1)
   }
   xx <- if(i<=7) 929 else 1105;yy <- 108+((i-1)%%7)*24
   disc(xx,yy,5,habitats[nm])
   label(xx+11,yy,nm,18,0)
 }
}
c_panel <- function(){
 panel(1270,29,"c")
 x <- function(t) 1438+434*t
 y <- seq(90,493,length.out=14)
 for(i in seq_along(y)){
  r <- ranks[i,];co <- if(i==1)"#96A1AE" else habitats[r$hab]
  label(1422,y[i],r$hab,18,1)
  line(x(c(r$min,r$max)),rep(y[i],2),rule,1.15)
  for(v in c(r$min,r$max))line(rep(x(v),2),y[i]+c(-6,6),rule,1.2)
  boxfill(x(r$q1),y[i]-10.7,x(r$q3),y[i]+10.7,tint(co,.70))
  line(rep(x(r$median),2),y[i]+c(-10,10),rule,1.8)
 }
 label(1650,47,sprintf("ANOSIM R = %.4f, P = %.3f",tests$ANOSIM_R,tests$ANOSIM_p))
 line(c(1438,1438,1872),c(72,525,525))
 tx <- seq(0,1,.2)
 xticks(x(tx),525,sprintf("%.1f",tx))
 label(1655,597,"Distance rank / total sample pairs")
}


# Geographic links are visual connections only. Degrees always refer to the global graph.
paths <- split(seq_len(nrow(world)),interaction(world$country,world$part,world$ring,drop=TRUE))
sescol <- colorRampPalette(c("#C5DFDC","#318380"))(90)
sesidx <- function(v) round(1+89*(v-min(links$SES))/diff(range(links$SES)))
rad <- function(deg) sqrt(deg)*1.55
d_panel <- function(){
 panel(22,682,"d")
 map <- function(europe){
  if(!europe){
    x <- function(v) 35+(180+v)*3.82
    y <- function(v) 702+(81-v)*3.82
    lim <- c(35,1411,691,1234)
    ed <- links; nd <- nodes
  }else{
    x <- function(v) 1454+(v+12)*9.02
    y <- function(v) 713+(64-v)*12.2
    lim <- c(1454,1892,713,1073)
    ed <- subset(links,continent_from=="Europe"&continent_to=="Europe")
    nd <- nodes[nodes$node %in% unique(c(ed$from,ed$to)),]
    stopifnot(nrow(ed)==89)
  }
  clip(lim[1],lim[2],lim[4],lim[3])
  for(k in paths){
    xx <- x(world$lon[k]); yy <- y(world$lat[k])
    if(max(xx)<lim[1]||min(xx)>lim[2]||max(yy)<lim[3]||min(yy)>lim[4])next
    polygon(xx,yy,col=if(world$ring[k[1]]==1)"#EEF0F1" else "white",border="white",lwd=.7)
  }
  t <- seq(0,1,length.out=48)
  for(i in order(ed$SES)){
    z <- ed[i,]
    xx <- x(z$lon_from)*(1-t)+x(z$lon_to)*t
    yy <- y(z$lat_from)*(1-t)+y(z$lat_to)*t
    delta <- min(if(europe) 31 else 77,abs(diff(range(xx)))*.09)
    # Keep the northernmost links on the map.
    yy <- yy-4*t*(1-t)*min(delta,max(0,min(yy)-lim[3]-2))
    line(xx,yy,tint(sescol[sesidx(z$SES)],if(europe).62 else .37),if(europe)1.25 else .91)
  }
  disc(x(nd$lon),y(nd$lat),rad(nd$degree),"#C4734D","#FFFFFF")
  if(europe)rect(lim[1],lim[3],lim[2],lim[4],border="#798589",lwd=2.8)
  clip(0,width_pt,height_pt,0)
  city <- function(nm,dx,dy,align=0,short=nm){
   a <- nd[nd$city==nm,]
   stopifnot(nrow(a)==1)
   label(x(a$lon)+dx,y(a$lat)+dy,short,18,align,a$label_color)
  }
  if(!europe){
    city("Fairbanks",14,-17);city("Honolulu",-21,-19,0,"Honolulu (Hawaii)")
    city("San Francisco",-24,-6,1);city("Denver",17,22,0)
    city("Minneapolis",0,-32,.5);city("New York City",15,22)
    city("Bogota",15,-9);city("Rio de Janeiro",15,-13);city("Sao Paulo",-10,24,1)
    city("London",-76,-31,1);city("Paris",-62,0,1);city("Marseille",-40,24,1)
    city("Naples",1,30,.5); city("Zurich",35,2);city("Kyiv",20,-23);city("Sofia",24,10)
    city("Singapore",15,29);city("Kuala Lumpur",-18,8,1)
    city("Hong Kong",17,17);city("Sendai",14,-15);city("Seoul",-33,-21,1);city("Sydney",0,22,.5)
  }else{
    city("Oslo",0,-22,.5);city("Stockholm",12,-10);city("London",-14,-13,1)
    city("Paris",-10,22,1);city("Zurich",-12,21,.5);city("Berlin",10,-19)
    city("Vienna",17,8);city("Kyiv",2,22,.5);city("Barcelona",1,23,.5);city("Porto",1,-21,.5)
  }
 }
 map(FALSE)
 rect(670,762,852,875,border="#A7AFB2",lwd=1.3)
 line(c(852,1454),c(762,713),"#ABB2B4",.9)
 line(c(852,1454),c(875,1073),"#ABB2B4",.9)
 map(TRUE)
 label(1461,1111,"Significant connections",18,0)
 for(i in 1:3){
   disc(1475,1118+i*31,rad(i*10),"#C4734D")
   label(1499,1118+i*31,i*10,18,0)
 }
 y <- seq(1224,1101,length.out=91)
 boxfill(1738,y[-91],1757,y[-1],sescol)
 label(1840,1163,"SES")
 v <- 3:7
 label(1769,y[sesidx(v)],v,18,0)
}


# Habitat groups and sizes follow the archived network. Text uses maximum luminance contrast.
nodecols <- c(Biofilm="#23608C",Bioreactor="#23608C",Sludge="#23608C",WWTP="#23608C",
 Freshwater="#147273",Coast="#147273",Soil="#C1CE84",Air="#F2C156","Indoor air"="#F2C156",
 Indoor="#B94A31",Outdoor="#B94A31",Transportation="#B94A31",Hospital="#B94A31")
contrast <- function(col){
 z <- col2rgb(col)/255
 lumin <- colSums(ifelse(z<=.04045,z/12.92,((z+.055)/1.055)^2.4)*c(.2126,.7152,.0722))
 ifelse(lumin>.179,"#101419","#FFFFFF")
}
network <- function(){
 centres <- rbind(Sludge=c(187,99),Freshwater=c(382,82),Coast=c(560,120),
     Biofilm=c(75,391),Bioreactor=c(91,243),WWTP=c(353,233),Soil=c(207,345),
     Transportation=c(459,503),Outdoor=c(530,681),Air=c(567,290),Indoor=c(135,558),
     Hospital=c(314,443), "Indoor air"=c(272,697))
 for(i in order(edges$SES)){
   p <- centres[c(edges$u[i],edges$v[i]),]
   line(p[,1],p[,2],"#98A2A8",1.15+.32*edges$SES[i])
 }
 for(nm in rownames(centres)){
   xx <- centres[nm,1]; yy <- centres[nm,2]
   r <- 41+35*logN[nm]
   disc(xx,yy,r,nodecols[nm])
   size <- min(22,18*(2*r-12)/strwidth(nm))
   label(xx,yy,nm,size,col=contrast(nodecols[nm]))
 }
}
# Undirected ribbons. Each end has exactly the same angular width per unit of SES.
# Arc thickness encodes log10(runs+1); minimum spacing keeps isolated habitats visible.
chord <- function(){
 ord <- c("Coast","Freshwater","WWTP","Sludge","Bioreactor","Soil","Biofilm",
 "Hospital","Indoor","Indoor air","Outdoor","Transportation","Air")
 m <- matrix(0,13,13,dimnames=list(ord,ord))
 m[cbind(match(edges$u,ord),match(edges$v,ord))] <- edges$SES
 m <- m+t(m);total <- rowSums(m)
 stopifnot(sum(m>0)==2*nrow(edges),setequal(names(total)[total==0],c("Coast","Air")))
 write.table(data.frame(Habitat=ord,m,check.names=FALSE), file.path(root,"data","Fig2e_chord_SES.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
 gap <- 3.4; pad <- ifelse(total==0,10,4.5)
 unit <- (360-13*gap-sum(pad))/sum(total)
 sector <- total*unit+pad
 start <- c(0,head(cumsum(sector+gap),-1))-119
 end <- start+sector
 mid <- (start+end)/2
 cx <- 342;cy <- 393;rad <- 222
 xy <- function(deg,r=rad)cbind(cx+cos(deg*pi/180)*r,cy+sin(deg*pi/180)*r)
 arc <- function(a,b,r=rad)xy(seq(a,b,length.out=max(6,ceiling(abs(b-a)*2))),r)
 bezier <- function(a,b,off){
   t <- seq(0,1,length.out=65)
   offset <- outer(2*t*(1-t),off)
   # Endpoints on the circle, with aligned control points keep ribbons distinct.
   offset+cbind(cx+rad*((1-t)^2*cos(a*pi/180)+t^2*cos(b*pi/180)),
         cy+rad*((1-t)^2*sin(a*pi/180)+t^2*sin(b*pi/180)))
 }
 lo <- hi <- m
 for(i in 1:13){
   j <- ((i-1+(12:1))%%13)+1
   hi[i,j] <- start[i]+pad[i]/2+cumsum(m[i,j])*unit
   lo[i,j] <- hi[i,j]-m[i,j]*unit
 }
 for(k in order(edges$SES,decreasing=TRUE)){
   i <- match(edges$u[k],ord);j <- match(edges$v[k],ord)
   a <- lo[i,j]; b <- hi[i,j]; c1 <- lo[j,i]; d <- hi[j,i]
   normal <- ((a+b+c1+d)/4)*pi/180
   v <- rad*sin((b-a)*pi/360)*1.05*sign(c1-a)*c(cos(normal),sin(normal))
   c0 <- rad*.87*(1-abs(sin((a+b-c1-d)*pi/720)))*c(cos(normal),sin(normal))
   path <- rbind(arc(a,b),bezier(b,c1,c0+v),arc(c1,d),bezier(d,a,c0-v))
   color <- rgb(t(rowMeans(col2rgb(nodecols[ord[c(i,j)]]))),maxColorValue=255)
   polygon(path,col=tint(color,.62),border="white",lwd=1.6)
 }
 for(i in 1:13){
   nm <- ord[i]
   outer <- rad+13+21*logN[nm]
   polygon(rbind(arc(start[i],end[i],rad+3),arc(end[i],start[i],outer)),
           col=nodecols[nm],border=NA)
   offset <- switch(nm,Coast=-2.5,Freshwater=2.5,Sludge=-1.6,Bioreactor=1.3,0)
   pos <- xy(mid[i]+offset,outer+22)
   ang <- -mid[i]-offset-90
   ang <- (ang+90)%%180-90
   label(pos[1],pos[2],nm,18,angle=ang)
 }
}
e_panel <- function(mode){
 panel(22,29,"e")
 if(mode=="network")network() else chord()
}


# Ward.D2 trees, Euclidean distances and within-vOTU z scores.
f_panel <- function(){
 panel(704,1314,"f")
 z <- scale(as.matrix(core[,-1]))
 rownames(z) <- clean(core[[1]])
 tr <- hclust(dist(z),"ward.D2")
 tc <- hclust(dist(t(z)),"ward.D2")
 z <- z[tr$order,tc$order]
 cols <- colorRampPalette(c("#003366","#F0F0F0","#990000"))(10)
 x <- seq(803,1231,length.out=ncol(z)+1)
 y <- seq(1419,1965,length.out=nrow(z)+1)
 tree <- function(h,coord,start,space,flip=FALSE){
   pos <- numeric(length(h$order));pos[h$order] <- coord
   newx <- newy <- numeric(length(h$height))
   for(i in seq_along(h$height)){
    xx <- vapply(h$merge[i,],function(q) if(q<0)pos[-q] else newx[q],0)
    yy <- vapply(h$merge[i,],function(q) if(q<0)start else newy[q],0)
    newx[i] <- mean(xx);newy[i] <- start-space*h$height[i]/max(h$height)
    a <- xx[c(1,1,2,2)];b <- c(yy[1],newy[i],newy[i],yy[2])
    if(flip)line(b,a,rule,1.18)else line(a,b,rule,1.18)
   }
 }
 tree(tr,y[-14]+21,801,74,TRUE)
 tree(tc,x[-68]+diff(x)[1]/2,1417,93)
 for(i in 1:13){
   idx <- as.numeric(cut(z[i,],c(-Inf,seq(-2.4,2.4,.6),Inf)))
   rect(x[-68],y[i],x[-1],y[i+1],col=cols[idx],border="#C9CCD0",lwd=.55)
   label(1240,y[i]+21,rownames(z)[i],18,0)
 }
 k <- seq(785,1075,length.out=11)
 boxfill(k[-11],2002,k[-1],2019,cols)
 label(seq(785,1075,length.out=7),2038,-3:3,17)
 label(1097,2011,"Z-score",18,0)
}
g_panel <- function(){
 panel(1386,1314,"g")
 x <- function(v) 1480+405*v
 y <- function(v) 1924-514*v
 tx <- (0:4)/4
 for(i in tx){
   line(rep(x(i),2),y(c(0,1)),light,.9)
   line(x(c(0,1)),rep(y(i),2),light,.9)
 }
 line(x(c(0,1)),y(c(0,1)),"#B3B8BD",1.1,"44")
 col <- rep(c("#1F77B4","#FF7F0E","#2CA02C","#D62728","#9467BD","#8C564B","#E377C2",
   "#7F7F7F","#BCBD22","#17BECF"),4)
 for(i in auc$curve){
   d <- roc[roc$curve==i,]
   d <- d[order(d$fpr,d$tpr),]
   line(x(d$fpr),y(d$tpr),col[i],1.85)
 }
 line(x(avg$fpr),y(avg$tpr),ink,3.5)
 line(x(c(0,0,1)),y(c(1,0,0)))
 xticks(x(tx),1924,sprintf("%.2f",tx))
 yticks(1480,y(tx),sprintf("%.2f",tx))
 label(1682,1994,"False positive rate")
 label(1399,1667,"True positive rate",angle=90)
 a <- mean(auc$auc);se <- sd(auc$auc)/sqrt(nrow(auc))
 label(1710,1816,sprintf("Mean AUC = %.3f",a))
 label(1710,1842,sprintf("95%% CI %.3f\u2013%.3f",a-1.96*se,a+1.96*se))
}
draw <- function(mode,part,w,h){
 par(mar=rep(0,4),xaxs="i",yaxs="i",family=family,ps=body_size,xpd=NA)
 plot.new()
 plot.window(xlim=c(0,w),ylim=c(h,0))
 if(part=="full"){
   a_panel(); b_panel(); c_panel(); d_panel()
   par(usr=c(0,w,h-1285,-1285))
   e_panel(mode)
   par(usr=c(0,w,h,0))
   f_panel(); g_panel()
 } else if(part=="g"){
   par(usr=c(1360,1360+w,1290+h,1290));g_panel()
 } else if(part=="pair"){
   e_panel("network")
   par(usr=c(-682,682,h,0))
   e_panel("chord")
 } else e_panel(mode)
}
export <- function(mode,part="full",jpeg_out=TRUE){
 w <- switch(part,full=width_pt,g=548,pair=1364,682)
 h <- if(part=="full")height_pt else if(part=="g") 746 else 779
 dest <- file.path(root,switch(part,full=paste0("Fig2_",mode),g="Fig2g",pair="Fig2e_comparison",paste0("Fig2e_",mode)))
 cairo_pdf(paste0(dest,".pdf"),width=w/72,height=h/72,family=family,pointsize=18,bg="transparent")
 draw(mode,part,w,h)
 invisible(dev.off())
 if(jpeg_out){
   jpeg(paste0(dest,"_300dpi.jpg"),width=w/72,height=h/72,units="in",res=300,quality=97,type="cairo",pointsize=18,bg="white")
   draw(mode,part,w,h)
   invisible(dev.off())
 }
}
choice <- if(length(script)) commandArgs(trailingOnly=TRUE) else character()
if (!length(choice)) choice <- "chord"
stopifnot(length(choice)==1L, choice %in% c("chord","network","both"))
for(mode in if(choice=="both") c("chord","network") else choice) export(mode,"full",TRUE)
export("roc","g",TRUE)

