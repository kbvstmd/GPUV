# Preview typography at the original canvas size, in PostScript points.
figure_text <- function(x,y,labels,adj,cex,family,font,col,srt=0,...) {
  lab <- as.character(labels)
  old_pt <- round(18*cex,2)
  sz <- if (font==2 && old_pt>=23) 32 else if(old_pt>=18) 22 else if(old_pt>=17) 20 else if(old_pt>=16) 18 else old_pt+2
  if (any(lab %in% c("Shannon index","Simpson index","Distance rank / total sample pairs","False positive rate","True positive rate","Genomes (count)","Genome size (kb)","Reference sequences","Carrier coordinate (kb)","Detection (%)","Number of vOTUs","Detection frequency (%)","Relative abundance (%)","Assembly length (kb)","Sequencing runs","Cumulative vOTUs","Observed vOTUs per run","Relative abundance","Absolute latitude (°)","Carrier vOTUs per run","Difference (percentage points)"))) sz <- 24
  if (srt==90 && length(lab)==1 && old_pt==18) sz <- 24
  # Rules for the most crowded labels in this figure
  if (x[1]<1190 && y[1]<1200 && font==1) sz<-20
  if (x[1]>1190 && y[1]<1500 && font==1) sz<-min(20,sz)
  if (y[1]>1900 && font==1) sz<-min(sz,20)
  if (srt==62) sz<-18
  graphics::text(x,y,labels=lab,adj=adj,cex=sz/18,family=family,font=font,col=col,srt=srt,...)
}
# Figure S6 | Rscript --vanilla FigS6.R from this directory. No additional packages.
source("inputs.R")
W <- 2280; H <- 2592
ink <- "#203442"; muted <- "#46616F"; rule <- "#B6C7CE"; grid <- "#DEE6EA"
txt <- function(x,y,s,size=18,a=.5,col=ink,angle=0,bold=FALSE)
 figure_text(x,y,labels=s,adj=c(a,.5),cex=size/18,family="Arial",font=if(bold)2 else 1,col=col,srt=angle)
panel <- function(x,y,id)txt(x,y,id,24,0,"#111920",bold=TRUE)
seg <- function(x,y,u,v,col=ink,lw=1.2)segments(x,y,u,v,col=col,lwd=lw*4/3,lend="butt")
line <- function(x,y,col=ink,lw=1.2)lines(x,y,col=col,lwd=lw*4/3,lend="butt",ljoin="round")
tile <- function(x,y,u,v,col,border=NA,lw=.8)rect(x,y,u,v,col=col,border=border,lwd=lw*4/3)
dot <- function(x,y,r,col,border=NA,lw=.65) symbols(x,y,circles=rep_len(r,length(x)),inches=FALSE,add=TRUE,bg=col,fg=border,lwd=lw*4/3)
tint <- function(col,a)rgb(t(a*col2rgb(col)+(1-a)*255),maxColorValue=255)
shade <- function(col,a)rgb(t(a*col2rgb(col)),maxColorValue=255)
key <- function(x,y,col,name,size=18){
 tile(x,y-7.4,x+15,y+7.4,col,if(col=="#FFFFFF")"#9DADB6" else NA)
 txt(x+25,y,name,size,0)
}
bar <- function(x,y,w,h,pal){
 xx <- seq(x,x+w,length.out=length(pal)+1)
 tile(head(xx,-1),y,tail(xx,-1)+.65,y+h,pal)
 tile(x,y,x+w,y+h,NA,rule,.6)
}
gc_pal <- colorRampPalette(c("#E6F2FF","#2171B5"))(100)
# Display the five most frequent assigned genera across all tree tips.
# Preserve the input labels in mm. Others includes unassigned tips for display only.
rings <- rings[1:8]
assigned <- !is.na(mm$genus_exact) & !mm$genus_exact %in% c("","Unknown","Others")
freq <- table(mm$genus_exact[assigned])
ranked <- names(freq)[order(-as.numeric(freq),match(names(freq),rings[[3]]$lab))]
stopifnot(freq[ranked[5]]>freq[ranked[6]])
top5 <- head(ranked,5)
lev <- c(top5,"Others")
pal <- setNames(rings[[3]]$cols,rings[[3]]$lab)[lev]
display <- ifelse(mm$genus_exact %in% top5,mm$genus_exact,"Others")
tally <- as.integer(table(factor(display,levels=lev)))
stopifnot(!anyNA(pal),identical(tally,c(17L,9L,7L,7L,6L,341L)))
rings[[3]] <- list(lab=lev,cols=unname(pal),val=setNames(unname(pal[display]),mm$leaf_id))
write.table(data.frame(genus=lev,tips=tally,color=unname(pal)),"data/tables/FigS6a_genus_summary.tsv",sep="\t",quote=FALSE,row.names=FALSE)
write.table(data.frame(leaf_id=mm$leaf_id,genus_original=mm$genus_exact,genus_shown=display,color=unname(pal[display])),"data/tables/FigS6a_genus_mapping.tsv",sep="\t",quote=FALSE,row.names=FALSE)
# Draw track 8 with a linear zero baseline and separate adjacent bars.
bar_span <- 133
bar_gap <- 4
draw_tree <- function(){
 cx <- 620; cy <- 636; inner <- 408;step <- 21;rad <- 389
 branch <- tr$id; dep <- tr$dep; tip <- tr$tip; theta <- tr$theta
 theta[tip] <- seq(pi-pi/(2*sum(tip)),pi/(2*sum(tip)),length.out=sum(tip))
 for(i in which(!tip))theta[i] <- mean(theta[tr$desc[[i]]])
 scale <- rad/max(dep);r <- dep*scale
 X <- function(t,r)cx+r*cos(t)
 Y <- function(t,r)cy-r*sin(t)
 panel(22,31,"a")
 seg(75,33,75+scale,33);seg(c(75,75+scale),27,c(75,75+scale),39)
 txt(107,33,"1",a=0)
 for(i in which(!tip)){
   ch <- which(tr$parent==i);tt <- seq(min(theta[ch]),max(theta[ch]),length.out=26)
   line(X(tt,r[i]),Y(tt,r[i]),if(i==1)"#A8B6BF" else edges[branch[i]],1.05)
 }
 for(i in which(tr$parent>0)){
   l <- c(r[tr$parent[i]],r[i]); col <- edges[branch[i]]
   line(X(theta[i],l),Y(theta[i],l),if(col=="#BDBDBD")"#A8B6BF" else col,if(col=="#BDBDBD") .88 else 1.55)
 }
 ids <- branch[tip];m <- mm[match(ids,mm$leaf_id),]
 # Species-level novelty is distinct from the source ring.
 tcols <- ifelse(m$newly_identified=="Yes","#238437","#999FA4")
 stopifnot(sum(tcols=="#238437")==68,sum(tcols=="#999FA4")==319)
 dot(X(theta[tip],r[tip]),Y(theta[tip],r[tip]),1.95,tcols)
 for(k in 1:8){
   vals <- rings[[k]]$val[ids]
   a <- inner+(k-1)*step
   b <- rep(a+18.9,length(ids))
   colors <- vals
   if(k==7)colors <- gc_pal[1+round((as.numeric(vals)-min(m$gc_percent))/diff(range(m$gc_percent))*99)]
   if(k==8){
     colors <- rep("#283E49",length(ids))
     a <- a + bar_gap
     stopifnot(all(as.numeric(vals)==m$length_bp))
     b <- a+bar_span*as.numeric(vals)/max(m$length_bp)
     stopifnot(min(X(theta[tip],b))>22, max(X(theta[tip],b))<1217, min(Y(theta[tip],b))>20)
   }
   delta <- pi/(2*length(ids)) * (if(k==8) .79 else 1)
   for(i in seq_along(ids)){
     if(colors[i]=="#FFFFFF")next
     tt <- theta[tip][i]+c(-delta,0,delta)
     polygon(c(X(tt,a),X(rev(tt),b[i])),c(Y(tt,a),Y(rev(tt),b[i])),col=colors[i],border=NA)
   }
 }
}
tree_legend <- function(){
 # Fig. 4 style. Index each track only at its right end, from inside to outside.
 dark <- "#273943"
 for(k in 1:8){
   xx <- 620+408+21*(k-1)+(if(k==8) bar_gap + bar_span*median(mm$length_bp)/max(mm$length_bp)/2 else 9.45)
   seg(xx,639,xx,659,"#506471",1.15)
   dot(xx,673,9.55,dark)
   txt(xx,673,as.character(k),18,.5,"white")
 }
 # Three-column layout with the genus key in the middle column.
 x <- c(32,445,856)
 headkey <- function(col,y,label){
   xx <- x[col]
   if(grepl("^[1-8][.] ",label)){
     dot(xx+12,y,12,dark)
     txt(xx+12,y,substr(label,1,1),18,.5,"white")
     txt(xx+34,y,substring(label,4),a=0,col=dark)
   } else txt(xx,y,label,a=0,col=dark)
   seg(xx,y+15,xx+355,y+15,rule,1)
 }
 block <- function(col,y,k,label){
   headkey(col,y,paste0(k,". ",label))
   labels <- sub("novel_family_","Novel family ",rings[[k]]$lab)
   if(k==1)labels[tolower(labels)=="inphared reference"] <- "Reference"
   for(i in seq_along(labels))key(x[col],y+36+30*(i-1),rings[[k]]$cols[i],labels[i])
 }
 block(1,715,1,"Source")
 block(1,827,2,"Family")
 block(2,715,4,"Lifestyle")
 block(2,857,6,"Quality")
 headkey(2,1059,"7. GC content")
 bar(x[2],1086,276,15,gc_pal)
 txt(x[2],1121,sprintf("%.1f%%",min(mm$gc_percent)),a=0)
 txt(x[2]+276,1121,sprintf("%.1f%%",max(mm$gc_percent)),a=1)
 headkey(2,1167,"8. Length (bp)")
 key(x[2],1203,"#283E49",paste(format(range(mm$length_bp),trim=TRUE,big.mark=",",scientific=FALSE),collapse=" \u2013 "))
 block(2,1240,3,"Genus")
 block(3,715,5,"Host class")
 headkey(3,1042,"Leaf nodes")
 xx <- x[3]
 dot(xx+10,1078,5.7,"#238437");txt(xx+35,1078,"Novel",a=0)
 dot(xx+10,1108,5.7,"#999FA4");txt(xx+35,1108,"Previously cataloged",a=0)
 headkey(3,1160,"Selected branches")
 for(i in 1:5){
  yy <- 1196+30*(i-1)
  seg(xx,yy,xx+23,yy,c(branchcols[sel],"#E6AB02")[i],3.3)
  txt(xx+35,yy,c(short(sel),"Reference-only")[i],a=0)
 }
}
panel_a <- function(){draw_tree();tree_legend()}

# The same horizontal extent is used for the environment key and the two columns b and c.
env_key <- function(){
 for(r in 1:2){
   ii <- if(r==1)1:7 else 8:13
   widths <- strwidth(elab[ii],cex=20/18)+23; dx <- (974-sum(widths))/(length(ii)-1)
   x <- 1250; y <- 32+(r-1)*42
   for(j in seq_along(ii)){
     k <- ii[j]
     dot(x+7.5,y,6.8,ec[k])
     txt(x+23,y,elab[k],a=0)
     x <- x+widths[j]+dx
   }
 }
 seg(1249,104,2227,104,rule)
}
rowY <- 148+(0:3)*432
panel_b <- function(){
 panel(1240,143,"b")
 env_key()
 for(i in 1:4){
   g <- sel[i];s <- stats[stats$branch_id==g,]
   p <- pdat[pdat$branch_id==g,]
   co <- aggregate(list(n=rep(1,nrow(p))),list(x=round(p$PCoA1,10),y=round(p$PCoA2,10),e=p$environment),sum)
   co <- co[order(-co$n),]
   x0 <- 1510;y0 <- rowY[i]
   seg(x0-51,y0,x0-24,y0,branchcols[g],3.5);txt(x0+6,y0,short(g))
   txt(x0,y0+29,sprintf("R\u00b2 = %.3f   q < 0.001   n = %s",s$R2,format(nrow(p),big.mark=",",trim=TRUE)))
   stopifnot(s$q_screen<.001)
   msg <- if(is.na(s$project_q_screen))"Project-adjusted test not estimable" else
           sprintf("Project-adjusted q = %s",if(s$project_q_screen<.001)sprintf("%.4f",s$project_q_screen) else sprintf("%.3f",s$project_q_screen))
   txt(x0,y0+56,msg,col=muted)
   side <- 260
   xc <- x0+10; yc <- y0+211
   scale <- max(diff(range(co$x)),diff(range(co$y)))*1.18
   xx <- mean(range(co$x))+c(-.5,.5)*scale
   yy <- mean(range(co$y))+c(-.5,.5)*scale
   X <- function(v)xc-side/2+(v-xx[1])*side/scale
   Y <- function(v)yc+side/2-(v-yy[1])*side/scale
   tk <- function(u){a <- seq(-1.5,1.5,.5);a[a>=u[1]&a<=u[2]]}
   xx0 <- X(xx[1]);yy0 <- Y(yy[1])
   xt <- tk(xx);yt <- tk(yy)
   seg(X(0),yy0,X(0),Y(yy[2]),grid,.95);seg(xx0,Y(0),X(xx[2]),Y(0),grid,.95)
   rr <- 1.95+8.5*sqrt(log1p(co$n)/log1p(max(co$n)))
   dot(X(co$x),Y(co$y),rr,tint(unname(ec[co$e]),.69),shade(unname(ec[co$e]),.92))
   line(c(xx0,xx0,xx0+side),c(yy0-side,yy0,yy0))
   seg(X(xt),yy0,X(xt),yy0+6);seg(xx0-6,Y(yt),xx0,Y(yt))
   txt(X(xt),yy0+21,sprintf("%.1f",xt))
   txt(xx0-12,Y(yt),sprintf("%.1f",yt),a=1)
   v <- z$branch_data[[g]]$variance
   txt(xc,yy0+48,sprintf("PCoA1 (%.1f%%)",100*v[1]))
   txt(xx0-79,yc,sprintf("PCoA2 (%.1f%%)",100*v[2]),angle=90)
 }
}
panel_c <- function(){
 panel(1753,143,"c")
 xx <- 1837; w <- 390; step <- w/13
 pal <- colorRampPalette(c("#FFFFFF","#FCD7D3","#EF746C","#B4242F"))(120)
 lim <- range(log10(100*heat$mean_relative_abundance+1e-6))
 for(i in 1:4){
   g <- sel[i];y <- rowY[i]
   s <- heat[heat$branch_id==g,]
   mat <- matrix(NA_real_,length(unique(s$votu)),13,dimnames=list(unique(s$votu),envs))
   mat[cbind(match(s$votu,rownames(mat)),match(s$environment,envs))] <- log10(s$mean_relative_abundance*100+1e-6)
   stopifnot(!anyNA(mat))
   mat <- mat[hclust(dist(mat))$order,,drop=FALSE];nr <- nrow(mat)
   seg(xx+w/2-51,y,xx+w/2-24,y,branchcols[g],3.5);txt(xx+w/2+6,y,short(g))
   y1 <- y+55;y2 <- y+272; dh <- (y2-y1)/nr
   for(j in 1:13){
     k <- seq_len(nr)
     color <- pal[pmin(length(pal),1+floor((mat[,j]-lim[1])/diff(lim)*length(pal)))]
     tile(xx+(j-1)*step,y2-k*dh,xx+j*step,y2-(k-1)*dh,color)
   }
   seg(xx+(0:13)*step,y1,xx+(0:13)*step,y2,grid,.58)
   seg(xx,y1+dh*(0:nr),xx+w,y1+dh*(0:nr),grid,if(nr>20).37 else .65)
   txt(xx-10,c(y1+dh/2,y2-dh/2),c(nr,1),a=1)
   txt(xx-55,(y1+y2)/2,"vOTUs",angle=90)
   txt(xx+step*((1:13)-.5)+3,y2+12,elab,17,1,angle=62)
 }
 x <- 1837;y <- 1851
 bar(x,y,390,15,pal)
 txt(x,y+36,"-6.0",a=0);txt(x+390,y+36,sprintf("%.1f",lim[2]),a=1)
 txt(x+195,y+36,"log10 (mean % + 1e-6)",18)
}
panel_d <- function(){
 panel(22,1535,"d")
 txt(650,1536,"Detection by environment (%)")
 x <- 134; y <- 1580; w <- 82; h <- 44
 pal <- colorRampPalette(c("#FFFFFF","#FFE0AB","#F6A25B","#B12931"))(101)
 for(i in 1:4){
   g <- sel[i];s <- env[env$branch_id==g,]
   v <- 100*s$prevalence[match(envs,s$environment)]
   y0 <- y+(i-1)*h; x0 <- x+(0:12)*w
   tile(x0,y0,x0+w,y0+h,pal[round(v)+1],"white",1.2)
   txt(x0+w/2,y0+h/2,ifelse(v>0 & v<.1,"<0.1%",sprintf("%.1f%%",v)),col=ifelse(v>66,"white",ink))
   seg(42,y0+h/2,65,y0+h/2,branchcols[g],3.5)
   txt(119,y0+h/2,short(g),a=1)
 }
 txt(x+w*((1:13)-.5)+5,y+4*h+14,elab,a=1,angle=53)
}

panel_trait <- function(j){
 k <- metrics[j]; left <- 24+(j-1)*752
 panel(left,1943,c("e","f","g")[j])
 x0 <- left+146; w <- 546
 label <- c("GC content (%)","Genome length (kb, log scale)","Unique tRNA hits per genome (log1p)")[j]
 trans <- list(identity,function(v)log10(v/1000),log1p)[[j]]
 at <- list(seq(30,70,10),c(200,250,300,400,500,750,1000,1500),c(0,1,2,3,5,8,11))[[j]]
 ticks <- if(j==2) log10(at) else trans(at)
 dat <- mm[mm$group%in%groups,]
 rng <- range(c(ticks,trans(dat[[k]])))
 X <- function(v)x0+8+(w-16)*(v-rng[1])/diff(rng)
 xaxis <- 2248
 seg(X(ticks),1965,X(ticks),xaxis,grid,.8)
 for(i in 1:5){
   g <- groups[i];v <- dat[[k]][dat$group==g];xx <- trans(v)
   y <- 1995+55*(i-1);col <- gcols[i]
   txt(x0-14,y-9,glabels[i],a=1)
   txt(x0-14,y+12,sprintf("(n = %d)",length(v)),16,1,muted)
   if(length(xx)>=10 && length(unique(xx))>=5){
     den <- density(xx,from=min(xx),to=max(xx),n=220)
     polygon(c(X(den$x),rev(X(den$x))),c(y-7-19*den$y/max(den$y),rep(y-7,length(den$x))),col=tint(col,.39),border=shade(col,.90),lwd=.9)
   }
   offset <- 8+13*((rank(xx,ties.method="first")*.61803398875)%%1)
   dot(X(xx),y+offset,1.95,tint(col,.77))
   q <- quantile(v,c(.25,.50,.75));wh <- range(v[v>=q[1]-1.5*IQR(v) & v<=q[3]+1.5*IQR(v)])
   a <- X(trans(q));b <- X(trans(wh))
   seg(b[1],y,b[2],y,ink,1);seg(b,y-3,b,y+3,ink,1)
   if(diff(a[c(1,3)])>.03)tile(a[1],y-4.7,a[3],y+4.7,"white",ink,1)
   seg(a[2],y-5.6,a[2],y+5.6,ink,2.5)
   txt(x0+w+29,y,cld$letters[cld$metric==k & cld$group==g])
 }
 seg(x0,xaxis,x0+w,xaxis)
 seg(X(ticks),xaxis,X(ticks),xaxis+5)
 txt(X(ticks),xaxis+22,as.character(at),if(j==2)17 else 18)
 txt(x0+w/2,xaxis+51,label)
 # Pairwise tests within trait. Asterisk labels and compact-letter displays refer to the same BH family.
 names <- c("Ref",short(sel))
 comp <- pw[pw$metric==k,];h <- 39; x <- left+269; y <- 2340
 for(i in 1:5){
   txt(x-13,y+(i-.5)*h,names[i],a=1)
   txt(x+(i-.5)*60,y+5*h+23,names[i])
   for(l in 1:5){
    xi <- x+(l-1)*60;yi <- y+(i-1)*h
    if(i==l){tile(xi,yi,xi+60,yi+h,"#E6EBEF","white");seg(xi+25,yi+h/2,xi+35,yi+h/2,muted);next}
    q <- comp$q[comp$group1==groups[min(i,l)]&comp$group2==groups[max(i,l)]]
    id <- 1+sum(q<c(.05,.01,.001,.0001))
    tile(xi,yi,xi+60,yi+h,c("#F5F7F8","#FDEBE5","#FBDDD5","#F6C2BC","#EEA29D")[id],"white")
    txt(xi+30,yi+h/2+if(id==1)0 else 3,c("ns","*","**","***","****")[id],if(id==1)16 else 18)
   }
 }
}
draw <- function(){
 par(mar=rep(0,4),xpd=NA,family="Arial",ps=18,xaxs="i",yaxs="i")
 plot.new();plot.window(xlim=c(0,W),ylim=c(H,0))
 panel_a();panel_b();panel_c();panel_d()
 for(j in 1:3)panel_trait(j)
}
render <- function(jpg=FALSE){
 if(jpg)jpeg("FigS6_300dpi.jpg",width=W/72,height=H/72,units="in",res=300,
             quality=98,type="cairo",pointsize=18,bg="white")
 else cairo_pdf("FigS6.pdf",width=W/72,height=H/72,family="Arial",pointsize=18,bg="transparent")
 on.exit(invisible(dev.off()))
 draw()
}
render()
if(!"--preview"%in%commandArgs(TRUE))render(TRUE)


