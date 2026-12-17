# Preview typography at the original canvas size, in PostScript points.
figure_text <- function(x,y,labels,adj,cex,family,font,col,srt=0,...) {
  lab <- as.character(labels)
  old_pt <- round(18*cex,2)
  sz <- if (font==2 && old_pt>=23) 32 else if(old_pt>=18) 22 else if(old_pt>=17) 20 else if(old_pt>=16) 18 else old_pt+2
  if (any(lab %in% c("Shannon index","Simpson index","Distance rank / total sample pairs","False positive rate","True positive rate","Genomes (count)","Genome size (kb)","Reference sequences","Carrier coordinate (kb)","Detection (%)","Number of vOTUs","Detection frequency (%)","Relative abundance (%)","Assembly length (kb)","Sequencing runs","Cumulative vOTUs","Observed vOTUs per run","Relative abundance","Absolute latitude (°)","Carrier vOTUs per run","Difference (percentage points)"))) sz <- 24
  if (srt==90 && length(lab)==1 && old_pt==18) sz <- 24
  # Rules for the most crowded labels in this figure
  if (x[1]<800 && y[1]>645 && y[1]<1100 && adj[1]==0) sz<-20
  if (srt==50) sz<-21
  if(y[1]==1266) sz<-19
  graphics::text(x,y,labels=lab,adj=adj,cex=sz/18,family=family,font=font,col=col,srt=srt,...)
}
# Rebuild the vector figure with Rscript --vanilla FigS7.R.
# Use --verify for independent 9,999-permutation checks in g and h.
if(.Platform$OS.type=="windows"&&!l10n_info()[["UTF-8"]])invisible(Sys.setlocale("LC_CTYPE","English_United States.utf8"))
script <- grep("^--file=",commandArgs(FALSE),value=TRUE)
if(length(script))setwd(dirname(normalizePath(sub("^--file=","",script[1]))))
source("statistics.R",encoding="UTF-8")
W <- 1860;H <- 2640
ink <- "#1F303E";axis <- "#3B5262";slate <- "#667B87";grid <- "#DEE7EB"
blue <- "#307CA6";purple <- "#7866AB";amber <- "#AD6729";teal <- "#177E79";deep <- "#185965"
txt <- function(x,y,s,a=.5,col=ink,angle=0,bold=FALSE)figure_text(x,y,s,adj=c(a,.5),col=col,srt=angle,family="Arial",font=if(bold)2 else 1,cex=if(bold)24/18 else 1)
tag <- function(x,y,l)txt(x,y,l,0,"#111922",bold=TRUE)
seg <- function(x,y,u,v,c=axis,w=1.25)segments(x,y,u,v,col=c,lwd=w*4/3,lend="butt")
ln <- function(x,y,c=axis,w=1.25,dash=1)lines(x,y,col=c,lwd=w*4/3,lty=dash,lend="butt",ljoin="round")
rec <- function(x,y,u,v,fill,border=NA,w=1)rect(x,y,u,v,col=fill,border=border,lwd=w*4/3)
dot <- function(x,y,r,fill,border=NA){
 n <- max(length(x),length(y))
 symbols(rep_len(x,n),rep_len(y,n),circles=rep_len(r,n),inches=FALSE,bg=fill,fg=border,add=TRUE,lwd=.85)
}
num <- function(x)format(x,big.mark=",",scientific=FALSE,trim=TRUE)
xt <- function(x,y,v){seg(x,y,x,y+7);txt(x,y+24,v)}
yt <- function(x,y,v){seg(x-7,y,x,y);txt(x-14,y,v,1)}
arr <- function(x,y,end,c=slate){
 seg(x,y,end-7,y,c,1.6);polygon(c(end-10,end-10,end),c(y-5,y+5,y),col=c,border=NA)
}
flow_panel <- function(){
 tag(22,26,"a")
 txt(52,74,paste(num(flow("reported_query_records","input_n")),"vOTUs"),0)
 arr(236,74,458)
 txt(491,74,paste(num(flow("evalue_gt1e-10")),"retained HSPs"),0)
 ys <- seq(146,422,69)
 labels <- c("Merged loci","Viral context","Focal and flank filters","Read-evaluable loci","Read-supported loci")
 cols <- c("#ACCDDA","#83B2C8","#5895AF","#3C809F","#236582")
 half <- 208*counts/counts[1]
 for(i in seq_along(ys)){
   y <- ys[i];top <- half[i];bottom <- half[min(i+1,5)]
   polygon(491+c(-top,top,bottom,-bottom),y+c(-23,-23,23,23),col=cols[i],border=NA)
   txt(52,y,labels[i],0)
   txt(779,y,num(counts[i]),1,if(i==5)blue else ink)
 }
 seg(491,445,491,483,blue,1.6)
 ln(c(491,491,853,853),c(448,464,464,254),blue,1.6);arr(853,254,925,blue)
 txt(491,510,sprintf("%s vOTUs from %s sources",nu(a$contig_id),nu(a$source_sample)),col=deep)
 txt(950,73,"Best-hit context in bacterial references",0)
 txt(1821,73,"Loci",1)
 seg(949,98,1823,98,grid)
 desc <- c("Full overlap with viral region","Partial overlap with viral region","No viral call at hit (full screen)","Plasmid context","No viral call at hit (window only)","Nearby marker (window only)")
 col <- c(purple,amber,teal,slate,slate,slate)
 for(i in 1:6){
   y <- 128+49*(i-1)
   txt(950,y,desc[i],0)
   rec(1288,y-10,1288+445*ct$loci[i]/max(ct$loci),y+10,col[i])
   txt(1821,y,ct$loci[i],1,col[i])
 }
 seg(949,411,1823,411,grid)
 xx <- c(1050,1376,1703)
 txt(xx,463,strict,col=teal)
 arr(1101,463,1320,teal);arr(1430,463,1649,teal)
 txt(xx,510,c("No viral call at hit","Clear of 5-kb buffer","Strict subset"))
}
forest <- function(){
 tag(22,578,"b")
 X <- function(t)491+18.8*t
 yy <- seq(666,1062,44)
 labels <- c("Integration and excision","Tail","DNA, RNA and nucleotide metabolism","Transcription regulation","Head and packaging","Connector","Lysis","Other","Moron, AMG and host takeover","Unknown function")
 cols <- ifelse(bb$q<.05,ifelse(bb$pp>0,amber,blue),slate)
 txt(45,613,"Functional category",0);txt(739,613,"q",1);seg(45,636,739,636,grid)
 ln(c(X(0),X(0)),c(641,1090),slate,1.1,"44")
 for(i in 1:nrow(bb)){
    y <- yy[i]
    txt(45,y,labels[i],0)
    seg(X(bb$lower[i]),y,X(bb$upper[i]),y,cols[i],2.7)
    dot(X(bb$pp[i]),y,5.7,cols[i])
    fmt <- if(i==1)"%.5f" else if(i==2)"%.6f" else if(i==3)"%.4f" else "%.3f"
    txt(739,y,sprintf(fmt,bb$q[i]),1,cols[i])
 }
 seg(X(-7),1094,X(7),1094);xt(X(c(-6,0,6)),1094,c("-6","0","6"))
 txt(491,1151,"Difference (percentage points)")
}
paired <- function(id,z,x0,x1){
 tag(x0-82,578,id)
 d <- subset(bp,feature==z);d <- d[order(d$source_sample),]
 q <- ps$BH_Q_40_tests[ps$feature==z]
 txt(x1,593,sprintf("q = %.4f",q),1)
 if(z=="pI"){
    Y <- function(v)1094-(v-3)*456/9;v <- seq(3,12,3);ylab <- "Predicted pI"
 }else{
    Y <- function(v)1094-sqrt(v/800)*456;v <- c(0,100,200,400,800);ylab <- "Protein length (aa)"
 }
 seg(x0,Y(v),x1,Y(v),grid,1)
 ln(c(x0,x0,x1),c(638,1094,1094));yt(x0,Y(v),v)
 txt(x0-68,866,ylab,angle=90)
 set.seed(724);j <- runif(nrow(d),-18,18)
 x <- c(x0+67,x1-68);cols <- c(blue,purple)
 seg(x[1]+j,Y(d$control),x[2]+j,Y(d$shared),"#D1DDE3",.8)
 for(i in 1:2){
    val <- d[[c("control","shared")[i]]]
    dot(x[i]+j,Y(val),3.7,cols[i],"white")
    qs <- Y(quantile(val,c(.25,.5,.75)))
    seg(x[i]+33,qs[1],x[i]+33,qs[3],ink,4)
    dot(x[i]+33,qs[2],5.3,ink)
    txt(x[i]+5,1123,c("Control","Shared")[i],col=cols[i])
 }
}
scatter <- function(id,z,left){
 tag(if(z=="gc")22 else 954,1211,id)
 w <- 626;bottom <- 1950;top <- bottom-w
 x <- ef[[paste0(z,"_distance_votu")]];y <- ef[[paste0(z,"_distance_reference")]]
 r <- efmain[efmain$metric==z,]
 txt(left+w,1213,sprintf("q = %.4f",r$Q_BH_five_tests),1)
 if(z=="gc"){
   breaks <- c(0,1,4,9,16,25,40);unit <- "GC distance (pp)"
 }else{
   breaks <- c(0,.01,.04,.09,.16,.36,.64);unit <- "4-mer distance (\u221aJSD)"
 }
 lim <- max(c(x,y,breaks)) * 1.027
 X <- function(a)left+7+(w-14)*sqrt(a/lim)
 Y <- function(a)bottom-7-(w-14)*sqrt(a/lim)
 t <- left+w*r$closer_bacterial/r$n_loci
 rec(left,1244,t,1288,amber);rec(t,1244,left+w,1288,blue)
 txt((left+t)/2,1266,sprintf("Bacterial  %d (%.1f%%)",r$closer_bacterial,100-r$viral_pct),col="white")
 txt((t+left+w)/2,1266,sprintf("Viral  %d (%.1f%%)",r$closer_votu,r$viral_pct),col="white")
 ln(c(left,left,left+w),c(top,bottom,bottom))
 ln(X(c(0,lim)),Y(c(0,lim)),slate,1.4,"54")
 dot(X(x),Y(y),4.45,ifelse(y>x,blue,amber),"white")
 xt(X(breaks),bottom,as.character(breaks));yt(left,Y(breaks),as.character(breaks))
 txt(left+w/2,bottom+58,paste(unit,"to viral background"))
 txt(left-85,top+w/2,paste(unit,"to bacterial background"),angle=90)
}
carriers <- function(id,groups,x0,x1,which_test){
 tag(x0-82,2069,id)
 txt(x1,2070,sprintf("P = %.4f",tests$p[tests$group==which_test]),1)
 Y <- function(v)2472-v*364/80
 yy <- seq(0,80,20)
 seg(x0,Y(yy),x1,Y(yy),grid,.95)
 ln(c(x0,x0,x1),c(Y(80),2472,2472));yt(x0,Y(yy),yy)
 txt(x0-67,2290,"Carrier vOTUs per run",angle=90)
 ww <- (x1-x0)/length(groups)
 for(i in seq_along(groups)){
   v <- groups[[i]];xx <- x0+(i-.5)*ww;w <- ww*.245
   q <- quantile(v,c(.25,.5,.75),names=FALSE)
   rng <- q[c(1,3)]+c(-1,1)*1.5*(q[3]-q[1])
   wh <- range(v[v>=rng[1]&v<=rng[2]])
   seg(xx,Y(wh[1]),xx,Y(wh[2]),deep,1.35)
   seg(xx-w*.53,Y(wh),xx+w*.53,Y(wh),deep,1.35)
   if(q[3]>q[1])rec(xx-w,Y(q[3]),xx+w,Y(q[1]),"#D6E8EA",deep,1.3)
   seg(xx-w,Y(q[2]),xx+w,Y(q[2]),deep,3.1)
   outl <- v[v<wh[1]|v>wh[2]]
   if(length(outl))dot(xx,Y(outl),2.15,"#387384")
   lab <- names(groups)[i]
   seg(xx,2472,xx,2479)
   txt(xx+6,2491,lab,1,angle=50)
 }
}
draw <- function(){
 par(mar=rep(0,4),xpd=NA,family="Arial",ps=18,xaxs="i",yaxs="i")
 plot.new();plot.window(xlim=c(0,W),ylim=c(H,0))
 flow_panel();forest()
 paired("c","pI",875,1282);paired("d","aa_length",1437,1824)
 scatter("e","gc",184);scatter("f","k4",1103)
 carriers("g",gg,104,1168,"environment")
 carriers("h",hh,1294,1824,"continent")
}
render <- function(jpg=FALSE){
 if(jpg)jpeg("FigS7_300dpi.jpg",width=W/72,height=H/72,units="in",res=300,quality=98,type="cairo",pointsize=18,bg="white")
 else cairo_pdf("FigS7.pdf",width=W/72,height=H/72,family="Arial",pointsize=18,bg="white",fallback_resolution=300)
 on.exit(invisible(dev.off()));draw()
}
render()
if(!"--preview"%in%commandArgs(TRUE))render(TRUE)

