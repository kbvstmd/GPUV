# Preview typography at the original canvas size, in PostScript points.
figure_text <- function(x,y,labels,adj,cex,family,font,col,srt=0,...) {
  lab <- as.character(labels)
  old_pt <- round(18*cex,2)
  sz <- if (font==2 && old_pt>=23) 32 else if(old_pt>=18) 22 else if(old_pt>=17) 20 else if(old_pt>=16) 18 else old_pt+2
  if (any(lab %in% c("Shannon index","Simpson index","Distance rank / total sample pairs","False positive rate","True positive rate","Genomes (count)","Genome size (kb)","Reference sequences","Carrier coordinate (kb)","Detection (%)","Number of vOTUs","Detection frequency (%)","Relative abundance (%)","Assembly length (kb)","Sequencing runs","Cumulative vOTUs","Observed vOTUs per run","Relative abundance","Absolute latitude (°)","Carrier vOTUs per run","Difference (percentage points)"))) sz <- 24
  if (srt==90 && length(lab)==1 && old_pt==18) sz <- 24
  # Rules for the most crowded labels in this figure
  if (x[1]==233 && y[1]>50) sz<-pmin(22,18*222/strwidth(lab))
  if (x[1]==350) sz<-min(21,18*185/strwidth(lab))
  if (y[1]==48) sz<-21
  if (y[1]>2000 && y[1]<2300 && old_pt>=18) sz<-20
  if (srt!=0) sz<-20
  if (y[1]>2100 && old_pt==17) sz<-18
  graphics::text(x,y,labels=lab,adj=adj,cex=sz/18,family=family,font=font,col=col,srt=srt,...)
}
# Figure 3 | Predicted phage-host associations across urban environments
# Rscript --vanilla Fig3.R. Uses R base, stats, grDevices, graphics and local Arial.
# Run with --preview for PDF only. All coordinates and sizes are in PostScript pt.
if (.Platform$OS.type=="windows" && !l10n_info()[["UTF-8"]]) invisible(Sys.setlocale("LC_CTYPE","English_United States.utf8"))
script <- sub("^--file=", "", grep("^--file=",commandArgs(FALSE),value=TRUE))
root <- if(length(script)) dirname(script[1]) else "."
read_data <- function(x) read.delim(file.path(root,"data",paste0(x,".tsv")),quote="",comment.char="",
                                    stringsAsFactors=FALSE,check.names=FALSE,fileEncoding="UTF-8")

h <- read_data("host_groups_final")
bp <- read_data("genome_lengths")
env <- read_data("environment_enrichment")
track_fields <- list(c("Caudoviricetes","Faserviricetes","Microviricetes"),
                     c("Generalist","Specialist","Unknown"),
                     c("Temperate","Virulent","Uncertain","Not_assessed"),c("No_match","Matched"))
track_cols <- list(c("#2B6777","#D4A24C","#7A709F"),c("#AAD9E9","#4DBCD7","#BDBDBD"),
                   c("#1B8F7D","#8BC7BA","#9CA4AD","#E6E9ED"),c("#3B5588","#9295B8"))
phylum_cols <- c(Acidobacteriota="#4DBCD7",Actinomycetota="#F29B7F",Bacillota="#1CA088",
 Bacillota_A="#8491B4",Bacteroidota="#8C5B87",Chloroflexota="#D08263",Halobacteriota="#45609B",
 Methanobacteriota="#D0423F",Nanoarchaeota="#2A3E61",Patescibacteria="#2A8675",
 Planctomycetota="#9A60A7",Pseudomonadota="#247E94",Verrucomicrobiota="#E27C55",
 other__Archaea="#BDBDBD",other__Bacteria="#BDBDBD",Unhosted="#BDBDBD")
environment_names <- c("Freshwater","Air","Biofilm","Bioreactor","Coast","Hospital","Indoor",
                       "Indoor air","Outdoor","Sludge","Soil","WWTP","Transportation")
hab <- tolower(gsub(" +"," ",trimws(env$Environment)))
hab[hab=="transportation or hubs"] <- "transportation"
hab[hab=="fresh water"] <- "freshwater"
env_col <- match(hab,tolower(environment_names))
env_row <- match(env$group_key,h$group_key)
stopifnot(capabilities("cairo"),nrow(h)==61,sum(h$vOTU)==21546,nrow(bp)==21546,
 !anyDuplicated(h$group_key),all(h$Host_Phylum %in% names(phylum_cols)),
 !anyNA(env_col),!anyNA(env_row),nrow(env)==793,!anyDuplicated(paste(env_row,env_col)),
 all(env$Host_Class==h$Host_Class[env_row]),all(env$Host_Phylum==h$Host_Phylum[env_row]),
 all(tabulate(match(bp$group_key,h$group_key))==h$vOTU),all(bp$length_bp>0))
for (fields in track_fields) stopifnot(all(rowSums(h[fields])==h$vOTU))
# Check the archived upper-tail hypergeometric and joint BH results without changing the data.
ix <- which(env$testable)
p <- with(env[ix,],phyper(k-1,K,N-K,M,lower.tail=FALSE))
q <- p.adjust(p,"BH")
stopifnot(length(ix)==767,all(abs(log(q)-log(env$p_adj[ix]))<1e-7),sum(q<0.05)==47)
dot <- which(env$testable & env$logp>0)
stopifnot(length(dot)==64)
# As in the archived figure: zero log scores and untestable cells have no point.
s <- env$logp[dot]
lo <- sqrt(min(s)); hi <- sqrt(unname(quantile(s,.95)))
rad <- 3.15+5.15*(pmin(sqrt(s),hi)-lo)/(hi-lo)
dot_cols <- c("#C35E62","#B7BEC5")
# Boxplots are computed on log10(bp) as in the source figure. Hide outlier symbols.
log_lengths <- split(log10(bp$length_bp),factor(bp$group_key,levels=h$group_key))
box_stats <- vapply(log_lengths,function(v) boxplot.stats(v,coef=1.5,do.conf=FALSE,do.out=FALSE)$stats,numeric(5))
W <- 2090; H <- 2488
ff <- "Arial"; fs <- 18
ink <- "#20292F"; axis_col <- "#506069"; guide <- "#DDE4E8"
txt <- function(x,y,t,a=.5,c=ink,sz=fs,rot=0){
  figure_text(x,y,labels=t,adj=c(a,.5),cex=sz/fs,col=c,srt=rot,family=ff,font=1)
}
seg <- function(x,y,u,v,c=axis_col,w=1) segments(x,y,u,v,col=c,lwd=w*4/3,lend="butt")
block <- function(x,y,u,v,c) rect(x,y,u,v,border=NA,col=c)
mix <- function(col,p,bg="#FFFFFF"){
 z <- col2rgb(col)
 rgb(t(p*z+(1-p)*col2rgb(rep(bg,ncol(z)))),maxColorValue=255)
}
circle <- function(x,y,r,c) symbols(x,y,circles=rep_len(r,length(x)),inches=FALSE,add=TRUE,bg=c,fg=NA)
# Main plot boundaries, with a gap between phyla.
row_step <- 31
split_id <- match(h$Host_Phylum,unique(h$Host_Phylum))
y <- 101+(seq_len(nrow(h))-1)*row_step+(split_id-1)*11
top <- min(y)-15; bottom <- max(y)+15
baseline <- bottom+8
cx <- c(482,632); gx <- c(676,864)
bars <- c(905,1080,1255,1430); bar_width <- 139
env_x <- seq(1611,2055,length.out=13)
env_center <- mean(env_x)
title <- c("Virus class","Host prediction","Lifestyle","Reference match")
color <- phylum_cols[h$Host_Phylum]
# A plot with a single continuous matrix has no individual panel letters.
draw <- function(){
 par(mar=rep(0,4),ps=fs,family=ff,xaxs="i",yaxs="i",xpd=NA)
 plot.new()
 plot.window(xlim=c(0,W),ylim=c(H,0))
 # Guide stripes stay underneath the points, separated from the composition bars.
 for (x in env_x[seq(2,13,2)]) block(x-18.5,top,x+18.5,bottom,"#F6F8FA")
 starts <- which(diff(split_id)>0)
 for (i in starts) seg(20,y[i]+21,2074,y[i]+21,guide,.85)
 txt(233,48,"Host class",1)
 txt(347,48,"Host phylum")
 txt(mean(cx),48,"vOTUs")
 txt(mean(gx),48,"Genome length (bp)")
 txt(bars+bar_width/2,48,title)
 txt(env_center,48,"Environment")
 for (z in list(c(20,445),cx,gx,c(1593,2074))) seg(z[1],70,z[2],70,axis_col,1.3)
 seg(bars,70,bars+bar_width,70,axis_col,1.3)
 # Class labels and directly keyed phylum blocks.
 cls <- sub("^Other_class$","Other classes",h$Host_Class)
 txt(233,y,cls,1)
 for (id in unique(split_id)) {
   ids <- which(split_id==id); fill <- color[ids[1]]
   desc <- sub("^other__","Other ",h$Host_Phylum[ids[1]])
   upper <- min(y[ids])-15; lower <- max(y[ids])+15
   block(249,upper,447,lower,mix(fill,.12))
   block(249,upper,255,lower,fill)
   txt(350,(upper+lower)/2,desc,c=mix(fill,.53,"#0E1920"))
 }
 # Log count bars start at one. A tick at the origin marks a singleton.
 X <- function(v) cx[1]+(v/4.25)*diff(cx)
 xb <- X(log10(h$vOTU))
 block(cx[1],y-10,xb,y+10,color)
 sel <- which(h$vOTU==1)
 seg(cx[1],y[sel]-10,cx[1],y[sel]+10,color[sel],2.5)
 for(id in unique(split_id)){
   ids <- which(split_id==id)
   seg(cx[1],min(y[ids])-15,cx[1],max(y[ids])+15,axis_col,.85)
 }
 # Log genome length and IQR.
 G <- function(v) gx[1]+(v-3.65)/2.85*diff(gx)
 a <- G(box_stats)
 lc <- mix(color,.82,"#22323B")
 seg(a[1,],y,a[5,],y,lc,1.3)
 for (k in c(1,5)) seg(a[k,],y-6,a[k,],y+6,lc,1.15)
 block(a[2,],y-9,a[4,],y+9,color)
 seg(a[3,],y-9,a[3,],y+9,mix(color,.48,"#14232C"),1.75)
 # Four independent 100% stacked compositions with identical row denominators.
 for (j in seq_along(bars)) {
   vals <- as.matrix(h[track_fields[[j]]])
   left <- bars[j]+rep(0,nrow(h))
   for(k in seq_len(ncol(vals))){
     right <- left+bar_width*vals[,k]/h$vOTU
     keep <- vals[,k]>0
     block(left[keep],y[keep]-11.5,right[keep],y[keep]+11.5,track_cols[[j]][k])
     left <- right
   }
   stopifnot(max(abs(left-bars[j]-bar_width))<1e-6)
 }
 circle(env_x[env_col[dot]],y[env_row[dot]],rad,dot_cols[ifelse(env$p_adj[dot]<.05,1,2)])
 # Shared axes. Base and exponent are both editable Arial text.
 axis_line <- function(lim,at) {
   seg(lim[1],baseline,lim[2],baseline,axis_col,1.2)
   seg(at,baseline,at,baseline+6,axis_col,1.2)
 }
 log_ticks <- function(lim,at,powers){
   axis_line(lim,at)
   txt(at-5,baseline+26,"10",sz=17)
   txt(at+7,baseline+16,powers,0,sz=13)
 }
 log_ticks(cx,X(0:4),0:4)
 log_ticks(gx,G(4:6),4:6)
 for (u in bars) {
   x <- u+bar_width*c(0,.5,1)
   axis_line(range(x),x)
   txt(x+c(8,0,-13),baseline+25,c("0%","50%","100%"))
 }
 axis_line(c(1593,2074),env_x)
 for(i in seq_along(env_x)) txt(env_x[i]+3,baseline+17,environment_names[i],1,rot=59)
 # Legend directly labels the four compositions plus the enrichment markers.
 ly <- 2308
 legend_key <- function(x,label,values,col,mark=FALSE){
   txt(x,ly,label,0)
   seg(x,ly+18,x+253,ly+18,guide,1.2)
   for (j in seq_along(values)){
     cy <- ly+42+31*(j-1)
     if(mark) circle(x+9,cy,7,col[j]) else block(x,cy-9,x+18,cy+9,col[j])
     txt(x+29,cy,values[j],0)
   }
 }
 xpos <- c(257,600,943,1286,1629)
 for(i in 1:4) legend_key(xpos[i],title[i],if(i==4)c("No match","Matched") else gsub("_"," ",track_fields[[i]]),track_cols[[i]])
 legend_key(xpos[5],"Environment",c("Significant","Nonsignificant"),dot_cols,TRUE)
}
export_figure <- function(jpg=FALSE){
 if(!jpg) cairo_pdf(file.path(root,"Fig3.pdf"),width=W/72,height=H/72,
                    family=ff,pointsize=fs,bg="white",fallback_resolution=300)
 else jpeg(file.path(root,"Fig3_300dpi.jpg"),width=W/72,height=H/72,units="in",
           pointsize=fs,res=300,type="cairo",quality=98,bg="white")
 on.exit(invisible(dev.off()))
 draw()
}
export_figure()
if (!"--preview" %in% commandArgs(TRUE)) export_figure(TRUE)


