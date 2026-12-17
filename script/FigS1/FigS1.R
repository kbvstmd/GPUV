# Preview typography at the original canvas size, in PostScript points.
figure_text <- function(x,y,labels,adj,cex,family,font,col,srt=0,...) {
  lab <- as.character(labels)
  old_pt <- round(18*cex,2)
  sz <- if (font==2 && old_pt>=23) 32 else if(old_pt>=18) 22 else if(old_pt>=17) 20 else if(old_pt>=16) 18 else old_pt+2
  if (any(lab %in% c("Shannon index","Simpson index","Distance rank / total sample pairs","False positive rate","True positive rate","Genomes (count)","Genome size (kb)","Reference sequences","Carrier coordinate (kb)","Detection (%)","Number of vOTUs","Detection frequency (%)","Relative abundance (%)","Assembly length (kb)","Sequencing runs","Cumulative vOTUs","Observed vOTUs per run","Relative abundance","Absolute latitude (°)","Carrier vOTUs per run","Difference (percentage points)"))) sz <- 24
  if (srt==90 && length(lab)==1 && old_pt==18) sz <- 24
  # Rules for the most crowded labels in this figure
  if (x[1]<1170 && font==1) sz<-20
  if(x[1]==1346) sz<-19
  if (srt==45) sz<-21
  graphics::text(x,y,labels=lab,adj=adj,cex=sz/18,family=family,font=font,col=col,srt=srt,...)
}
# Figure S1: study workflow and catalogue characteristics.
# Run Rscript --vanilla FigS1.R. No contributed R packages are needed for plotting.
# All coordinates and font sizes are in points. Native Arial is required.
if(.Platform$OS.type=="windows" && !l10n_info()[["UTF-8"]])invisible(Sys.setlocale("LC_CTYPE","English_United States.utf8"))
script <- sub("^--file=", "", grep("^--file=",commandArgs(FALSE),value=TRUE))
root <- if(length(script)) dirname(script[1]) else "."
read_tsv <- function(n)read.delim(file.path(root,"data",paste0(n,".tsv")),quote="",comment.char="",fileEncoding="UTF-8")
export <- function(d,n)write.table(d,file.path(root,"data",paste0(n,".tsv")),row.names=FALSE,quote=FALSE,sep="\t",fileEncoding="UTF-8")
meta <- read_tsv("a_metadata")
flow <- read_tsv("a_workflow")
v <- as.list(setNames(flow$value,flow$key))
lens <- read_tsv("b_assembly_lengths")
curves <- read_tsv("c_accumulation")
rich <- read_tsv("d_run_richness")
qual <- c("Not-determined","Medium-quality","High-quality","Complete")
groups <- split(lens$length_bp/1000,factor(lens$quality,levels=qual))
continents <- c("Africa","Asia","Europe","South America","Oceania","North America")
by_cont <- split(rich$richness,factor(rich$continent,levels=continents))
by_cont <- by_cont[order(-sapply(by_cont,median),names(by_cont))]
acc <- split(curves,curves$Eco)
stopifnot(nrow(lens)==v$final_votus,min(lens$length_bp)>=5000,!anyDuplicated(lens$contig_id),
          all(lengths(groups)==c(4503,7361,7717,2913)),!anyDuplicated(rich$Run),
          nrow(rich)==10106,nrow(curves)==10106,setequal(names(acc),names(by_cont)))
for(z in names(acc))stopifnot(all(acc[[z]]$N_sample==seq_along(by_cont[[z]])))
kb <- kruskal.test(length_bp~quality,lens)
kd <- kruskal.test(richness~continent,rich)
summary_row <- function(z,a) data.frame(group=z,n=length(a),median=median(a),mean=mean(a),min=min(a),max=max(a))
sm <- function(l)do.call(rbind,Map(summary_row,names(l),l))
export(sm(c(list(All=lens$length_bp/1000,Complete_and_high=unlist(groups[3:4])),groups)),"b_summary_kb")
ds <- sm(by_cont)
ds$accumulation_endpoint <- sapply(ds$group,function(z)tail(acc[[z]]$N_ANI,1))
export(ds,"cd_summary")
tst <- function(z,k)data.frame(panel=z,test="Kruskal-Wallis",H=unname(k$statistic),df=unname(k$parameter),
  log10_P=pchisq(k$statistic,k$parameter,lower.tail=FALSE,log.p=TRUE)/log(10),display=if(k$p.value<.001)"P < 0.001" else sprintf("P = %.3f",k$p.value))
res <- rbind(tst("b",kb),tst("d",kd));export(res,"bd_tests")
W <- 1970; H <- 1950
ink <- "#202D35"; mute <- "#46606A"; rule <- "#344850"; grid <- "#DFE6EA"
teal <- "#166F77"; navy <- "#3E6C92"; pine <- "#21665C"; amber <- "#935E22"
cp <- c(Africa="#B38A37",Asia="#CE765E",Europe="#2A9492","North America"="#427BAA",
        Oceania="#8971A6","South America"="#6F995E")
mix <- function(col,t)rgb(t(t*col2rgb(col)+(1-t)*255),maxColorValue=255)
txt <- function(x,y,z,size=18,a=.5,col=ink,ang=0,bold=FALSE)
  figure_text(x,y,labels=z,adj=c(a,.5),cex=size/18,family="Arial",font=if(bold)2 else 1,col=col,srt=ang)
panel <- function(x,y,id)txt(x,y,id,24,0,"#121619",bold=TRUE)
line <- function(x,y,col=rule,w=1.25)lines(x,y,col=col,lwd=w*4/3,lend="butt",ljoin="round")
seg <- function(x,y,u,v,col=rule,w=1.25)segments(x,y,u,v,col=col,lwd=w*4/3,lend="butt")
tile <- function(x,y,u,v,fill=NA,stroke=NA,w=1)rect(x,y,u,v,col=fill,border=stroke,lwd=w*4/3)
dot <- function(x,y,r,c)symbols(x,y,circles=rep_len(r,length(x)),inches=FALSE,add=TRUE,bg=c,fg=NA)
num <- function(z)format(z,big.mark=",",trim=TRUE,scientific=FALSE)
arr <- function(x,y,end,col="#57757E"){
 seg(x,y,x,end-7,col,1.6)
 polygon(c(x-5,x+5,x),c(end-9,end-9,end),col=col,border=NA)
}
box <- function(x,y,u,v,title,sub=NULL,fill="white",stroke="#AEC6CD",tc=ink,sc=mute){
 tile(x,y,u,v,fill,stroke,1.1)
 mid <- (v+y)/2
 if(is.null(sub))txt((x+u)/2,mid,title,col=tc) else{
 txt((x+u)/2,mid-15,title,col=tc)
 txt((x+u)/2,mid+15,sub,col=sc)
 }
}
section <- function(y1,y2,n,lines,fg,bg){
 tile(24,y1,1154,y2,bg)
 tile(24,y1,33,y2,fg)
 txt(57,y1+38,n,a=0,col=fg)
 seg(57,y1+60,99,y1+60,fg,2.6)
 txt(57,y1+98+seq_along(lines)*28-28,lines,a=0,col=fg)
 seg(907,y1+26,907,y2-26,mix(fg,.22),1)
}
stat <- function(y,t,sub,col){
 txt(933,y,t,a=0,col=col)
 txt(933,y+26,sub,a=0,col=mute)
}
disk <- function(cx,cy,title,sub){
 th <- seq(0,pi,length.out=60)
 x <- cx+133*cos(th)
 y <- cy+11*sin(th)
 polygon(c(x,rev(x)),c(y+88,rev(2*cy-y)),col="white",border=NA)
 line(x,y+88,teal);seg(cx+c(-133,133),cy,cx+c(-133,133),cy+88,teal)
 line(c(x,rev(x)),c(y,rev(2*cy-y)),teal)
 txt(cx,cy+34,title,col=teal);txt(cx,cy+63,sub,col=mute)
}
workflow <- function(){
 panel(24,24,"a")
 section(51,344,"01",c("DATA","COLLECTION"),teal,"#EEF6F6")
 section(365,662,"02",c("READ QC","AND ASSEMBLY"),navy,"#F1F5F9")
 section(683,1300,"03",c("VIRUS","IDENTIFICATION"),teal,"#EDF6F6")
 section(1321,1920,"04",c("SECONDARY","CURATION"),pine,"#EEF4F1")
 # Sources and combined collection.
 disk(385,91,"SRA","Public metagenomes")
 disk(731,91,"MetaSUB","Urban metagenomes")
 line(c(385,385,731,731),c(190,211,211,190),mute)
 arr(558,211,239)
 box(241,239,875,310,paste0(num(meta$runs)," sequencing runs"),paste0(">",v$raw_TB," TB of raw data"))
 stat(92,meta$countries,"countries or regions",teal)
 stat(177,meta$cities,"city labels",teal)
 stat(262,meta$environments,"environments",teal)
 arr(558,310,399)
 box(241,399,875,489,"Read quality control and human read removal","fastp and Bowtie2")
 arr(558,489,537)
 box(241,537,875,627,"Independent assembly by sample","metaSPAdes and MEGAHIT")
 stat(428,paste0(">",v$clean_reads_billion," billion"),"clean reads",navy)
 stat(566,paste0(">",v$assembled_contigs_billion," billion"),"assembled contigs",navy)
 arr(558,627,717)
 box(241,717,875,808,"Viral contig screening",
     paste0("geNomad score \u2265",v$genomad_score," and q < ",v$q_cutoff),fill="#D9EDEE",stroke="#B1CFD3",tc=teal)
 stat(744,paste0("\u2265",v$min_contig_kb," kb"),"contig length",teal)
 arr(558,808,891)
 txt(584,833,"Exclude predicted plasmids",a=0,col=mute)
 txt(584,862,"and proviruses",a=0,col=mute)
 box(241,891,875,958,"Genome quality assessment with CheckV",fill="#D9EDEE",stroke="#B1CFD3",tc=teal)
 seg(558,958,558,983,mute)
 seg(390,983,726,983,mute)
 arr(390,983,1011);arr(726,983,1011)
 box(241,1011,539,1119,"Complete, high or","medium quality")
 tile(577,1011,875,1119,"#FFF7E8","#D8BD96")
 txt(726,1033,"Undetermined quality",col=amber)
 txt(726,1065,"DeepVirFinder support",col=amber)
 txt(726,1096,paste0("\u2265",v$min_hallmarks," geNomad viral hallmark gene"),col=amber)
 txt(933,1033,"DeepVirFinder",a=0,col=amber)
 txt(933,1065,paste0("Score > ",v$dvf_score),a=0,col=amber)
 txt(933,1096,paste0("q < ",v$q_cutoff),a=0,col=amber)
 line(c(390,390,726,726),c(1119,1145,1145,1119),mute)
 arr(558,1145,1187)
 box(241,1187,875,1270,"Species-level vOTU clustering",paste(num(v$retained_contigs),"viral contigs"),teal,teal,"white","white")
 txt(933,1213,paste0("ANI \u2265",v$ANI,"%"),a=0,col=teal)
 txt(933,1244,paste0("AF \u2265",v$AF,"%"),a=0,col=teal)
 arr(558,1270,1354)
 box(241,1354,875,1415,"Evaluate evidence for each vOTU",fill="#DAEAE4",stroke="#ACCCC1",tc=pine)
 seg(558,1415,558,1433,mute)
 seg(344,1433,772,1433,mute)
 for(x in c(344,558,772))arr(x,1433,1458)
 for(x in c(344,558,772))tile(x-103,1458,x+103,1637,"white","#B8D0C6")
 # Schematic genomic alignments, gene arrows and taxonomy nodes, all native paths.
 for(j in 0:1){
  yy <- 1486+19*j
  seg(272,yy,416,yy,"#91B4B1",1.7)
  tile(c(279,329,370)+4*j,yy-4,c(318,362,403)+4*j,yy+4,teal)
 }
 for(i in 1:4){
  x <- 474+(i-1)*43
  polygon(x+c(0,26,35,26,0),c(1484,1484,1495,1506,1506),col=if(i==3)"#ABCBC3" else teal,border=NA)
 }
 xs <- c(702,734,768,800,841,776);ys <- c(1491,1510,1480,1506,1490,1515)
 seg(xs[c(1,1,2,2,3,3,4,4)],ys[c(1,1,2,2,3,3,4,4)],xs[c(2,3,3,6,4,5,5,6)],ys[c(2,3,3,6,4,5,5,6)],"#88B0A7",1.45)
 dot(xs,ys,5.8,c(pine,"#A3C4B8",pine,pine,"#A3C4B8","#A3C4B8"))
 txt(c(344,558,772),1542,c("Host homology","Viral hallmark genes","Viral taxonomy"),col=pine)
 txt(c(344,558,772),1578,c("BLASTN and rRNA","eggNOG, PHROG","vConTACT3"),col=mute)
 txt(c(344,558,772),1609,c("Cellular markers","and VOGDB","Taxonomic support"),col=mute)
 txt(933,1493,"Chromosomal hit",a=0,col=pine)
 txt(933,1530,paste0("Coverage \u2265",v$chromosome_coverage,"%"),a=0,col=mute)
 txt(933,1563,paste0("Identity \u2265",v$chromosome_identity,"%"),a=0,col=mute)
 line(c(344,344,772,772),c(1637,1663,1663,1637),mute)
 seg(558,1637,558,1663,mute);arr(558,1663,1691)
 box(241,1691,875,1750,"Integrate evidence and review conflicting assignments",fill="#DAEAE4",stroke="#ACCCC1",tc=pine)
 seg(558,1750,558,1777,mute);seg(344,1777,772,1777,mute)
 for(x in c(344,558,772))arr(x,1777,1802)
 box(241,1802,447,1892,"Retain","Viral evidence",pine,pine,"white","white")
 box(455,1802,661,1892,"Review","Conflicting calls","#FFF7E8","#D8BD96",amber,amber)
 box(669,1802,875,1892,"Exclude","Nonviral evidence","#F9EEEB","#DBC1BC","#924C45","#924C45")
 stat(1831,paste0(num(v$final_votus)," vOTUs"),"final catalogue",pine)
}
ticksx <- function(x,y,values){
 seg(x,y,x,y+7)
 txt(x,y+25,values)
}
ticksy <- function(x,y,values){
 seg(x-7,y,x,y)
 txt(x-13,y,values,a=1)
}
lengths_panel <- function(){
 panel(1191,24,"b")
 txt(1934,42,res$display[1],a=1)
 x <- function(z)1360+(z-log10(4.3))/(log10(3000)-log10(4.3))*570
 yy <- c(142,252,362,472)
 cols <- c("#BBC2C8","#A3C7B6","#7FAD99","#528879")
 for(i in 1:4){
   u <- log10(groups[[i]])
   k <- density(u,from=min(u),to=max(u),n=512)
   y <- yy[i]
   base <- y-15
   polygon(c(x(k$x),rev(x(k$x))),c(base-67*k$y/max(k$y),rep(base,length(k$x))),col=cols[i],border=NA)
   s <- x(boxplot.stats(u,coef=1.5,do.conf=FALSE,do.out=FALSE)$stats)
   seg(s[1],y,s[5],y)
   seg(s[c(1,5)],y-5,s[c(1,5)],y+5)
   tile(s[2],y-7.5,s[4],y+7.5,mix(cols[i],.67),rule,1.3)
   seg(s[3],y-7.5,s[3],y+7.5,ink,2.3)
 }
 line(c(1360,1360,1930),c(45,502,502))
 txt(1346,yy-12,c("Not determined","Medium quality","High quality","Complete"),a=1)
 at <- c(10,30,100,300,1000)
 ticksx(x(log10(at)),502,num(at))
 txt(1645,567,"Assembly length (kb)")
}
continent_panel <- function(){
 panel(1191,637,"c")
 X <- function(z)1300+z*616/4100
 Y <- function(z)1133-461*z/15700
 xx <- c(0,1000,2000,3000,4000)
 yy <- c(0,5000,10000,15000)
 seg(X(xx),Y(0),X(xx),Y(15700),grid,.95)
 seg(X(0),Y(yy),X(4100),Y(yy),grid,.95)
 for(g in names(acc)){
  k <- acc[[g]]
  polygon(c(X(k$N_sample),rev(X(k$N_sample))),c(Y(pmax(k$Min,0)),rev(Y(k$Max))),col=mix(cp[g],.20),border=NA)
 }
 for(g in names(acc)){
  k <- acc[[g]]
  line(X(k$N_sample),Y(k$N_ANI),cp[g],3)
 }
 line(c(X(0),X(0),X(4100)),c(Y(15700),Y(0),Y(0)))
 ticksx(X(xx),Y(0),num(xx))
 ticksy(X(0),Y(yy),num(yy))
 txt(1608,1197,"Sequencing runs")
 txt(1207,899,"Cumulative vOTUs",ang=90)
 # Place names near each curve. Separate the two short, close endpoints with leader lines.
 for(g in names(acc)){
   k <- acc[[g]]
   last <- nrow(k); x <- X(k$N_sample[last]); y <- Y(k$N_ANI[last])
   dot(x,y,4.2,cp[g])
   if(g=="Asia")txt(x-4,y-21,g,a=1)
   else if(g=="North America")txt(x+11,y+3,g,a=0)
   else if(g=="Africa"){
     line(c(x+4,x+19,x+36),c(y,y-18,y-18),cp[g],1.35)
     txt(x+44,y-18,g,a=0)
   }else if(g=="South America"){
     line(c(x+4,x+18,x+35),c(y,y+16,y+16),cp[g],1.35)
     txt(x+43,y+16,g,a=0)
   }else txt(x+13,y,g,a=0)
 }
}
richness_panel <- function(){
 panel(1191,1282,"d")
 txt(1934,1296,res$display[2],a=1)
 centers <- seq(1351,1876,length.out=6)
 Y <- function(z)1765-z*433/2180
 yl <- seq(0,2000,by=500)
 seg(1296,Y(yl),1931,Y(yl),grid,.95)
 set.seed(123)
 for(i in seq_along(by_cont)){
   g <- names(by_cont)[i]; vals <- by_cont[[g]]
   center <- centers[i]; col <- cp[g]
   k <- density(vals,from=min(vals),to=max(vals),n=512)
   polygon(c(center-13-34*k$y/max(k$y),rep(center-13,length(k$x))),c(Y(k$x),rev(Y(k$x))),col=mix(col,.71),border=NA)
   # All runs are separate editable vector points. Opaque tints avoid raster fallback.
   xp <- center+15+runif(length(vals),0,29)
   dot(xp,Y(vals),1.36,mix(col,.49))
   ss <- Y(boxplot.stats(vals,coef=1.5,do.conf=FALSE,do.out=FALSE)$stats)
   seg(center,ss[1],center,ss[5],rule,1.25)
   seg(center-5.5,ss[c(1,5)],center+5.5,ss[c(1,5)],rule,1.25)
   tile(center-7.8,ss[4],center+7.8,ss[2],"white",rule,1.4)
   seg(center-7.8,ss[3],center+7.8,ss[3],ink,2.2)
   seg(center,Y(0),center,Y(0)+6)
   txt(center+5,Y(0)+18,g,a=1,ang=45)
 }
 line(c(1296,1296,1931),c(Y(2180),Y(0),Y(0)))
 ticksy(1296,Y(yl),num(yl))
 txt(1207,1549,"Observed vOTUs per run",ang=90)
}
draw <- function(){
 par(mar=rep(0,4),xpd=NA,family="Arial",ps=18,xaxs="i",yaxs="i")
 plot.new();plot.window(xlim=c(0,W),ylim=c(H,0))
 workflow();lengths_panel();continent_panel();richness_panel()
}
output <- function(jpg=FALSE){
 if(jpg)jpeg(file.path(root,"FigS1_300dpi.jpg"),width=W/72,height=H/72,units="in",res=300,quality=98,type="cairo",pointsize=18,bg="white")
 else cairo_pdf(file.path(root,"FigS1.pdf"),width=W/72,height=H/72,family="Arial",pointsize=18,bg="white",fallback_resolution=300)
 on.exit(invisible(dev.off()))
 draw()
}
output()
if(!"--preview"%in%commandArgs(TRUE))output(TRUE)

