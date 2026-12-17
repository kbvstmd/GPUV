# Preview typography at the original canvas size, in PostScript points.
figure_text <- function(x,y,labels,adj,cex,family,font,col,srt=0,...) {
  lab <- as.character(labels)
  old_pt <- round(18*cex,2)
  sz <- if (font==2 && old_pt>=23) 32 else if(old_pt>=18) 22 else if(old_pt>=17) 20 else if(old_pt>=16) 18 else old_pt+2
  if (any(lab %in% c("Shannon index","Simpson index","Distance rank / total sample pairs","False positive rate","True positive rate","Genomes (count)","Genome size (kb)","Reference sequences","Carrier coordinate (kb)","Detection (%)","Number of vOTUs","Detection frequency (%)","Relative abundance (%)","Assembly length (kb)","Sequencing runs","Cumulative vOTUs","Observed vOTUs per run","Relative abundance","Absolute latitude (°)","Carrier vOTUs per run","Difference (percentage points)"))) sz <- 24
  if (srt==90 && length(lab)==1 && old_pt==18) sz <- 24
  # Rules for the most crowded labels in this figure
  if (length(lab)==1 && nchar(lab)==1 && font!=2 && y[1]<1200) sz<-19
  if(x[1]>1100 && y[1]>1230 && font==1) sz<-20
  if (y[1]>1700 && x[1]>1440 && adj[1]==0) sz<-19
  graphics::text(x,y,labels=lab,adj=adj,cex=sz/18,family=family,font=font,col=col,srt=srt,...)
}
# Figure 4 | DNA Virome
# Run Rscript Fig4.R, or source in RStudio from this directory.
# Uses only base R and grDevices. The optional Python helper reads the archived tree coordinates.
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
width_pt <- 1800
height_pt <- 1932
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

# The original iTOL leaf order was rearranged in the final vector plate.
# Retain its angular positions. Check the totals against all five iTOL tables.
rings <- read_data("Fig4a_ring_order")
tree <- read_data("Fig4a_paths")
small <- read_data("Fig4c_paths")
meta <- read_data("jumbo_tree/leaf_metadata")
meta$group <- ifelse(meta$source=="This study","Urban","Reference")
meta$kb <- meta$length_bp/1000
tab <- table(meta$group,meta$lifestyle)[c("Urban","Reference"),c("Temperate","Uncertain","Virulent")]
gc_p <- wilcox.test(gc_percent~group,data=meta,exact=FALSE)$p.value
life_test <- chisq.test(tab,correct=FALSE)
stopifnot(all(meta$kb>200),all(rowSums(tab)==c(99,288)),min(life_test$expected)>=5,
          gc_p<.0001,life_test$p.value<.0001,nrow(rings)==87735)
ringkeys <- lapply(1:5,function(i){
  f <- list.files(file.path(root,"data","TerL"),pattern=paste0("itol_0",i),full.names=TRUE)
  header <- readLines(f,n=13)
  key <- function(row) strsplit(header[row],"\t")[[1]][-1]
  cols <- key(11);names(cols) <- key(12)
  raw <- read.delim(f,skip=13,header=FALSE,quote="",comment.char="",stringsAsFactors=FALSE)
  if(i==1) {
    raw$V2[raw$V2=="#FFFFFF"] <- "#FDBD50"
    cols <- c(Urban="#2E7D32","INPHARED reference"="#FDBD50")
  }
  stopifnot(identical(sort(raw$V2),sort(rings$color[rings$ring==i])))
  cols
})
dark <- "#273943"
ringkey <- function(x,y,id,title,space=39){
  disc(x+12,y,12,dark)
  label(x+12,y,id,18,col="white")
  label(x+34,y,title,18,0,dark)
  line(c(x,x+249),rep(y+23,2),"#9DA9AF",1.15)
  key <- ringkeys[[id]]
  for(j in seq_along(key)){
    yy <- y+51+space*(j-1)
    rect(x+3,yy-8,x+19,yy+8,col=key[j],border=if(key[j]=="#FFFFFF")"#A9B5BD" else NA,lwd=1.3)
    label(x+32,yy,names(key)[j],18,0)
  }
}
tree_scale <- function(x,y,len,value){
  label(x,y,paste("Tree scale",value),18,0)
  a <- x+strwidth(paste("Tree scale",value),cex=22/18)+15
  line(c(a,a+len),rep(y,2),dark,1.4)
  for(b in c(a,a+len))line(rep(b,2),y+c(-5,5),dark,1.4)
}
big_tree <- function(){
  # Exact original distance units and 350-degree tree geometry.
  cx <- 1200;cy <- 597;sc <- 4.35
  xx <- cx+(tree$x-320.15664)*sc
  yy <- cy+(tree$y-140.96085)*sc
  # Draw independent, editable paths. Retain the leaf positions of zero-length tips.
  indices <- cumsum(c(TRUE,diff(tree$id)!=0|diff(tree$sub)!=0))
  starts <- which(!duplicated(indices))
  ends <- c(starts[-1]-1,nrow(tree))
  for(j in which(ends>starts)){
    idx <- starts[j]:ends[j]
    color <- tree$stroke[starts[j]]
    line(xx[idx],yy[idx],color,if(color=="#000000").47 else .73)
  }
  for(i in 1:5){
    r <- rings[rings$ring==i,]
    stopifnot(all(diff(r$angle)>0))
    value <- rle(r$color)
    # Adjacent same-color sectors form a single vector shape.
    boundaries <- c(r$angle[1]-median(diff(r$angle))/2,
                    (r$angle[-1]+r$angle[-nrow(r)])/2,tail(r$angle,1)+median(diff(r$angle))/2)
    ends <- boundaries[1+cumsum(value$lengths)]
    begins <- c(boundaries[1],head(ends,-1))
    rin <- (104.47844+(i-1)*5.1722)*sc
    rout <- rin+5.1722*sc
    for(j in seq_along(ends)){
      theta <- seq(begins[j],ends[j],length.out=max(2,ceiling((ends[j]-begins[j])/.48)+1))*pi/180
      polygon(cx+c(rin*cos(theta),rout*cos(rev(theta))),
              cy+c(rin*sin(theta),rout*sin(rev(theta))),
              border=NA,col=value$values[j])
    }
    # Match each numbered legend key to the centre of its physical track.
    x <- cx+(rin+rout)/2
    disc(x,cy-39,9.9,dark)
    label(x,cy-39,i,18,col="white")
    line(c(x,x),cy+c(-24,-3),"#506471",1.15)
  }
}
a_panel <- function(){
  panel(25,36,"a")
  big_tree()
  ringkey(55,166,1,"Source")
  ringkey(55,366,2,"Family",43)
  ringkey(347,595,4,"Lifestyle",35)
  ringkey(347,166,3,"Host class",37)
  ringkey(347,790,5,"Quality",37)
  tree_scale(57,989,6.20663*4.35,1)
}


# All three displays in panel b use the same 99 urban and 288 reference genomes.
gcol <- c(Urban="#BE565D",Reference="#687784")
lcol <- c(Temperate="#1B9E77",Uncertain="#999FA5",Virulent="#D95F02")
legend_key <- function(x,y,col,txt){
  boxfill(x,y-8,x+16,y+8,col)
  label(x+25,y,txt,18,0)
}
b_panel <- function(){
  panel(25,1214,"b")
  x <- function(k)108+(k-200)*.767
  y <- function(k)1845-k*6.7
  bw <- density(meta$kb)$bw
  # Same pooled count scale and per-group kernel bandwidths as the archived figure.
  den <- lapply(names(gcol),function(g){
    v <- meta$kb[meta$group==g]
    d <- density(v,adjust=.5,from=min(meta$kb),to=max(meta$kb),n=512)
    d$y <- d$y*nrow(meta)*bw
    d
  })
  for(i in 2:1){
    d <- den[[i]]
    polygon(x(c(d$x[1],d$x,tail(d$x,1))),y(c(0,d$y,0)),col=tint(gcol[i],.61),border=NA)
  }
  # Explicit intersection shading avoids alpha flattening in Illustrator.
  h <- pmin(den[[1]]$y,den[[2]]$y)
  polygon(x(c(min(meta$kb),den[[1]]$x,max(meta$kb))),y(c(0,h,0)),col="#B77D83",border=NA)
  for(i in 2:1)line(x(den[[i]]$x),y(den[[i]]$y),gcol[i],1.85)
  line(c(98,98,x(1468)),c(1253,1845,1845))
  yticks(98,y(seq(0,80,20)),seq(0,80,20))
  tk <- c(200,300,400,500,800,1100,1400)
  xticks(x(tk),1845,number(tk))
  label(558,1903,"Genome size (kb)")
  label(31,1552,"Genomes (count)",angle=90)
  legend_key(208,1276,tint(gcol["Urban"],.7),"Urban")
  legend_key(320,1276,tint(gcol["Reference"],.7),"Reference")
  # Shared frame, scale lengths, group names, bracket positions and text baselines.
  xmin <- 622;xmax <- 1004
  xo <- function(v) xmin+v*(xmax-xmin)
  xg <- function(v) xo((v-20)/55)
  rows <- c("Urban","Reference")
  inset <- function(title,top,marks,labels){
    ys <- top+c(52,103)
    label((xmin+xmax)/2,top,title,18)
    label(xmin-22,ys,rows,18,1)
    line(c(xmin,xmax),rep(top+132,2),rule,1.3)
    xticks(marks,top+132,labels)
    line(xmax+c(14,23,23,14),ys[c(1,1,2,2)],rule,1.6)
    label(xmax+52,mean(ys)+4,"****",18)
    ys
  }
  gy <- inset("GC content (%)",1268,xg(seq(20,70,10)),seq(20,70,10))
  stopifnot(min(meta$gc_percent)>=20,max(meta$gc_percent)<75)
  set.seed(317)
  for(i in 1:2){
    g <- rows[i];v <- meta$gc_percent[meta$group==g]
    gpos <- gy[i]
    q <- quantile(v,c(.25,.5,.75))
    wh <- range(v[v>=q[1]-1.5*IQR(v)&v<=q[3]+1.5*IQR(v)])
    line(xg(wh),rep(gpos,2),gcol[g],1.8)
    for(h in wh)line(rep(xg(h),2),gpos+c(-6,6),gcol[g],1.8)
    rect(xg(q[1]),gpos-13,xg(q[3]),gpos+13,col=tint(gcol[g],.11),border=NA)
    disc(xg(v),runif(length(v),gpos-10,gpos+10),1.95,tint(gcol[g],.76))
    rect(xg(q[1]),gpos-13,xg(q[3]),gpos+13,col=NA,border=gcol[g],lwd=2.2)
    line(rep(xg(q[2]),2),gpos+c(-13,13),gcol[g],2.9)
  }
  ly <- inset("Lifestyle",1495,xo(0:4/4),paste0(0:4*25,"%"))
  for(i in 1:2){
    cu <- c(0,cumsum(tab[i,]))/sum(tab[i,])
    boxfill(xo(cu[-4]),ly[i]-13,xo(cu[-1]),ly[i]+13,lcol)
    for(v in cu[2:3])line(rep(xo(v),2),ly[i]+c(-13,13),"white",1.25)
  }
  total <- sum(strwidth(names(lcol),cex=22/18))+3*25
  gap <- (xmax-xmin-total)/2
  xp <- xmin
  for(nm in names(lcol)){
    legend_key(xp,1701,lcol[nm],nm)
    xp <- xp+strwidth(nm,cex=22/18)+25+gap
  }
}


c_panel <- function(){
  panel(1127,1214,"c")
  s <- 3.15; x <- function(v) 1168+s*v;y <- function(v)1191+s*v
  for(id in unique(small$id)){
   d <- small[small$id==id,]
   color <- d$stroke[1]
   if(d$fill[1]!="none"){
     polygon(x(d$x),y(d$y),col=d$fill[1],border=NA)
   } else if(nrow(d)>1){
     line(x(d$x),y(d$y),color,if(color=="#BDBDBD").82 else d$weight[1]*s)
   }
  }
  tree_scale(x(125),y(21),8.37*s,10)
  tag <- function(u,v,txt,ang=0,align=0) label(x(u),y(v),txt,18,align,angle=ang)
  leader <- function(xx,yy,col="#74838C") line(x(xx),y(yy),col,1.05)
  tag(5,21,"Chimalliviridae")
  tag(6,145,"Straboviridae",15)
  tag(-4,171,"Kyanoviridae")
  tag(109,125,"Jeanschmidtviridae")
  leader(c(119,144,149),c(95,74,74),"#984EA3")
  tag(151,74,"Multi-host clade")
  leader(c(153,167,174),c(174,164,164),"#C95253")
  tag(194,152,"Alphaproteobacteria",0,1)
  tag(194,160,"host-specific clade",0,1)
  leader(c(86,94,97),c(182,193,193),"#D97414")
  tag(99,193,"Bacteroidia")
  tag(99,201,"host-specific clade")
  leader(c(58.9,58.9,72),c(186,205,210),"#377EB8")
  tag(74,210,"Unknown clade")
  leader(c(47,44,39),c(203,211,211),"#AF8726")
  tag(48,217,"Gammaproteobacteria",0,1)
  tag(48,225,"host-specific clade",0,1)
}
plot_all <- function(){
 par(mar=rep(0,4),xaxs="i",yaxs="i",family=family,ps=body_size,xpd=NA)
 plot.new()
 plot.window(xlim=c(0,width_pt),ylim=c(height_pt,0))
 a_panel();b_panel();c_panel()
}
cairo_pdf(file.path(root,"Fig4.pdf"),width=width_pt/72,height=height_pt/72,
 family=family,pointsize=18,bg="transparent")
plot_all()
invisible(dev.off())
if(!("--draft" %in% commandArgs(TRUE))){
 jpeg(file.path(root,"Fig4_300dpi.jpg"),width=width_pt/72,height=height_pt/72,
     units="in",res=300,quality=98,type="cairo",pointsize=18,bg="white")
 plot_all()
 invisible(dev.off())
}

