# Preview typography at the original canvas size, in PostScript points.
figure_text <- function(x,y,labels,adj,cex,family,font,col,srt=0,...) {
  lab <- as.character(labels)
  old_pt <- round(18*cex,2)
  sz <- if (font==2 && old_pt>=23) 32 else if(old_pt>=18) 22 else if(old_pt>=17) 20 else if(old_pt>=16) 18 else old_pt+2
  if (any(lab %in% c("Shannon index","Simpson index","Distance rank / total sample pairs","False positive rate","True positive rate","Genomes (count)","Genome size (kb)","Reference sequences","Carrier coordinate (kb)","Detection (%)","Number of vOTUs","Detection frequency (%)","Relative abundance (%)","Assembly length (kb)","Sequencing runs","Cumulative vOTUs","Observed vOTUs per run","Relative abundance","Absolute latitude (°)","Carrier vOTUs per run","Difference (percentage points)"))) sz <- 24
  if (srt==90 && length(lab)==1 && old_pt==18) sz <- 24
  # Rules for the most crowded labels in this figure
  if (srt==90 && length(lab)>10) sz<-18
  if (old_pt==17) sz<-18
  if (length(lab)>10 && srt==0) sz<-20
  if (y[1]<1150 && x[1]>950 && font==1) sz<-min(20,sz)
  if (y[1]<1150 && x[1]<950 && font==1 && length(lab)>1) sz<-20
  graphics::text(x,y,labels=lab,adj=adj,cex=sz/18,family=family,font=font,col=col,srt=srt,...)
}
# Figure 5 | DNA Virome
# Run Rscript Fig5.R, or source in RStudio from this directory.
# Uses only base R and grDevices. The optional Python helper reads the archived vector artwork for panels b and c.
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
width_pt <- 2004
height_pt <- 2352
left_pad <- 62
common_left <- 125
body_size <- 18
letter_size <- 24
family <- "Arial"
ink <- "#263648"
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


blue <- "#267596";teal <- "#218B7E";red <- "#C44C46";gold <- "#D5A14C"
gray <- "#9DA7B1";pale <- "#D8DDE1"
palette_a <- c(blue,"#46A4AD","#7BB2A0","#A4C37E","#AAB1B8","#93B7D5","#91A3C0",
  "#C1AFD2",red,gold,"#BA9A7E","#9DCAC4","#D39D9E","#C2B894","#818E99","#AE9D87","#B8C4BD")
cl <- read_data("Panel_A_ARG_class_summary")
cl$label <- ifelse(cl$ARG_class=="triclosan","triclosan*",cl$ARG_class)
env <- read_data("Figure4_environment")
env <- env[order(-env$prevalence),]
coverage <- read_data("Fig_5d_host_assignment")
sec <- read_data("Figure3_ring_sectors")
marks <- read_data("Figure3_numbered_host_evidence")
loc <- read_data("Panel_F_displayed_locations")
audit <- read_data("Location_geography_audit")
hm <- read_data("Panel_F_heatmap_percent")
stopifnot(nrow(env)==13,nrow(cl)==17,sum(cl$n_references)==446,
 sum(cl$n_loci)==452,sum(sec$n)==333,nrow(marks)==15, nrow(loc)==79,
 sum(loc$n_biosamples)==5939, sum(env$n)==6994,sum(env$positive)==2607,
 all(abs(env$positive/env$n-env$prevalence)<1e-9),
 identical(hm$ARG_class,cl$ARG_class),setequal(names(hm)[-1],loc$city_key))
key <- function(x,y,col,txt){
 boxfill(x,y-7.5,x+18,y+7.5,col)
 label(x+27,y,txt,18,0)
}
keys <- function(x,y,cols,labs,gap=32){
 w <- strwidth(labs,cex=22/18)+27
 start <- x-(sum(w)+gap*(length(w)-1))/2
 for(i in seq_along(labs)){
  key(start,y,cols[i],labs[i])
  start <- start+w[i]+gap
 }
}
a_panel <- function(){
 panel(25,34,"a")
 y <- seq(76,474,length.out=17)
 x <- function(v)259+v*3.17
 boxfill(x(0),y-7.9,x(cl$n_references),y+7.9,palette_a)
 label(247,y,cl$label,18,1)
 label(x(cl$n_references)+10,y,sprintf("%d (%.1f%%)",cl$n_references,cl$percent_of_446),18,0)
 line(c(259,259,908),c(59,493,493))
 xticks(x(seq(0,150,50)),493,seq(0,150,50))
 label(583,556,"Reference sequences")
}
# Preserve the supplied drawing of each of the two existing tracks.
# The tables contain only artwork coordinates, expressed in PDF points.
tracks <- function(k){
 b <- k=="b"
 top <- if(b)0 else 599
 start <- if(b)1030 else 98
 x0 <- if(b)25.52835 else 29.61101
 x <- function(v)start+3.20*(v-x0)
 upper <- if(b)68.32672 else 60.621
 lower <- if(b)145.155 else 141.425
 y <- function(v) top+152+(v-upper)*3.18
 if(b)panel(976,34,"b") else panel(25,633,"c")
 art <- read_data(paste0(k,"_artwork"))
 for(s in split(art,art$shape)){
   polygon(x(s$x),y(s$y),col=s$color[1],border=if(s$shape[1]==0)NA else "white",lwd=.58)
 }
 right <- start+3.20*247.524
 line(c(start,right),top+c(222,222))
 tk <- seq(0,100,25)
 xticks(start+(right-start)*tk/if(b)100 else 112,top+222,tk)
 bottom <- top+462
 line(c(start,right),rep(bottom,2))
 if(b){
   xticks(x(c(52.185,128.346,204.508)),bottom,c(31,33,35))
   xx <- c(80,110,202)
   label(x(xx),top+85,c("mcp","parA/B","pacA/B"))
   segments(x(xx),top+104,x(c(90,98,193)),top+145,col=gray,lwd=1.6)
   label(x(c(62.5,132,176.8,227)),y(lower)-36,
        c("repA","IS1380-like","IS5-like","blaCTX-M-55"),18,angle=22)
   keys((start+right)/2,top+556,c(blue,teal,gold,red),c("Phage","Plasmid","IS","ARG"))
 }else{
   xticks(x(c(52.113,108.369,164.624,220.88,277.135)),bottom,seq(83,91,2))
   label(x(226),top+83,"dfrA50-like",col=red)
   line(rep(x(226),2),top+c(102,143),red,1.2)
   px <- c(48,108,136,178,220,253)
   yy <- top+c(351,302,351,302,351,302)
   label(x(px),yy,c("RNR large","RNR small","Hydrolase","Thy synthase","dfrA50-like","DNA pol exo"))
   segments(x(px),yy+16,x(c(70,121,153,185,219,266)),y(lower)-7,col=gray,lwd=1.45)
   keys((start+right)/2,top+551,c(blue,teal,red),
        c("Structural / lysis","Nucleotide metabolism","DHFR"))
 }
 label((start+right)/2,top+515,"Carrier coordinate (kb)")
}


d_panel <- function(){
 panel(976,633,"d")
 cx <- 1334;cy <- 873
 cols <- c("#226391","#289082","#72AC56","#CEA13F","#A7ADB6","#A88ABA","#7F9FAF",
           "#C590A9","#B2BB74","#7995C5","#D8DDE1")
 ph <- unique(sec$phylum)
 counts <- vapply(ph,function(z)sum(sec$n[sec$phylum==z]),0)
 ends <- cumsum(counts)*360/sum(counts)
 begins <- c(0,head(ends,-1))
 end <- cumsum(sec$n)*360/sum(sec$n);begin <- c(0,head(end,-1))
 arc <- function(a,b,r1,r2,color,w){
   theta <- seq(a,b,length.out=max(4,ceiling((b-a)*1.5)))*pi/180
   polygon(cx+c(r1*sin(theta),r2*sin(rev(theta))),cy-c(r1*cos(theta),r2*cos(rev(theta))),
           col=color,border="white",lwd=w)
 }
 for(i in seq_along(ph)){
   arc(begins[i],ends[i],161,193,cols[i],1.2)
   ii <- which(sec$phylum==ph[i])
   for(j in seq_along(ii)){
     k <- ii[j];arc(begin[k],end[k],196,220,tint(cols[i],.88-.13*((j-1)%%5)),.76)
   }
   if(i<=3){
     mid <- (begins[i]+ends[i])/2
     ang <- (-mid+90)%%180-90
     label(cx+177*sin(mid*pi/180),cy-177*cos(mid*pi/180),ph[i],17,col="white",angle=ang)
   }
 }
 ids <- match(paste(marks$p,marks$f),paste(sec$phylum,sec$family))
 stopifnot(!anyNA(ids))
 mid <- (begin+end)*pi/360
 for(side in c(-1,1)){
   sel <- unique(ids[sign(sin(mid[ids]))==side])
   sel <- sel[order(-cos(mid[sel]))]
   yy <- seq(cy-179,cy+179,length.out=length(sel))
   for(i in seq_along(sel)){
     j <- sel[i]
     m <- marks[ids==j,]
     x <- cx+side*266
     line(c(cx+221*sin(mid[j]),cx+side*242,x-side*16),
          c(cy-221*cos(mid[j]),yy[i],yy[i]),"#A5B4C1",1)
     if(sec$family[j] %in% c("Clostridiaceae","Enterobacteriaceae","Burkholderiaceae")){
       label(x-12,yy[i]-26,sprintf("%s %.1f%%",sec$family[j],sec$percentage[j]),17,0)
     }
     xx <- x+side*33*(seq_len(nrow(m))-1)
     disc(xx,rep(yy[i],nrow(m)),14,ifelse(m$group=="human",red,blue))
     label(xx,yy[i],m$number,17,col="white")
   }
 }
 label(cx,cy-64,"Host assignment")
 ratio <- coverage$assigned/coverage$total
 yy <- cy+c(-22,10)
 label(cx-86,yy,c("ARG+","ARG-"),17,1)
 boxfill(cx-78,yy-10,cx+76,yy+10,pale)
 boxfill(cx-78,yy-10,cx-78+154*ratio,yy+10,blue)
 label(cx+84,yy,sprintf("%.1f%%",100*ratio),17,0)
 pv <- coverage$fisher_two_sided_p[1]
 expo <- floor(log10(pv))
 s <- sprintf("P = %.2f \u00d7 10",pv/10^expo)
 base <- cx+strwidth(s,cex=20/18)/2-13
 label(base,cy+53,s,18,1)
 label(base+1,cy+46,expo,13,0)
 keys(1220,1150,c(blue,pale),c("Host assigned","Unassigned"),gap=35)
 label(1410,1150,"ARG+ / ARG-: detected / not detected",18,0)
}


e_panel <- function(){
 panel(25,1210,"e")
 # Keep only the 13 habitat names on the x axis. Counts remain in the input table.
 left <- common_left;right <- 1870
 x <- left+(seq_len(nrow(env))-.5)*(right-left)/nrow(env)
 y <- function(v)1492-2.26*v
 for(v in seq(0,100,25))line(c(left,right),rep(y(v),2),"#E0E6E9",1)
 line(c(left,left,right),c(1258,1502,1502))
 yticks(left,y(seq(0,100,25)),seq(0,100,25))
 label(44,1379,"Detection (%)",angle=90)
 segments(x,1502,x,1508,col=rule,lwd=1.5)
 label(x,1531,env$name,18)
 segments(x-12,y(100*env$wilson_low),x-12,y(100*env$wilson_high),col=gray,lwd=2.6)
 disc(x-12,y(100*env$prevalence),7.4,blue)
 diamond <- function(x,y)polygon(x+c(-9.6,0,9.6,0),y+c(0,-9.6,0,9.6),col=gold,border=NA)
 for(i in seq_along(x))diamond(x[i]+12,y(100*env$project_equal_prevalence[i]))
 disc(825,1217,7.4,blue)
 label(845,1217,"Run-weighted",18,0)
 diamond(1034,1217)
 label(1054,1217,"Project-equal",18,0)
}
f_panel <- function(){
 panel(25,1601,"f")
 dx <- 20.4;dy <- 27
 start <- common_left;top <- 1701
 x <- function(j)start+j*dx
 y <- function(i)top+i*dy
 mat <- as.matrix(hm[,loc$city_key])
 colors <- colorRampPalette(c("#FCFCFA","#D7E8E8","#86BBBD","#337F91","#164965"))(256)
 for(i in seq_len(nrow(mat))){
    fills <- colors[pmin(256,1+floor(2.56*mat[i,]))]
    fills[is.na(fills)] <- "#C7C7C7"
    rect(x(0:78),y(i-1),x(1:79),y(i),col=fills,border="white",lwd=.55)
 }
 label(start-13,y(1:17-.5),cl$label,18,1)
 flag <- audit$city_key[tolower(audit$special_geography_flag)=="true"]
 places <- paste0(sub("^.* \\| ","",loc$city_key),ifelse(loc$city_key %in% flag,"*",""),
                  " [",loc$country_code,"]")
 label(x(1:79-.5),y(17)+10,places,16,1,angle=90)
 regions <- c("China","Africa","Latin America","Middle East","India","Other Asia","Oceania","Europe/North America")
 short <- c("CN","AF","LA","ME","IN","AS","OC","EU/NA")
 regcol <- c("#BD524F","#AB792C","#398771","#905795","#C56430","#427F9F","#649247","#717D91")
 boxfill(start,top-31,x(79),top-12,gold)
 for(i in seq_along(regions)){
   idx <- which(loc$region==regions[i])
   stopifnot(all(diff(idx)==1))
   label(x(mean(idx)-.5),top-51,short[i],18,col=regcol[i])
   if(i!=1)line(rep(x(min(idx)-1),2),c(top,y(17)),"#A4AFB5",1.2)
 }
 # Preserve the highlighted row in the supplied final plate.
 sel <- which(loc$region=="China");i <- match("phenicol",cl$ARG_class)
 rect(x(min(sel)-1),y(i-1),x(max(sel)),y(i),border="#C8782B",lwd=2.3)
 label(x(max(sel)-.5),y(i-.5),"\u2020",18,col="#7A3700")
 # Match the heatmap left edge to panel e. Keep the full color scale within e's right edge.
 lx <- x(79)+36
 ly <- y(8.5)
 leg <- seq(ly+158,ly-158,length.out=129)
 boxfill(lx,leg[-129]+.4,lx+21,leg[-1]-.4,colors[seq(1,256,length.out=128)])
 rect(lx,min(leg),lx+21,max(leg),border=rule,lwd=1.2)
 sel <- leg[c(1,65,129)]
 segments(lx+21,sel,lx+27,sel,col=rule,lwd=1.5)
 label(lx+33,sel,c(0,50,100),18,0)
 label(lx+88,ly,"Detection (%)",18,angle=90)
}
draw <- function(){
 par(mar=rep(0,4),xaxs="i",yaxs="i",family=family,ps=body_size,xpd=NA)
 plot.new()
 plot.window(xlim=c(-left_pad,width_pt-left_pad),ylim=c(height_pt,0))
 a_panel();tracks("b");tracks("c");d_panel();e_panel();f_panel()
}
cairo_pdf(file.path(root,"Fig5.pdf"),width=width_pt/72,height=height_pt/72,
 family=family,pointsize=18,bg="transparent")
draw()
invisible(dev.off())
if(!("--draft" %in% commandArgs(TRUE))){
 jpeg(file.path(root,"Fig5_300dpi.jpg"),width=width_pt/72,height=height_pt/72,
     units="in",res=300,quality=98,type="cairo",pointsize=18,bg="white")
 draw()
 invisible(dev.off())
}

