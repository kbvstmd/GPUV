uniform_pt <- 27.457402  # target 5.5 pt at 451.900 pt Word width
# Preview typography at the original canvas size, in PostScript points.
figure_text <- function(x,y,labels,adj,cex,family,font,col,srt=0,...) {
  lab <- as.character(labels)
  old_pt <- round(18*cex,2)
  sz <- uniform_pt
  if (font==2 && old_pt>=23) sz <- uniform_pt*32/22
  if (old_pt<=13) sz <- uniform_pt*0.74
  # Specific constraints for densely spaced and rotated labels.
  if(y[1]>700 && y[1]<1350 && font==1 && x[1]<1100)sz<-if(old_pt<17)20 else 23.5
  if (y[1]<630 && font==1 && adj[1]==1 && x[1]<870) sz<-22.5
  if (y[1]<630 && font==1 && adj[1]==1 && x[1]>1100 && x[1]<1400) sz<-22.5
  if (x[1]>1080 && y[1]>=1220 && y[1]<1360 && font==1) sz<-24
  if (srt==90 && y[1]==1749)sz<-22
  if(y[1]>700 && y[1]<1350 && font==1 && x[1]<215)sz<-22.5
  graphics::text(x,y,labels=lab,adj=adj,cex=sz/18,family=family,font=font,col=col,srt=srt,...)
}
# Figure 6 | DNA Virome
# Run Rscript Fig6.R, or source in RStudio from this directory.
# Uses only base R and grDevices. All panels use the archived plotting tables.
# All positions and text sizes are in PostScript points; use Arial installed locally.
if (.Platform$OS.type=="windows" && !l10n_info()[["UTF-8"]]) {
  invisible(Sys.setlocale("LC_CTYPE","English_United States.utf8"))
}
args <- commandArgs(FALSE)
script <- sub("^--file=", "", grep("^--file=", args, value = TRUE))
root <- if (length(script)) dirname(script[1]) else "."
options(scipen = 999)
read_data <- function(name) {
  read.delim(file.path(root, "data", paste0(name, ".tsv")), quote = '"', comment.char = "",
             fileEncoding = "UTF-8", stringsAsFactors = FALSE, check.names = FALSE)
}
width_pt <- 2256
height_pt <- 2148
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

# Input data are archived plotting tables. No sequences, alignments, or new trees are generated.
families <- c("Papillomaviridae","Orthoherpesviridae","Parvoviridae","Poxviridae","Polyomaviridae")
endpoints <- c(families,"Human_reference")
envs <- c("Air","Hospital","Transportation","Indoor","Outdoor","Indoor air","Freshwater",
          "Sludge","Biofilm","Bioreactor","Coast","Soil","WWTP")
groups <- c("Hospital","Built","Other")
familytab <- read_data("A_family_counts")
den <- read_data("A_denominators")
global <- read_data("B_global_detection_project_bootstrap")
ct <- subset(read_data("C_environment_two_part_summary"),endpoint=="Human_reference")
ct <- ct[order(-ct$prevalence,match(ct$environment,envs)),]
det <- read_data("sample_detection_endpoints")
ab <- read_data("sample_abundance_endpoints")
dt <- read_data("D_CMH_full_statistics")
dt$positive_only_annotation[is.na(dt$positive_only_annotation)] <- ""
e_map <- read_data("E_L1_mapping_all66")
e_vals <- read_data("E_L1_prevalence_and_abundance")
e_nodes <- read_data("L1_nodes")
e_nodes$leaf <- as.logical(e_nodes$leaf)
stopifnot(sum(familytab$QC_kept_n)==149,sum(familytab$human_reference_n)==41,
          sum(familytab$quantified_n)==114,all(global$n_samples==9520),
          sum(ct$n_positive)==475,sum(ct$n_samples)==9520,nrow(ct)==13,
          identical(det$environment,ab$environment),sum(det$environment %in% envs)==9520,
          nrow(dt)==78,nrow(e_map)==66,nrow(e_vals)==198,sum(e_nodes$leaf)==66,
          sum(is.na(e_vals$percentage))==39)
red <- "#A60000";pale <- "#DCA3A3"
fc <- c(Orthoherpesviridae="#6C6698",Polyomaviridae="#7CAB97",Parvoviridae="#00A1C9",
        Papillomaviridae="#DE9045",Poxviridae="#354E57",Human_reference="#303B45")
ec <- setNames(c("#1F4E79","#005B5C","#990000","#DAA520","#228B22","#708090","#4B0082",
                 "#CC5500","#4682B4","#6B8E23","#800020","#36454F","#40BFAF"),envs)
pal <- colorRampPalette(c("white","#F8C8B7","#D6604D","#990000"))(201)
pretty_name <- function(s) sub("Human_reference","Human reference",s,fixed=TRUE)
key <- function(x,y,col,name,size=18) {
  rect(x,y-7.5,x+15,y+7.5,col=col,border=if(col=="#FFFFFF")"#A7AFB5" else NA,lwd=1.25)
  label(x+23,y,name,size,0)
}
sector <- function(x,y,r0,r1,t1,t2,col) {
  t <- seq(t1,t2,length.out=max(4,ceiling(abs(t2-t1)*95)))
  polygon(x+c(r0*cos(t),r1*cos(rev(t))),y-c(r0*sin(t),r1*sin(rev(t))),col=col,border=NA)
}
scale_key <- function(x,y0,y1,high,values) {
  lev <- seq(y1,y0,length.out=202)
  boxfill(x,lev[-202]+.45,x+15,lev[-1]-.45,pal)
  rect(x,y0,x+15,y1,border="#B7B9BB",lwd=.7)
  label(x+7,y0-25,"%")
  yy <- y1-values/high*(y1-y0)
  label(x+24,yy,as.character(values),18,0)
}
a_panel <- function(){
 panel(26,38,"a")
 q <- familytab[match(families,familytab$family),]
 y <- 91+(0:4)*57
 x <- function(v)215+v*4.85
 for(v in seq(20,80,20))line(rep(x(v),2),c(62,349),light,1)
 label(203,y,families,18,1)
 boxfill(x(0),y-16,x(q$QC_kept_n),y+16,pale)
 z <- q$human_reference_n>0
 boxfill(x(0),y[z]-16,x(q$human_reference_n[z]),y[z]+16,red)
 label(x(q$QC_kept_n)+9,y,q$QC_kept_n,18,0)
 line(c(x(0),x(0),x(85)),c(62,349,349))
 xticks(x(seq(0,80,20)),349,seq(0,80,20))
 label(417,410,"Number of vOTUs")
 for(i in 1:2){
   xx <- c(193,484)[i];yy <- 536
   frac <- den$numerator[i]/den$denominator[i]
   end <- pi/2+2*pi*frac
   sector(xx,yy,68,97,pi/2,end,red)
   sector(xx,yy,68,97,end,pi*2.5,c("#E6E8EA",pale)[i])
   label(xx,yy-12,sprintf("%.2f%%",100*frac))
   label(xx,yy+16,paste(number(den$numerator[i]),"/",number(den$denominator[i])),18)
 }
}
b_panel <- function(){
 panel(675,38,"b")
 ord <- c("Orthoherpesviridae","Parvoviridae","Poxviridae","Papillomaviridae","Polyomaviridae","Human_reference")
 q <- global[match(ord,global$endpoint),]
 y <- seq(112,518,length.out=6); x <- function(v)868+v*8.62
 for(v in c(10,20,30))line(rep(x(v),2),c(66,561),light,1.1)
 label(855,y,pretty_name(ord),18,1)
 boxfill(x(0),y-18,x(q$prevalence*100),y+18,tint(fc[ord],.84))
 low <- x(q$CI_low*100);high <- x(q$CI_high*100)
 segments(low,y,high,y,lwd=2,col=ink)
 for(v in list(low,high))segments(v,y-7,v,y+7,col=ink,lwd=1.5)
 disc(x(q$prevalence*100),y,4.6,fc[ord],ink)
 label(1348,y,sprintf("%s (%.2f%%)",number(q$n_positive),q$prevalence*100),18,1)
 line(c(694,1348),rep(mean(y[5:6]),2),"#B8BFC5",1.15,"44")
 line(c(x(0),x(39)),c(561,561))
 xticks(x(seq(0,30,10)),561,seq(0,30,10))
 label(1035,625,"Detection frequency (%)")
}
c_panel <- function(){
 panel(1394,38,"c")
 y <- seq(85,530,length.out=13)
 x <- function(p)1578+(if(with_counts)6.28 else 7.85)*p
 boxx <- function(v)if(with_counts)2077+68*v else 2058+77*v
 for(v in seq(0,30,10))line(rep(x(v),2),c(64,561),light,1)
 for(v in -2:2)line(rep(boxx(v),2),c(64,561),light,1)
 label(1561,y,ct$environment,18,1)
 segments(x(ct$CI_low*100),y,x(ct$CI_high*100),y,col=ec[ct$environment],lwd=2.45)
 disc(x(ct$prevalence*100),y,5.5,ec[ct$environment])
 line(x(c(-1,30)),rep(561,2))
 xticks(x(seq(0,30,10)),561,seq(0,30,10))
 label(mean(x(c(0,30))),625,"Detection (%)")
 line(boxx(c(-2.1,2.1)),rep(561,2))
 xticks(boxx(-2:2),561,c("0.01","0.1","1","10","100"),17)
 label(boxx(0),625,"Relative abundance (%)")
 # Show the archived count column only in the optional version.
 if(with_counts)label(1903,y,paste0(ct$n_positive,"/",number(ct$n_samples)),17,1)
 set.seed(20261016)
 for(i in seq_along(y)){
   nm <- ct$environment[i]
   z <- ab$Human_reference[det$environment==nm & det$Human_reference]
   stopifnot(length(z)==ct$n_positive[i],all(z>0))
   if(!length(z)){label(boxx(0),y[i],"NA",18,col="#888E93");next}
   v <- log10(100*z)
   cy <- y[i]
   if(length(z)>=3){
     h <- boxplot.stats(v)$stats
     bx <- boxx(h)
     for(k in c(1,4))line(bx[c(k,k+1)],rep(cy,2),"#545960",1.25,"53")
     for(k in c(1,5))line(rep(bx[k],2),cy+c(-5,5),"#545960",1.3)
     rect(bx[2],cy-7.5,bx[4],cy+7.5,col="white",border=NA)
     jy <- cy+runif(length(v),-9,9)
     disc(boxx(v),jy,2.25,tint(ec[nm],.32))
     rect(bx[2],cy-7.5,bx[4],cy+7.5,col=NA,border="#4C5258",lwd=1.55)
     line(rep(bx[3],2),cy+c(-7.5,7.5),ink,2.3)
   }else{
     disc(boxx(v),cy+runif(length(v),-7,7),2.5,tint(ec[nm],.38))
     polygon(boxx(median(v))+c(-5,0,5,0),cy+c(0,-5,0,5),col=ink,border=NA)
   }
 }
}


d_panel <- function(){
 panel(26,704,"d")
 x <- 216;top <- 787;dx <- 58.7;dy <- 64
 label(x-16,top-24,"N",18,1)
 for(j in 1:13){
   xx <- x+(j-.5)*dx
   label(xx,top-24,as.character(sum(det$environment==envs[j])),18)
   label(xx+5,top+6*dy+15,envs[j],18,1,angle=55)
   for(i in seq_len(6)){
     q <- dt[dt$environment==envs[j]&dt$endpoint==endpoints[i],]
     stopifnot(nrow(q)==1)
     pct <- q$prevalence*100
     mark <- q$positive_only_annotation
     col <- if(pct>32)"white"else ink
     yy <- top+(i-.5)*dy
     rect(xx-dx/2,yy-dy/2,xx+dx/2,yy+dy/2,col=pal[1+round(min(50,pct)/50*200)],
          border="white",lwd=1.2)
     label(xx,yy-8,sprintf("%.1f",pct),18,col=col)
     if(nzchar(mark))label(xx,yy+15,mark,if(mark=="nt")15 else 17,
        col=if(mark=="nt"&&pct<=32)"#7F858A" else col)
   }
 }
 label(x-11,top+(1:6-.5)*dy,pretty_name(endpoints),18,1)
 line(c(x,x+13*dx),rep(top+5*dy,2),"#70777D",1.3)
 scale_key(998,top+8,top+dy*6-8,50,seq(0,50,10))
}
e_panel <- function(){
 panel(26,1350,"e")
 tr <- e_nodes
 t <- tr[tr$leaf,]
 map <- e_map[match(t$label,e_map$tree_label),]
 stopifnot(!anyNA(map$tree_label))
 n <- nrow(t)
 left <- 147;dx <- 29.66
 x <- function(k)left+dx*(n+.5-k)
 y <- function(z)1408+z*318/max(tr$depth)
 for(i in which(tr$parent>0)){
   par_id <- match(tr$parent[i],tr$id)
   green <- tr$leaf[i] && map$identity_percent[match(tr$label[i],map$tree_label)]<90
   line(rep(x(tr$y[i]),2),y(tr$depth[c(par_id,i)]),if(green)"#32A59F" else "#46515A",1.45)
 }
 for(i in which(!tr$leaf)){
   ch <- tr[tr$parent==tr$id[i],]
   if(nrow(ch)>1)line(range(x(ch$y)),rep(y(tr$depth[i]),2),"#46515A",1.45)
 }
 host <- c(Human="#FF9B17",Canis="#1CA087",Rattus="#8F84BD")
 for(i in seq_len(n)){
   tx <- x(t$y[i]);ty <- y(t$depth[i])
   line(c(tx,tx),c(ty,1738),"#BFC7CC",.95,"23")
   name <- paste(map$row_id[i],sub("_Subtype$","",map$reference_type[i]))
   label(tx,1749,name,18,1,col=if(map$identity_percent[i]<90)"#138680" else ink,angle=90)
   boxfill(tx-dx/2,1913,tx+dx/2,1932,host[map$reference_host[i]])
   for(j in 1:3){
     v <- e_vals$percentage[e_vals$row_id==map$row_id[i]&e_vals$group==groups[j]]
     stopifnot(length(v)==1)
     col <- if(is.na(v))"#DADADA" else pal[1+round(v/5*200)]
     yy <- 1945+(j-1)*41
     rect(tx-dx/2,yy,tx+dx/2,yy+41,col=col,border="white",lwd=.85)
   }
 }
 label(left-16,1922,"Ref. host",18,1)
 label(left-16,1965+(0:2)*41,groups,18,1)
 scale_key(2142,1945,2068,5,c(0,2.5,5))
 top <- 1453;bot <- top+335/max(tr$depth)
 line(rep(2150,2),c(top,bot),rule,1.65)
 for(v in c(top,bot))line(c(2141,2159),c(v,v),rule,1.65)
 label(2171,(top+bot)/2,"1",18,0)
 # A compact key for the reference-host strip.
 for(i in 1:3)key(c(801,956,1100)[i],2110,host[i],names(host)[i])
 key(1245,2110,"#DADADA","No abundance data")
}


# Existing assembly-level layout and annotations. Missing subfamily calls stay unknown.
# Prune the original trees. Preserve branch lengths and leaf order.
# Keep every listed reference. Filter urban tips by numeric completeness only.
fg <- read_data("trees/FG_checkv")
audit <- read_data("A_catalogue_audit")
stopifnot(sum(audit$count[audit$in_a_denominator]) == den$denominator[1],
          sum(audit$count[audit$in_catalogue]) == 22494,
          is.numeric(fg$completeness), !anyDuplicated(fg$label),
          identical(fg$keep,fg$ref | (!is.na(fg$completeness) & fg$completeness>90)))
filter_tree <- function(stem, title, k) {
 tr <- read_data(paste0("trees/",stem,"_nodes"))
 tr$leaf <- as.logical(tr$leaf)
 qc <- fg[fg$family == title,]
 stopifnot(setequal(tr$label[tr$leaf],qc$label),all(tr$id==seq_len(nrow(tr))),
           all(tr$parent<tr$id),sum(tr$parent==0)==1)
 keep <- tr$leaf & tr$label %in% qc$label[qc$keep]
 for(i in rev(which(!tr$leaf))) keep[i] <- any(keep[tr$parent==tr$id[i]])
 tr <- tr[keep,]
 # Collapse unary internal nodes. The distance to the original root is unchanged.
 retain <- tr$leaf | tr$parent==0 | vapply(tr$id,function(j) sum(tr$parent==j)>1,logical(1))
 parents <- setNames(tr$parent,tr$id)
 tr <- tr[retain,]
 for(i in which(tr$parent>0)){
   p <- tr$parent[i]
   while(!p %in% tr$id) p <- parents[[as.character(p)]]
   tr$parent[i] <- p
   tr$length[i] <- tr$depth[i]-tr$depth[match(p,tr$id)]
 }
 tip <- which(tr$leaf)
 tip <- tip[order(tr$angle[tip])]
 tr$angle[tip] <- 2*pi*(seq_along(tip)-1)/length(tip)
 for(i in rev(which(!tr$leaf))) tr$angle[i] <- mean(tr$angle[tr$parent==tr$id[i]])
 tr$y <- length(tip)*(1-tr$angle/(2*pi))
 stopifnot(all(is.finite(tr$length)), all(tr$depth>=0), sum(tr$leaf)==sum(qc$keep),all(diff(tr$angle[tip])>0))
 write.table(tr,file.path(root,"data","trees",paste0(k,"_pruned_nodes.tsv")),sep="\t",row.names=FALSE,quote=FALSE)
 tr
}
pruned <- list(f=filter_tree("Poxviridae","Poxviridae","f"),
               g=filter_tree("Orthoherpesviridae","Herpesviridae","g"))


tree_panel <- function(k){
 isf <- k=="f"; cx <- if(isf)1355 else 1945;cy <- 984
 stem <- if(isf)"Poxviridae" else "Orthoherpesviridae"
 title <- if(isf)"Poxviridae" else "Herpesviridae"
 tr <- pruned[[k]]
 info <- read_data(paste0("trees/",title,"_tree_annotations"))
 panel(cx-266,704,k)
 label(cx,722,title,18)
 leaves <- tr[as.logical(tr$leaf),]
 leaves <- leaves[order(leaves$angle),]
 n <- nrow(leaves)
 idx <- match(leaves$label,info$ID)
 ref <- fg$ref[match(leaves$label,fg$label)]
 stopifnot(!anyNA(ref),!anyNA(idx),n==if(isf)82 else 153,sum(ref)==if(isf)77 else 138,
           all(ref == (tolower(info$db[idx]) %in% c("reference","refseq","ncbi"))))
 s <- 179/max(tr$depth)
 r <- tr$depth*s
 treecol <- "#819097"
 for(i in which(tr$parent>0)){
   j <- match(tr$parent[i],tr$id)
   phi <- tr$angle[i];rad <- r[c(j,i)]
   line(cx+rad*cos(phi),cy-rad*sin(phi),treecol,if(isf)1.10 else .95)
 }
 for(j in which(!as.logical(tr$leaf))){
   phi <- tr$angle[tr$parent==tr$id[j]]
   base <- tr$angle[j]
   phi <- base+(phi-base+pi)%%(2*pi)-pi
   theta <- seq(min(phi),max(phi),length.out=max(3,ceiling(diff(range(phi))*90)))
   line(cx+r[j]*cos(theta),cy-r[j]*sin(theta),treecol,if(isf)1.10 else .95)
 }
 origin <- c(NCBI="#BFC8CE","Urban environment"="#3B7EA8")
 fam <- if(isf)c(Chordopoxvirinae="#42999A",Entomopoxvirinae="#D4A24C") else
    c(Alphaherpesvirinae="#42999A",Betaherpesvirinae="#D4A24C",Gammaherpesvirinae="#7466A3")
 fam <- c(fam,Unknown="#FFFFFF")
 class <- info$subfamily[idx]
 class[is.na(class) | !class%in%names(fam)] <- "Unknown"
 a <- pi/n
 for(i in seq_len(n)){
   phi <- leaves$angle[i]
   sector(cx,cy,182,205,phi-a,phi+a,origin[if(ref[i])1 else 2])
   sector(cx,cy,207,221,phi-a,phi+a,fam[class[i]])
 }
 theta <- seq(0,2*pi,length.out=841)
 line(cx+221*cos(theta),cy-221*sin(theta),"#AFBBC1",.65)
 # Branch scale in the same linear units as the depth columns.
 sx <- cx-198
 line(sx+c(0,.1*s),rep(755,2),ink,1.55)
 for(v in sx+c(0,.1*s))line(c(v,v),c(750,760),ink,1.4)
 label(sx+.05*s,733,"0.1",18)
 # Side-by-side keys below each circle avoid overlapping the rings.
 label(cx-263,1232,"Source",18,0)
 label(cx+5,1232,"Subfamily",18,0)
 for(i in seq_along(origin))key(cx-263,1232+29*i,origin[i],names(origin)[i],18)
 for(i in seq_along(fam))key(cx+5,1232+29*i,fam[i],names(fam)[i],18)
}
draw <- function(){
 par(mar=rep(0,4),xaxs="i",yaxs="i",family=family,ps=body_size,xpd=NA)
 plot.new()
 plot.window(xlim=c(0,width_pt),ylim=c(height_pt,0))
 a_panel();b_panel();c_panel();d_panel();e_panel();tree_panel("f");tree_panel("g")
}
with_counts <- TRUE
base_name <- "Fig6"
cairo_pdf(file.path(root,paste0(base_name,".pdf")),width=width_pt/72,height=height_pt/72,
 family=family,pointsize=18,bg="transparent")
draw()
invisible(dev.off())
if(!("--draft" %in% commandArgs(TRUE))){
 jpeg(file.path(root,paste0(base_name,"_300dpi.jpg")),width=width_pt/72,height=height_pt/72,
     units="in",res=300,quality=98,type="cairo",pointsize=18,bg="white")
 draw()
 invisible(dev.off())
}



