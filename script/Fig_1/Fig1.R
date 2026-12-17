uniform_pt <- 19.278601  # target 5.5 pt at 451.900 pt Word width
# Figure 1 | DNA Virome
# Run Rscript Fig1.R, or source in RStudio from this directory.
# Uses only base R and grDevices. The optional prepare_data.R rebuilds the TSVs.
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
sites <- read_data("a_sites")
runs <- read_data("a_runs")
world <- read_data("a_world")
draws <- read_data("Fig1b_plotted_draws")
summary_b <- subset(read_data("Fig1b_length_summary"), scope == "figure_seed123")
test_b <- subset(read_data("Fig1b_jumbo_iut"), scope == "figure_seed123")
accum <- read_data("c_accumulation")
intersections <- read_data("Fig1_primary_intersections")
cover <- read_data("Fig1_primary_coverage")
test_e <- read_data("Fig1e_pairwise_fisher")

habitats <- c(Air="#E8B65B", Biofilm="#7385B3", Bioreactor="#B7AD54", Coast="#B39BC8",
              Freshwater="#42999A", Hospital="#AE587A", Indoor="#C87999", "Indoor air"="#6E9B67",
              Outdoor="#4BA8B0", Sludge="#7466A3", Soil="#A9BC82",
              Transportation="#D98266", WWTP="#3B7EA8")
length_cols <- c(GOV2="#2F8F9D", IMGVR4="#E69F00", INPHARED="#8C5A7D",
                 MGV="#3B6EA8", RefSeq="#514E4E", Urban="#C85860")
display <- function(x) {
  x[x == "GOV2"] <- "GOV2.0"
  x[x %in% c("IMGVR4","IMG/VR 4.0")] <- "IMG/VR v4"
  x
}
stopifnot(capabilities("cairo"), all(table(draws$catalogue)==6677),
          nrow(draws)==40062, sum(intersections$clusters)==12668,
          all(cover$matched + cover$unmatched == cover$total),
          all(cover$catalogue %in% names(intersections)),
          setequal(names(habitats), unique(runs$habitat)),
          setequal(names(habitats), unique(accum$Eco)),
          nrow(runs)==11193, nrow(accum)==9520)
width_pt <- 1584
height_pt <- 2024
body_size <- 24
letter_size <- 32
family <- "Arial"
ink <- "#202327"
rule <- "#34383B"
light <- "#E4E7E9"
# R's line width unit is 1/96 inch.
line <- function(x, y, col=rule, weight=1.35, style=1) {
  lines(x, y, col=col, lwd=weight*4/3, lty=style, lend="butt", ljoin="round")
}
label <- function(x, y, s, size=body_size, align=.5, col=ink, angle=0, bold=FALSE) {
  text(x, y, labels=s, adj=c(align,.5), cex=if(bold) uniform_pt*32/22/body_size else if(size<18) uniform_pt*.8/body_size else uniform_pt/body_size, srt=angle, col=col,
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
yticks <- function(x,y,values,size=22) {
  segments(x-6,y,x,y,col=rule,lwd=1.6)
  label(x-11,y,values,size,1)
}
xticks <- function(x,y,values,size=22) {
  segments(x,y,x,y+6,col=rule,lwd=1.6)
  label(x,y+24,values,size)
}
key <- function(x,y,col,name) {
  boxfill(x,y-10,x+20,y+10,col)
  label(x+29,y,name,22,align=0)
}

# a. Archived city totals determine pie sizes; all habitat-labelled runs feed the inset.
# The missing coordinates for Chikujo remain NA. No inferred coordinates are added.
map_panel <- function() {
  dx <- function(x) 36+(x+180)*4.2
  dy <- function(y) 12+(85-y)*4.2
  ring_ids <- interaction(world$country,world$part,world$ring,drop=TRUE)
  pieces <- split(seq_len(nrow(world)),ring_ids)
  # Separate country paths keep the coastlines and borders editable.
  for (idx in pieces) {
    if (world$ring[idx[1]] == 1) {
      polygon(dx(world$lon[idx]),dy(world$lat[idx]),col="#E5E6E7",
              border="white",lwd=.65)
    } else {
      polygon(dx(world$lon[idx]),dy(world$lat[idx]),col="white",border=NA)
    }
  }
  valid <- sites[is.finite(sites$lon) & is.finite(sites$lat),]
  counts <- as.matrix(valid[names(habitats)])
  totals <- rowSums(counts)
  stopifnot(nrow(valid)==370,sum(totals)==10247,all(totals>0))
  radius <- c(3.6,9,15,21)
  level <- cut(totals,c(0,10,100,300,Inf),labels=FALSE)
  for (i in order(totals,decreasing=TRUE)) {
    xx <- dx(valid$lon[i])
    yy <- dy(valid$lat[i])
    v <- counts[i,]
    v <- v[v>0]
    r <- radius[level[i]]
    if (length(v)==1L) {
      disc(xx,yy,r,habitats[names(v)],ink)
    } else {
      edge <- c(0,cumsum(v)/sum(v))*2*pi
      for (j in seq_along(v)) {
        theta <- seq(edge[j],edge[j+1],length.out=max(3,ceiling(110*v[j]/sum(v))))
        polygon(c(xx,xx+r*sin(theta)),c(yy,yy-r*cos(theta)),
                col=habitats[names(v)[j]],border=ink,lwd=1.15)
      }
    }
  }
  panel(22,32,"a")
  # The inset stays west of the South American sampling locations.
  bar <- sort(table(runs$habitat),decreasing=TRUE)
  ys <- 357+seq(0,12)*26
  start <- 179
  stop <- start+as.numeric(bar)*.055
  boxfill(10,341,438,729,"white")
  label(start-10,ys,names(bar),22,1)
  boxfill(start,ys-8,stop,ys+8,habitats[names(bar)])
  label(stop+8,ys,number(as.numeric(bar)),22,0)
  line(c(start,start,start+194),c(344,689,689))
  xticks(start+.055*(0:3)*1000,689,number((0:3)*1000),19)
  # Size bins match the four mutually exclusive intervals used above.
  for (i in 1:4) {
    xx <- c(1047,1150,1287,1450)[i]
    disc(xx,771,radius[i],"#5D6267")
    label(xx+radius[i]+10,771,c("1\u201310","11\u2013100","101\u2013300",">300")[i],22,align=0)
  }
  legend_order <- c("Air","Coast","Indoor","Sludge","WWTP","Outdoor",
                    "Biofilm","Freshwater","Indoor air","Soil","Bioreactor","Hospital","Transportation")
  for (i in seq_along(legend_order)) {
    name <- legend_order[i]
    xx <- c(43,180,369,541,669,856,1044)[if(i<=6)i else i-6]
    key(xx,if(i<=6) 771 else 811,habitats[name],name)
  }
}

# b. Six equally sized archived samples. Empirical CDFs use only 5-200 kb.
# For >200 kb the IUT P value is the largest of the five one-sided Fisher P values.
length_panel <- function() {
  panel(22,873,"b")
  x <- function(v) 118+v/210*651
  y <- function(v) 1320-383*v
  line(c(x(0),x(0),x(210)),c(y(1.035),y(0),y(0)))
  xticks(x(c(5,55,105,155,200)),1320,c(5,55,105,155,200))
  yticks(118,y((0:4)/4),sprintf("%.2f",(0:4)/4))
  label(444,1384,"Genome size (kb)")
  label(32,1125,"Cumulative fraction",angle=90)
  line(rep(x(200),2),c(y(0),y(1.035)),ink,1.3,"43")
  ord <- names(length_cols)
  sx <- c(72,186,325,476,568,680)
  for(i in seq_along(ord)) {
    name <- ord[i]
    col <- length_cols[i]
    disc(sx[i],882,6.2,col)
    label(sx[i]+14,882,display(name),21,0)
    values <- draws$length_bp[draws$catalogue==name]
    middle <- sort(values[values>=5000 & values<=200000])/1000
    stopifnot(length(middle)==summary_b$n_5_200[summary_b$catalogue==name])
    # Exact ECDF steps; duplicate lengths share the same x coordinate.
    xx <- unique(middle)
    yy <- cumsum(tabulate(match(middle,xx)))/length(middle)
    line(x(c(0,rep(xx,each=2),208)),y(c(0,rep(yy,each=2),1)),col,2.7)
  }
  b <- summary_b[match(ord,summary_b$catalogue),]
  stopifnot(all(b$n_gt200==sapply(ord,function(z) sum(draws$catalogue==z & draws$length_bp>200000))))
  p <- max(sapply(seq_len(nrow(b)-1L),function(i) {
    tab <- as.matrix(b[c(nrow(b),i),c("n_gt200","n_5_200")])
    fisher.test(tab,alternative="greater")$p.value
  }))
  stopifnot(abs(p/test_b$p_iut-1)<1e-6)
  # The short statistical description belongs in the legend, outside the drawing.
  x0 <- 423
  x1 <- 628
  baseline <- 1277
  yy <- function(v) baseline-198*v/500
  yy2 <- function(v) baseline-198*v/350
  xx <- seq(x0+19,x1-19,length.out=6)
  boxfill(xx-11,yy(b$n_gt200),xx+11,baseline,tint(length_cols,.62))
  disc(xx,yy2(b$median_gt200_kb),5.4,length_cols)
  line(c(x0,x0,x1,x1),c(yy(500),baseline,baseline,yy(500)))
  yticks(x0,yy(0:5*100),0:5*100,20)
  segments(x1,yy2(0:3*100),x1+5,yy2(0:3*100),lwd=1.5,col=rule)
  label(x1+10,yy2(0:3*100),0:3*100,20,0)
  label(x0-69,1178,"Number of genomes",20,angle=90)
  label(x1+69,1178,"Median length (kb)",20,angle=90)
  mantissa <- sprintf("P = %.2f \u00d7 10", p/10^floor(log10(p)))
  label(576,1042,mantissa,21,1)
  label(578,1034,as.character(floor(log10(p))),15,0)
}

# c. Min and Max are the archived envelopes. Opaque pale fills avoid raster fallback.
accumulation_panel <- function() {
  panel(815,873,"c")
  x <- function(n) 932+n/3300*612
  y <- function(v) 1320-420*v/15000
  ticks <- 0:3*1000
  row_ticks <- 0:3*5000
  for (v in ticks) line(rep(x(v),2),c(900,1320),light,1)
  for (v in row_ticks) line(c(932,1544),rep(y(v),2),light,1)
  ord <- c("WWTP","Freshwater","Sludge","Transportation","Air","Outdoor","Bioreactor",
           "Hospital","Indoor","Indoor air","Biofilm","Coast","Soil")
  for (name in ord) {
    d <- accum[accum$Eco==name,]
    polygon(x(c(d$N_sample,rev(d$N_sample))), y(pmax(0,c(d$Min,rev(d$Max)))),
            col=tint(habitats[name],.18),border=NA)
  }
  for (i in seq_along(ord)) {
    name <- ord[i]
    d <- accum[accum$Eco==name,]
    line(x(d$N_sample),y(d$N_ANI),habitats[name],2.85)
    x0 <- if (i<=7) 1135 else 1360
    y0 <- 978+((i-1)%%7)*30
    line(c(x0,x0+28),rep(y0,2),habitats[name],3)
    label(x0+37,y0,name,22,0)
  }
  line(c(932,932,1544,1544,932),c(1320,900,900,1320,1320))
  xticks(x(ticks),1320,number(ticks))
  yticks(932,y(row_ticks),number(row_ticks))
  label(1238,1384,"Samples")
  label(823,1110,"vOTUs",angle=90)
}

# d. Intersections count genus-level MCL clusters with at least one urban member.
intersection_panel <- function() {
  panel(22,1444,"d")
  order <- c("RefSeq","INPHARED","MGV","GOV2.0","IMG/VR 4.0","Urban")
  membership <- as.matrix(cbind(intersections,Urban=1)[order])
  counts <- intersections$clusters
  totals <- colSums(membership*counts)
  cx <- 345+(seq_along(counts)-1)*33
  cy <- 1800+(0:5)*31
  height <- function(n) 1767-286*n/10000
  cols <- ifelse(rowSums(membership)==1,"#D65948","#85898C")
  boxfill(cx-10.4,height(counts),cx+10.4,1767,cols)
  axis_ticks <- 0:4*2500
  line(c(322,322,994),c(1466,1767,1767))
  yticks(322,height(axis_ticks),number(axis_ticks))
  label(211,1617,"Genus-level clusters",angle=90)
  label(cx[1]+11,height(counts[1])-20,number(counts[1]),22,col=cols[1])
  label(cx[-1],height(counts[-1])-16,number(counts[-1]),17,col="#51565A")
  for(i in c(1,3,5)) boxfill(320,cy[i]-14,994,cy[i]+14,"#F4F5F6")
  for(i in seq_along(counts)) {
    on <- which(membership[i,]==1)
    if (length(on)>1) line(rep(cx[i],2),range(cy[on]),"#303336",2.2)
    disc(rep(cx[i],6),cy,4.6,ifelse(membership[i,]==1,"#303336","#DCDDDE"))
  }
  x <- function(v) 171-153*v/13500
  boxfill(x(totals),cy-9,171,cy+9,c(rep("#85898C",5),"#BC1934"))
  label(309,cy,display(order),22,1)
  line(c(18,171),c(1977,1977))
  xticks(x(c(10000,5000,0)),1977,c("10,000","5,000","0"),18)
}

# e. The two displayed comparisons use the archived Holm-adjusted Fisher P values.
coverage_panel <- function() {
  panel(1031,1444,"e")
  key(1127,1444,"#408EB6","Matched")
  key(1321,1444,"#D7D7D7","Unmatched")
  xx <- seq(1182,1502,by=80)
  y <- function(v) 1887-304*v
  prop <- cover$matched/cover$total
  boxfill(xx-27,y(1),xx+27,y(0),"#D7D7D7")
  boxfill(xx-27,y(1),xx+27,y(1-prop),"#408EB6")
  line(c(1138,1138,1546),c(1565,1887,1887))
  yticks(1138,y(0:5/5),sprintf("%.1f",0:5/5))
  label(1053,1735,"Frequency",angle=90)
  for(i in seq_along(xx)) label(xx[i]+4,1905,display(cover$catalogue[i]),22,1,angle=47)
  for(i in seq_len(nrow(test_e))) {
    a <- match(test_e$catalogue_1[i],cover$catalogue)
    b <- match(test_e$catalogue_2[i],cover$catalogue)
    top <- if(b==2) 1557 else 1511
    line(xx[c(a,a,b,b)],top+c(8,0,0,8),rule,1.6)
    stopifnot(test_e$log10_p_holm[i] < -3)
    label(mean(xx[c(a,b)]),top-19,"P < 0.001",22)
  }
}

draw_figure <- function() {
  par(mar=rep(0,4), xaxs="i", yaxs="i", family=family, ps=body_size, xpd=NA)
  plot.new()
  plot.window(xlim=c(0,width_pt), ylim=c(height_pt,0))
  map_panel()
  length_panel()
  accumulation_panel()
  intersection_panel()
  coverage_panel()
}
cairo_pdf(file.path(root,"Fig1.pdf"), width=width_pt/72, height=height_pt/72,
          family=family, pointsize=body_size, bg="white",fallback_resolution=300)
draw_figure()
invisible(dev.off())
jpeg(file.path(root,"Fig1_300dpi.jpg"),width=width_pt/72,height=height_pt/72,
     units="in",res=300,quality=98,type="cairo",pointsize=body_size,bg="white")
draw_figure()
invisible(dev.off())



