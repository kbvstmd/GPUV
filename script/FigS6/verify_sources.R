# Compare archived numeric summaries, the Fig. 4 tree labels and the manuscript values.
source("inputs.R")
old <- tbl("Fig4_leaf_metadata","inputs")
stopifnot(setequal(old$leaf_id,mm$leaf_id))
old <- old[match(mm$leaf_id,old$leaf_id),]
for(k in c("source","newly_identified","family_exact","host_class_exact","lifestyle","length_bp","gc_percent"))stopifnot(identical(old[[k]],mm[[k]]))
u <- mm$source=="This study"
stopifnot(sum(u)==99,sum(!u)==288,sum(mm$newly_identified=="Yes")==68,
 min(mm$length_bp)>200000,max(mm$length_bp[u])==1450552,sum(mm$length_bp[u]>500000)==15,
 sum(mm$group==groups[1])==223,sum(st$kind=="Reference only")==7,sum(st$kind=="Study only")==9)
stopifnot(all(st$node_support[st$kind=="Study only"]>=.8))
for(g in st$branch_id){
 ids <- mm$leaf_id[mm$analysis_branch==g]
 stopifnot(length(ids)==st$n_leaves[st$branch_id==g],any(vapply(tr$desc,function(x)setequal(tr$id[x],ids),logical(1))))
}
s <- split(mm,short(mm$selected_branch))
stopifnot(sum(s$B01$host_class_exact=="Alphaproteobacteria")==43,sum(s$B02$host_class_exact=="Unknown host")==10,
 max(table(s$B02$family_exact))==10,length(unique(s$B04$family_exact))==1,sum(s$B04$host_class_exact=="Bacteroidia")==3,
 sum(s$B04$host_class_exact=="Unknown host")==1,length(unique(s$B03$family_exact))==5)
print(table(mm$lifestyle,mm$source))
print(sapply(c("gc_percent","length_bp"),function(k)wilcox.test(mm[[k]][u],mm[[k]][!u],exact=FALSE)$p.value))
print(chisq.test(table(mm$source,mm$lifestyle),correct=FALSE)$p.value)
ab <- readRDS("data/inputs/branch_abundance.rds")
md <- as.data.frame(z$metadata); md <- md[match(rownames(ab),md$Run),]
stopifnot(!anyNA(md$Run),sum(md$environment%in%envs)==9520)
summary0 <- data.frame()
for(g in sel){
 ids <- mm$leaf_id[mm$selected_branch==g];kept <- intersect(ids,colnames(ab))
 a <- ab[,kept,drop=FALSE]
 freq <- rowSums(a)>0
 de <- env[env$branch_id==g,]
 h <- heat[heat$branch_id==g,]
 for(j in seq_len(nrow(de))){
   e <- de$environment[j];i <- md$environment==e;v <- h[h$environment==e,]
   stopifnot(sum(i)==de$n_samples[j],sum(freq[i])==de$n_positive[j],
     abs(mean(freq[i])-de$prevalence[j])<1e-10,
     setequal(v$votu,kept),max(abs(colMeans(a[i,v$votu,drop=FALSE])-v$mean_relative_abundance))<1e-10)
 }
 dd <- z$branch_data[[g]]
 positive <- freq & md$environment%in%de$environment[de$n_positive>=5]
 stopifnot(setequal(rownames(ab)[positive],rownames(dd$H)))
 mat <- a[rownames(dd$H),colnames(dd$H),drop=FALSE]
 H <- sqrt(mat/rowSums(mat))
 stopifnot(max(abs(H-dd$H))<1e-9)
 ee <- as.character(dd$meta$environment)
 grand <- colMeans(H)
 Y <- sweep(H,2,grand)
 centers <- rowsum(Y,ee)/as.vector(table(ee))
 r2 <- sum(centers^2 * as.vector(table(ee)))/sum(Y^2)
 idx <- which(stats$branch_id==g)
 stopifnot(abs(r2-stats$R2[idx])<1e-9)
 ss <- pdat[pdat$branch_id==g,]
 stopifnot(setequal(ss$Run,rownames(mat)),nrow(ss)==stats$n[idx])
 var <- svd(Y,nu=0,nv=0)$d^2;stopifnot(max(abs(dd$variance[1:2]-var[1:2]/sum(var)))<1e-9)
 summary0 <- rbind(summary0,data.frame(branch=short(g),tree=length(ids),heatmap=length(kept),positive_in_labelled_runs=sum(de$n_positive),
  n_PCoA=nrow(ss),PCoA_features=ncol(H),R2=r2,project_q=stats$project_q_screen[idx]))
}
print(summary0)
scr <- as.data.frame(z$screening_statistics)
stopifnot(nrow(scr)==9,max(abs(p.adjust(scr$p,"BH")-scr$q_screen))<1e-12,
 max(abs(p.adjust(scr$project_p,"BH")-scr$project_q_screen),na.rm=TRUE)<1e-12)
stopifnot(sum(env$n_positive[short(env$branch_id)=="B01"]>0)==12,stats$project_q_screen[short(stats$branch_id)=="B01"]==.0004)
matchval <- function(br,hab)env$prevalence[short(env$branch_id)==br & env$environment==hab]*100
stopifnot(identical(round(mapply(matchval,c("B01","B01","B01","B02","B04","B03"),c("Biofilm","Sludge","Fresh water","Fresh water","Fresh water","Sludge"),USE.NAMES=FALSE),1),c(89.6,78.5,77.2,32.1,31.5,34.7)))
t0 <- tbl("final_trait_summary")
for(k in metrics){
 for(g in groups){
  v <- mm[[k]][mm$group==g]; row <- t0[t0$metric==k & t0$final_group==g,]
  stopifnot(length(v)==row$n,max(abs(quantile(v,c(.25,.5,.75))-c(row$q1,row$median,row$q3)))<1e-8)
 }
 pp <- pw[pw$metric==k,]
 p <- sapply(seq_len(nrow(pp)),function(i){
    x <- mm[[k]][mm$group==pp$group1[i]];y <- mm[[k]][mm$group==pp$group2[i]]
    if(length(unique(c(x,y)))==1)1 else wilcox.test(x,y,exact=FALSE,correct=TRUE)$p.value
 })
 stopifnot(nrow(pp)==10,max(abs(p-pp$p))<1e-9,max(abs(p.adjust(p,"BH")-pp$q))<1e-9)
 print(pp[pp$group1==groups[1],c("metric","group2","q")])
}
write.table(summary0,"data/tables/verified_panel_counts.tsv",sep="\t",row.names=FALSE,quote=FALSE)
cat("PASS\n")

