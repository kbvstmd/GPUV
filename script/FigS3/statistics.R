# Recalculate figure statistics using only the portable TSV files.
if(.Platform$OS.type=="windows"&&!l10n_info()[["UTF-8"]])invisible(Sys.setlocale("LC_CTYPE","English_United States.utf8"))
rd <- function(n)read.delim(paste0("data/",n,".tsv"),check.names=FALSE,quote="",fileEncoding="UTF-8")
out <- function(x,name)write.table(x,file.path("data",paste0(name,".tsv")),sep="\t",quote=FALSE,row.names=FALSE,fileEncoding="UTF-8")
A <- rd("a_shannon");B <- rd("b_coordinates");C <- rd("c_climate");D <- rd("d_runs")
bt <- rd("b_statistics");br <- rd("b_ranks");sg <- rd("d_slope");dg <- rd("d_grid")
E <- rd("e_class_percent_input");F0 <- rd("f_occurrence_counts");F1 <- rd("f_abundance")
G <- rd("g_cities");G0 <- rd("g_runs");world <- rd("g_world")
A$shannon <- pmax(A$shannon,0)
stopifnot(identical(A$Run,B$Run),identical(B$Run,F1$Run),sum(br$n_pairs)==choose(nrow(B),2),
  length(unique(B$Run))==bt$n,nrow(E)==10104,all(E$Run%in%B$Run),max(abs(rowSums(E[,-(1:2)])-1))<1e-7)
out(A[!A$Run%in%E$Run,],"e_no_class")
sorted <- function(x,z){a <- split(x,z);a[order(-sapply(a,median),names(a))]}
aa <- sorted(A$shannon,A$continent);cc <- sorted(C$shannon,C$climate8)
summ <- function(q) data.frame(group=names(q),n=lengths(q),median=sapply(q,median),mean=sapply(q,mean))
out(summ(aa),"a_summary");out(summ(cc),"c_summary")
test <- function(x,tag){
 q <- summary(x)[[1]]
 data.frame(panel=tag,df1=q[1,1],df2=q[2,1],F=q[1,4],P=q[1,5])
}
ma <- aov(shannon~continent,A);mc <- aov(shannon~climate8,C)
tests <- rbind(test(ma,"a"),test(mc,"c"));out(tests,"ac_anova")
tu <- TukeyHSD(mc)$climate8;out(data.frame(pair=rownames(tu),tu),"c_tukey")
print(tests);print(tu["Temperate-Mediterranean",])
dg$lat <- dg$abs_lat_10*10
D$adjusted <- D$residual+approx(dg$lat,dg$emmean,D$abs_latitude,rule=2)$y
dc <- aggregate(cbind(abs_latitude,adjusted)~city_id+continent,D,median)
dc$n <- as.integer(table(D$city_id)[dc$city_id]);stopifnot(sum(dc$n)==nrow(D))
out(dc,"d_cities");print(range(dc$adjusted));print(range(dc$n))
keys <- names(F0)[-(1:2)]
n <- table(B$continent)[keys];pres <- sweep(as.matrix(F0[,keys]),2,n,"/")>=0.1 & as.matrix(F0[,keys])>=5
key <- apply(1*pres,1,paste0,collapse="")
idx <- which(!duplicated(key))
comb <- data.frame(pres[idx,],degree=rowSums(pres)[idx],N=as.integer(table(key)[key[idx]]),check.names=FALSE)
comb <- comb[order(-comb$degree,-comb$N),]
fraction <- mean(F1$combined)*100
stopifnot(nrow(comb)==47,comb$N[1]==67,round(fraction,1)==17.1)
out(comb,"f_intersections");print(range(comb$N));print(sum(comb$N))
# Metrics calculated from held-out probabilities. The archived "Accuracy" is balanced accuracy.
pr <- rd("h_test_predictions");old <- rd("h_archived")
cities <- names(pr)[-(1:3)]
stopifnot(identical(cities,old$city),setequal(cities,G$City),all(G$Sample==as.numeric(table(G0$city)[G$City])),
 nrow(G0)==sum(G$Sample),all(pr$observed==G0$city[match(pr$Run,G0$Run)]),all(cities[max.col(as.matrix(pr[,cities]),ties.method="first")]==pr$predicted))
hh <- do.call(rbind,lapply(cities,function(z){
 t <- pr$observed==z;u <- pr$predicted==z;P <- sum(t);N <- sum(!t)
 tp <- as.double(sum(t&u));tn <- sum(!t&!u);fp <- sum(!t&u);fn <- sum(t&!u)
 auc <- (sum(rank(pr[[z]])[t])-P*(P+1)/2)/(P*N)
 data.frame(city=z,Precision=tp/(tp+fp),Balanced_accuracy=(tp/P+tn/N)/2,Recall=tp/P,F1=2*tp/(2*tp+fp+fn),
  MCC=(tp*tn-fp*fn)/sqrt((tp+fp)*(tp+fn)*(tn+fp)*(tn+fn)),AUC=auc)
}))
out(hh,"h_metrics")
diffs <- abs(as.matrix(hh[,-1])-as.matrix(old[,-1]))
print(apply(diffs,2,max));print(colMeans(hh[,-1]));print(colSums(diffs>1e-6))
print(range(hh[,-1]));print(hh[which.max(diffs[,5]),])
out(data.frame(city=cities,diffs),"h_abs_differences")
gstats <- data.frame(runs=nrow(G0),countries=length(unique(G0$country)),cities=nrow(G),features=nrow(rd("gh_features")),training=sum(G0$split=="train"),
 test=nrow(pr),correct=sum(pr$observed==pr$predicted),accuracy=mean(pr$observed==pr$predicted),F1=mean(hh$F1),recall=mean(hh$Recall),mean_AUC=mean(hh$AUC),
 lower=mean(hh$AUC)-1.96*sd(hh$AUC)/sqrt(nrow(hh)),upper=mean(hh$AUC)+1.96*sd(hh$AUC)/sqrt(nrow(hh)))
out(gstats,"gh_summary");print(gstats)

