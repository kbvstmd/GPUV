# Regenerate Fig. 2g from the stored Fig. S3h test-set scores, using base R.
# Run standalone from this folder, or source from Fig2.R with root set.
if(!exists("root",inherits=FALSE))root <- "."
local({
 readg <- function(z)read.delim(file.path(root,"data",paste0(z,".tsv")),check.names=FALSE,quote="",fileEncoding="UTF-8")
 saveg <- function(v,z)write.table(v,file.path(root,"data",paste0(z,".tsv")),row.names=FALSE,quote=FALSE,sep="\t",fileEncoding="UTF-8")
 p <- readg("h_test_predictions"); runs <- readg("g_runs"); metrics <- readg("h_metrics")
 ref <- readg("gh_summary"); features <- readg("gh_features")
 cities <- names(p)[-(1:3)]
 probs <- as.matrix(p[,cities])
 stopifnot(nrow(p)==1393L,nrow(runs)==6965L,length(unique(runs$country))==22L,
  length(cities)==33,identical(metrics$city,cities),nrow(features)==358L,!anyDuplicated(features$vOTU),
  !anyDuplicated(p$Run),!anyDuplicated(runs$Run),setequal(p$Run,runs$Run[runs$split=="test"]),
  all(p$observed==runs$city[match(p$Run,runs$Run)]),all(p$predicted==cities[max.col(probs,ties.method="first")]),
  all(is.finite(probs)),all(probs>=0),all(probs<=1),max(abs(rowSums(probs)-1))<1e-5)
 curves <- vector("list",length(cities))
 tab <- do.call(rbind,lapply(seq_along(cities),function(i){
  y <- p$observed==cities[i];score <- probs[,i]; n1 <- sum(y); n0 <- sum(!y)
  ord <- order(score,decreasing=TRUE);k <- cumsum(rle(score[ord])$lengths)
  # Process equal scores together, beginning above the largest score.
  tpr <- c(0,cumsum(y[ord])[k]/n1); fpr <- c(0,cumsum(!y[ord])[k]/n0)
  curves[[i]] <<- data.frame(curve=i,fpr=fpr,tpr=tpr)
  val <- sum(diff(fpr)*(head(tpr,-1)+tail(tpr,-1))/2)
  rauc <- (sum(rank(score)[y])-n1*(n1+1)/2)/(n1*n0)
  stopifnot(abs(rauc-val)<1e-12,abs(metrics$AUC[i]-val)<1e-12)
  tp <- sum(y & p$predicted==cities[i]);fp <- sum(!y & p$predicted==cities[i])
  data.frame(curve=i,city=cities[i],positive=n1,negative=n0,auc=val,recall=tp/n1,F1=2*tp/(tp+fp+n1))
 }))
 x <- seq(0,1,length.out=100)
 avg <- data.frame(fpr=x,tpr=rowMeans(vapply(curves,function(s)approx(s$fpr,s$tpr,x,ties=mean)$y,numeric(length(x)))))
 rc <- do.call(rbind,curves)
 mean_auc <- mean(tab$auc);se <- sd(tab$auc)/sqrt(nrow(tab))
 est <- data.frame(cities=nrow(tab),runs=nrow(runs),features=nrow(features),training=sum(runs$split=="train"),test=nrow(p),
  correct=sum(p$observed==p$predicted),accuracy=mean(p$observed==p$predicted),F1=mean(tab$F1),recall=mean(tab$recall),
  mean_AUC=mean_auc,SE=se,lower=mean_auc-1.96*se,upper=mean_auc+1.96*se)
 shared <- intersect(names(est),names(ref))
 stopifnot(max(abs(est[,shared]-ref[,shared]))<1e-12,max(abs(metrics$F1-tab$F1))<1e-12,max(abs(metrics$Recall-tab$recall))<1e-12)
 saveg(tab,"g_AUC");saveg(rc,"g_city_ROC");saveg(avg,"g_mean_ROC");saveg(est,"g_summary")
 # The saved pROC outputs have the same vertices in reverse order.
 raw <- readg("g_archived_curves"); rawmean <- readg("g_archived_mean")
 delta <- sapply(seq_along(curves),function(i){
  a <- raw[raw$curve==i,];b <- curves[[i]]
  stopifnot(nrow(a)==nrow(b))
  a <- a[order(a$fpr,a$tpr),];max(abs(a$fpr-b$fpr),abs(a$tpr-b$tpr))
 })
 st <- data.frame(city=cities,vertices=sapply(curves,nrow),max_abs_diff=delta,AUC_diff=abs(metrics$AUC-tab$auc))
 saveg(st,"g_verification")
 cat("Maximum differences for ROC vertices and mean curve:",max(delta),max(abs(avg-rawmean)),"\n")
 stopifnot(max(delta)<1e-12,max(abs(avg-rawmean))<1e-12)
 print(est)
})

