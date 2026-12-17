# Statistical checks and plotting inputs. No sequence search or model fitting is required.
rd <- function(name)read.delim(file.path("data",paste0(name,".tsv")),quote="",comment.char="",check.names=FALSE,fileEncoding="UTF-8",stringsAsFactors=FALSE)
out <- function(x,name)write.table(x,file.path("data",paste0(name,".tsv")),sep="\t",quote=FALSE,row.names=FALSE,fileEncoding="UTF-8")
equal <- function(x,y)stopifnot(length(x)==length(y),all(is.finite(x)),all(is.finite(y)),max(abs(x-y))<1e-9)
nu <- function(x)length(unique(x))
ledger <- rd("data_flow_ledger");a <- rd("a_loci")
flow <- function(s,col="retained_n")ledger[[col]][match(s,ledger$step)]
counts <- c(flow("no_genomad_virus_summary_call","input_n"),flow(c("outside_or_crosses_genomad_provirus","no_flanking_hallmark_within_10kb","BAM_and_index_available","direct_junction_pass")))
ct <- rd("best_reference_context_counts")[c(1,3,2,4,5,6),]
aa <- table(a$current_best_hsp_context)
equal(as.numeric(aa[ct$context]),ct$loci)
strict <- colSums(a[c("best_full_negative","best_buffer_clear","all_near95_full_negative_buffer_clear")])
equal(strict,flow(c("best_full_reference_no_call_at_hit","best_5kb_buffer_clear","all_reported_near95_clear")))
stopifnot(sum(ct$loci)==nrow(a),nrow(a)==tail(counts,1),!anyDuplicated(a$locus_id),
 nu(a$contig_id)==304,nu(a$source_sample)==258,all(a$ref_domain=="Bacteria"),sum(a$hsps)==6261,
 all(a$context_scope=="best_HSP_only_not_entire_locus"),all(!a$best_buffer_clear|a$best_full_negative),
 all(!a$all_near95_full_negative_buffer_clear|a$best_buffer_clear))
print(c(counts,strict,percent=sum(ct$loci[1:2])/nrow(a)*100))
B <- rd("functional_enrichment_tests");bs <- rd("b_source_effects")
bh <- function(x,field,n){
 stopifnot(sum(is.finite(x$p))==n)
 equal(p.adjust(x$p,method="BH"),x[[field]])
}
bh(B,"Q_BH_all_tests",174)
b <- subset(B,family=="primary_categories"&scope=="all_shared")
terms <- c("integration and excision","tail","DNA, RNA and nucleotide metabolism","transcription regulation","head and packaging","connector","lysis","other","moron, auxiliary metabolic gene and host takeover","unknown function")
b <- b[match(terms,b$feature),]
for(i in 1:nrow(b)){
 r <- bs[bs$feature==b$feature[i],]
 stopifnot(nrow(r)==b$n_units[i],nu(r$unit)==224)
 equal(r$case_fraction-r$background_fraction,r$delta)
 equal(mean(r$delta),b$difference[i])
}
bb <- data.frame(feature=terms,pp=b$difference*100,lower=b$ci_low*100,upper=b$ci_high*100,q=b$Q_BH_all_tests)
out(bb,"b_verified")
print(head(bb,3))
pr <- rd("protein_statistics");bp <- rd("cd_source_pairs");vp <- rd("cd_carrier_summaries");mp <- rd("cd_matches")
bh(pr,"BH_Q_40_tests",40)
stopifnot(nrow(mp)==1444,!anyDuplicated(mp$candidate_gene),!anyDuplicated(mp$control_gene),nu(mp$source_sample)==211,nu(mp$contig_id)==242)
ps <- subset(pr,scenario=="full_length"&feature%in%c("pI","aa_length"))
for(z in ps$feature){
 v <- subset(vp,feature==z);s <- subset(bp,feature==z);r <- subset(ps,feature==z)
 stopifnot(nrow(s)==r$n_sources,nrow(v)==r$n_votu,nrow(mp)==r$n_gene_pairs,nu(s$source_sample)==nrow(s))
 for(j in c("shared","control","difference"))equal(tapply(v[[j]],v$source_sample,mean)[s$source_sample],s[[j]])
 equal(s$shared-s$control,s$difference)
 equal(mean(s$difference),r$effect)
}
out(ps,"cd_verified")
print(ps[,c("feature","effect","ci_low","ci_high","BH_Q_40_tests")])
ef <- rd("ef_distances");efstats <- rd("paired_comparison_statistics")
bh(efstats,"Q_BH_five_tests",5)
efmain <- subset(efstats,subset=="common_1kb")
stopifnot(all(ef$locus_id%in%a$locus_id),!anyDuplicated(ef$locus_id),all(ef$length_bp>=1000))
for(z in efmain$metric){
 r <- efmain[efmain$metric==z,]
 diff <- ef[[paste0(z,"_distance_reference")]]-ef[[paste0(z,"_distance_votu")]]
 stopifnot(nrow(ef)==r$n_loci,nu(ef$source_sample)==r$n_sources,nu(ef$contig_id)==r$n_votu,sum(diff>0)==r$closer_votu,sum(diff<0)==r$closer_bacterial)
 equal(mean(tapply(diff,ef$source_sample,median)),r$mean_source_median_contrast)
}
efmain$viral_pct <- efmain$closer_votu*100/efmain$n_loci
out(efmain,"ef_verified");print(efmain[c("metric","n_loci","n_sources","closer_votu","viral_pct","Q_BH_five_tests")])
runs <- rd("gh_run_counts");gh <- rd("gh_carriers");mat <- rd("gh_matrix_check")
stopifnot(!anyDuplicated(runs$Run),identical(runs$Run,mat$Run),identical(runs$count,mat$checked_count),
 nrow(gh)==304,sum(gh$represented_in_matrix)==300,setequal(gh$contig_id,a$contig_id),nrow(runs)==6895)
summ <- subset(rd("gh_group_counts"),cohort=="all")
om <- subset(rd("gh_overall_tests"),cohort=="all"&model=="unadjusted")
grouped <- function(group){
 y <- split(runs$count,runs[[group]])
 z <- summ[summ$factor==group,];z <- z[match(names(y),z$group),]
 equal(lengths(y),z$n);equal(sapply(y,mean),z$mean);equal(sapply(y,function(x)sum(x>0)),z$positive)
 for(j in 1:3)equal(sapply(y,quantile,probs=j/4),z[[c("q1","median","q3")[j]]])
 y[order(-z$median,-z$mean,z$group)]
}
gg <- grouped("environment");hh <- grouped("continent")
# Independent unrestricted permutation check with the original draw counts and seeds.
# R and NumPy use different random-number streams.
omnibus <- function(u,group){
 orig <- om[om$factor==group,]
 n <- lengths(u); i <- rep(seq_along(u),n)
 v <- log1p(unlist(u,use.names=FALSE));v <- v-mean(v)
 score <- function(x)sum(drop(rowsum(x,i,reorder=FALSE))^2/n)
 ss <- score(v);r2 <- ss/sum(v^2)
 equal(r2,orig$r2)
 stopifnot(length(v)==orig$n,orig$permutations==9999)
 set.seed(orig$seed)
 sims <- replicate(orig$permutations,score(v[sample.int(length(v))]))
 p <- (sum(sims>=ss-1e-10)+1)/(orig$permutations+1)
 equal(p,orig$p)
 data.frame(group=group,n=length(v),positive=sum(unlist(u)>0),groups=length(u),r2=r2,p=p,permutations=orig$permutations)
}
if("--verify"%in%commandArgs(TRUE)){
 tests <- rbind(omnibus(gg,"environment"),omnibus(hh,"continent"))
 out(tests,"gh_verified")
} else tests <- rd("gh_verified")
print(tests)

