# Run in the figure working directory to reproduce the two cross-checks.
if (.Platform$OS.type=="windows" && !l10n_info()[["UTF-8"]]) invisible(Sys.setlocale("LC_CTYPE","English_United States.utf8"))
h <- read.delim("data/host_groups.tsv")
e <- read.delim("data/environment_enrichment.tsv")
named <- which(!h$Host_Class %in% c("Unhosted","Other_class"))
i <- named[order(-h$vOTU[named])[1:5]]
print(h[i,c("Host_Class","vOTU")])
b <- e[!e$Host_Phylum %in% c("Unhosted","Halobacteriota","Methanobacteriota","Nanoarchaeota","other__Archaea"),]
groups <- c("indoor","indoor air","wwtp","Fresh water","hospital","sludge")
hosts <- rep(c("Actinomycetia","Gammaproteobacteria"),c(2,4))
check <- do.call(rbind,lapply(seq_along(groups),function(i) {
  d <- b[b$Environment==groups[i],]
  f <- d[d$Host_Class==hosts[i],]
  data.frame(habitat=groups[i],host_class=hosts[i],group_present=f$k,bacterial_present=sum(d$k),
    group_background=f$K,bacterial_background=sum(d$K),percent=round(f$k/sum(d$k)*100,1),
    fold=round((f$k/sum(d$k))/(f$K/sum(d$K)),2),all_background_for_figure=f$N)
}))
stopifnot(all(check$fold==c(5.57,4.53,2.03,1.95,1.55,1.45)))
print(check)
write.table(check,"data/verified_fold_changes.tsv",sep="\t",row.names=FALSE,quote=FALSE)


