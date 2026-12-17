if(.Platform$OS.type=="windows") invisible(Sys.setlocale("LC_CTYPE","English_United States.utf8"))
tbl <- function(n,folder="tables") read.delim(file.path("data",folder,paste0(n,".tsv")),fileEncoding="UTF-8-BOM",quote='"',comment.char="",check.names=FALSE,stringsAsFactors=FALSE)
z <- readRDS("data/final_results.rds")
sel <- z$selected
short <- function(x) sub("NEW_BRANCH_","B",x)
groups <- c("Yellow reference",sel)
glabels <- c("Reference",short(sel))
st <- as.data.frame(z$structure)
branchcols <- setNames(st$color,st$branch_id)
gcols <- c("#D7A22D",branchcols[sel])
metrics <- c("gc_percent","length_bp","final_trna_count")
mm <- tbl("all_leaf_membership")
trna <- tbl("final_trna_per_genome")
mm$final_trna_count <- trna$final_trna_count[match(mm$leaf_id,trna$leaf_id)]
mm$group <- ifelse(grepl("^REFERENCE_ONLY_",mm$analysis_branch),groups[1],mm$selected_branch)
pw <- tbl("final_trait_all_pairwise_tests"); cld <- tbl("all_groups_comparison_letters")
pdat <- tbl("PCoA_sample_coordinates")
env <- tbl("environment_distribution")
heat <- tbl("feature_environment_heatmaps")
stats <- as.data.frame(z$statistics)
ec <- c(Indoor="#C87999",Air="#E8B65B",WWTP="#3B7EA8",Bioreactor="#B7AD54",Sludge="#7466A3","Transportation/hubs"="#D98266",Coast="#B39BC8",Soil="#A9BC82",Hospital="#AE587A",Outdoor="#4BA8B0",Biofilm="#7385B3","Fresh water"="#42999A","Indoor air"="#6E9B67")
envs <- names(ec)
elab <- sub("Fresh water","Freshwater",sub("Transportation/hubs","Transportation",envs))
read_ring <- function(file){
 s <- readLines(file,encoding="UTF-8",warn=FALSE)
 values <- function(k){i <- which(startsWith(s,paste0(k,"\t")));if(!length(i))return(NULL);strsplit(s[i],"\t",fixed=TRUE)[[1]][-1]}
 d <- read.delim(file,skip=match("DATA",s),header=FALSE,comment.char="",quote="",fileEncoding="UTF-8-BOM")
 list(val=setNames(d$V2,d$V1),cols=values("LEGEND_COLORS"),lab=values("LEGEND_LABELS"),d=d)
}
rings <- lapply(sort(list.files("data/itol",pattern="^itol_0",full.names=TRUE)),read_ring)
bc <- read_ring("data/itol/itol_final_branch_colors.txt")$d
edges <- setNames(bc$V3,bc$V1)
# Parse the archived labelled Newick. The order and original edge lengths are fixed.
tree_data <- function(){
 s <- readLines("data/inputs/Jumbo_Phage_TerL_labelled.nwk",warn=FALSE)
 tok <- regmatches(s,gregexpr("[()]|[^(),;]+",s,perl=TRUE))[[1]]
 stack <- integer(length(tok));lab <- character(length(tok));parent <- integer(length(tok))
 nt <- top <- 0L
 for(i in seq_along(tok)){
  if(tok[i]=="("){
    nt <- nt+1L
    if(top>0)parent[nt] <- stack[top]
    top <- top+1L; stack[top] <- nt
  }else if(tok[i]==")"){
    lab[stack[top]] <- tok[i+1];top <- top-1L
  }else if(tok[i-1]!=")"){
    nt <- nt+1L;lab[nt] <- tok[i];parent[nt] <- stack[top]
  }
 }
 parent <- parent[seq_len(nt)];lab <- lab[seq_len(nt)]
 id <- sub(":[^:]+$","",lab);len <- as.numeric(sub("^.*:","",lab))
 tip <- !(seq_len(nt)%in%parent);dep <- rep(0,nt)
 for(i in 2:nt)dep[i] <- dep[parent[i]]+len[i]
 theta <- rep(NA_real_,nt)
 theta[tip] <- seq(pi,0,length.out=sum(tip))
 desc <- vector("list",nt)
 for(i in rev(seq_len(nt))){
    if(tip[i])desc[[i]] <- i else theta[i] <- mean(theta[desc[[i]]])
    if(i>1)desc[[parent[i]]] <- c(desc[[parent[i]]],desc[[i]])
 }
 stopifnot(top==0L,sum(tip)==387,setequal(id[tip],mm$leaf_id),all(is.finite(dep)),!anyDuplicated(id),setequal(id[-1],names(edges)))
 list(id=id,tip=tip,parent=parent,dep=dep,theta=theta,desc=desc,len=len)
}
tr <- tree_data()
stopifnot(all(vapply(rings,function(r)setequal(names(r$val),tr$id[tr$tip]),logical(1))),length(rings)==9)

