# Recompute unrooted source partitions and additive PD* from the Fig. 4a Newick tree.
# Base R; no tree libraries required for this unquoted, unannotated Newick file.
args <- commandArgs(FALSE)
script <- sub("^--file=","",grep("^--file=",args,value=TRUE))
root <- if(length(script))dirname(script[1]) else "."
src <- function(n)file.path(root,"source",n)
readtab <- function(n,folder="data")read.delim(file.path(root,folder,paste0(n,".tsv")),stringsAsFactors=FALSE,check.names=FALSE,fileEncoding="UTF-8-BOM")
tree <- paste(readLines(src("TerL_iTOL_zero_distance_dedup.nwk"),warn=FALSE),collapse="")
tok <- regmatches(tree,gregexpr("[()]|[^(),;]+",tree,perl=TRUE))[[1]]
stopifnot(tail(tok,1)==")")
opening <- tok=="("; closing <- tok==")"; node <- !(opening|closing)
ind <- which(node); leaves <- tok[ind-1]!=")"
id <- sub(":[^:]+$","",tok[ind[leaves]])
len <- as.numeric(sub("^.*:","",tok[ind]))
stopifnot(!anyDuplicated(id),all(is.finite(len)),all(len>=0),length(id)==17547)
# Leftmost and rightmost descendant tips for every edge, in Newick order.
stack <- integer(length(tok)); L <- R <- integer(length(len))
traverse <- function(){
  top <- tip <- edge <- 0L
  for(i in seq_along(tok)){
    if(opening[i]){top <- top+1L; stack[top] <- tip+1L}
    else if(closing[i]){first <- stack[top];top <- top-1L}
    else {
      edge <- edge+1L
      if(leaves[edge]){tip <- tip+1L;first <- tip}
      L[edge] <- first;R[edge] <- tip
    }
  }
  stopifnot(top==0,tip==length(id),edge==length(len),all(L>0),all(R>=L))
  list(L=L,R=R)
}
ix <- traverse();L <- ix$L;R <- ix$R
m <- readtab("tip_annotations_and_allocations","source")
it <- read.delim(src("itol_01_source.txt"),skip=13,header=FALSE,comment.char="",quote="")
stopifnot(setequal(m$leaf_id,id),setequal(it$V1,id),!anyDuplicated(m$leaf_id),!anyDuplicated(it$V1))
m <- m[match(id,m$leaf_id),]; urban <- it$V3[match(id,it$V1)]=="This study"
stopifnot(all(urban==(m$source_group=="Urban")),sum(urban)==7774,sum(!urban)==9773)
nu <- c(0,cumsum(urban)); nt <- R-L+1L
u <- nu[R+1L]-nu[L]; r <- nt-u
# A source subtree contains the edge when it has tips on both sides.
in_u <- (u>0 & u<sum(urban));in_r <- (r>0 & r<sum(!urban))
stopifnot(all(in_u | in_r))
type <- ifelse(in_u & in_r,1L,ifelse(in_u,2L,3L))
part <- vapply(1:3,function(j)sum(len[type==j]),numeric(1))
a <- readtab("Panel_A_pie")
stopifnot(identical(a$branch_type,c("Shared","Urban only","INPHARED only")),
          max(abs(a$branch_length-part))<1e-6,max(abs(a$fraction_total-part/sum(len)))<1e-9)
# Each displayed descendant receives the same length for a given edge.
alloc <- matrix(0,length(id),3)
for(k in seq_along(len)){
  rows <- L[k]:R[k]
  alloc[rows,type[k]] <- alloc[rows,type[k]]+len[k]/nt[k]
}
error <- max(abs(alloc-as.matrix(m[,c("shared_allocated","urban_only_allocated","reference_only_allocated")])))
stopifnot(error<1e-6)
verify <- function(panel,category){
 map <- readtab(paste0(panel,"_category_mapping"),"source")
 group <- map$plot_category[match(category,map$original_category)]
 wide <- readtab(paste0(panel,"_wide"))
 long <- readtab(paste0(panel,"_long"))
 stopifnot(!anyNA(group),setequal(group,wide$category),!anyDuplicated(wide$category))
 res <- rowsum(cbind(1,urban,!urban,alloc),group)[wide$category,,drop=FALSE]
 stopifnot(max(abs(res-as.matrix(wide[,2:7])))<1e-6)
 total <- rowSums(res[,4:6])
 mix <- res[,4:6]/total
 stopifnot(max(abs(mix-as.matrix(wide[,9:11])))<1e-9,max(abs(total/sum(len)-wide$total_fraction))<1e-9,
           max(abs(total-wide$total_length))<1e-6)
 z <- cbind(match(long$category,wide$category),match(long$branch_type,a$branch_type))
 stopifnot(!anyNA(z),max(abs(mix[z]-long$fraction_within_category))<1e-9,
           max(abs(res[,4:6][z]-long$branch_length))<1e-6)
 setNames(100*total/sum(len),wide$category)
}
b <- verify("Panel_B_family",m$family_panel)
cval <- verify("Panel_C_host_phylum",m$host_phylum_analysis)
# Values transcribed from the Results and the S5 legend in the review manuscript.
check <- function(panel,item,value,expected,digits){
 shown <- sprintf(paste0("%.",digits,"f"),value)
 data.frame(panel,item,computed=value,displayed=shown,manuscript=expected,match=(shown==expected))
}
report <- rbind(check("Tree",c("Urban","INPHARED","Total"),c(sum(urban),sum(!urban),length(id)),c("7774","9773","17547"),0),
 check("S5a",a$branch_type,100*part/sum(len),c("10.6","70.7","18.7"),1),
 check("S5b",names(b)[1:2],b[1:2],c("66.79","26.97"),2),
 check("S5c",names(cval)[1:5],cval[1:5],c("62.69","16.67","6.56","3.93","2.84"),2))
stopifnot(all(report$match))
write.table(report,file.path(root,"data","manuscript_check.tsv"),row.names=FALSE,sep="\t",quote=FALSE)
print(report,row.names=FALSE)
cat("Edges:",length(len)," Zero length:",sum(len==0)," Total length:",sprintf("%.10f",sum(len)),
    " Maximum absolute per-tip difference:",error,"\n")


