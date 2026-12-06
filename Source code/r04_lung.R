script<-sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE))
base<-file.path(dirname(dirname(normalizePath(script))),"Data/derived/round04")
m<-readRDS(file.path(base,"lung_matrix.rds"))
md<-read.delim(file.path(base,"sc/lung_cells.tsv"),check.names=FALSE)
stopifnot(!anyDuplicated(colnames(m)),!anyDuplicated(md$Index),all(md$Index %in% colnames(m)))
patients<-sort(unique(md$patient))
for(g in c("all","mal","T","CD4")){
  tab<-matrix(0,nrow(m),length(patients),dimnames=list(rownames(m),patients))
  for(p in patients){
    keep<-md$patient==p
    if(g!="all")keep<-keep&as.logical(md[[g]])
    keys<-md$Index[keep]; if(!length(keys))next
    for(pos in split(seq_along(keys),ceiling(seq_along(keys)/150))){
      block<-as.matrix(m[,keys[pos],drop=FALSE]);stopifnot(!anyNA(block),all(block>=0))
      tab[,p]<-tab[,p]+rowSums(block)
    }
  }
  write.table(tab,file.path(base,"sc",paste0("lung_native_",g,".tsv")),sep="\t",quote=FALSE,col.names=NA)
}

