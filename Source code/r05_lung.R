script<-sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE))
root<-dirname(dirname(normalizePath(script)))
dest<-file.path(root,"Data/derived/round05")
m<-readRDS(file.path(root,"Data/derived/round04/lung_matrix.rds"))
d<-read.delim(file.path(dest,"lung_design.tsv"))
out<-matrix(0,nrow(m),as.integer(commandArgs(TRUE)[1]))
for(j in sort(unique(d$col))){
  ids<-match(d$cell[d$col==j],colnames(m))
  stopifnot(!anyNA(ids))
  for(pos in split(seq_along(ids),ceiling(seq_along(ids)/150))){
    out[,j]<-out[,j]+rowSums(as.matrix(m[,ids[pos],drop=FALSE]))
  }
}
writeLines(rownames(m),file.path(dest,"lung_native_genes.txt"))
writeBin(as.double(out),file.path(dest,"lung_sums.bin"),size=8,endian="little")
