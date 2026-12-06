script<-sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE))
root<-dirname(dirname(normalizePath(script)))
load(file.path(root,"Data/raw/R04/xCell/xCell.data.rda"))
z<-unclass(xCell.data$signatures)
tab<-do.call(rbind,lapply(z,function(a)data.frame(id=attr(a,"setName"),gene=attr(a,"geneIds"))))
stopifnot(length(unique(tab$id))==489,nrow(tab)==20803)
write.table(tab,file.path(root,"Data/derived/round04/xCell_author_members.tsv"),sep="\t",row.names=FALSE,quote=FALSE)

