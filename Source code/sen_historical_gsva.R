# Run the public 2016 Bioconductor enrichment kernel in serial on two Xena releases.
script <- sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE))
root <- dirname(dirname(normalizePath(script)))
out <- file.path(root,"Results","three_cohorts","Sen2016")
src <- file.path(root,"Literature","Senbabaoglu2016","GSVA_RELEASE_3_3_gsva.R")
original <- parse(src)
kernel <- new.env(parent=globalenv())
kernel$.isPackageLoaded <- function(pkg) paste0("package:",pkg) %in% search()
for(e in original){
  if(is.call(e) && identical(e[[1]],as.name("<-")) && is.symbol(e[[2]]) &&
     as.character(e[[2]]) %in% c("ssgsea","rndWalk")) eval(e,envir=kernel)
}
stopifnot(exists("ssgsea",envir=kernel,inherits=FALSE),exists("rndWalk",envir=kernel,inherits=FALSE))
mem <- read.delim(file.path(root,"Data","derived","definitions","source_membership.tsv"),
                 colClasses="character",check.names=FALSE,na.strings="")
native <- read.delim(file.path(out,"score_identity.tsv"),check.names=FALSE)
native <- native[native$release=="UCSC_PANCAN_native",]
ref <- c(Th2_full="Th2 cells",B_cells="B cells",CD8="CD8 T cells",T_cells="T cells")
rows <- list()
for(input in c("KIRC_HiSeqV2","KIRC_HiSeqV2_PANCAN")){
  d <- read.delim(gzfile(file.path(root,"Data","raw","Sen2016",paste0(input,".gz"))),check.names=FALSE)
  names0 <- d[[1]]
  samples <- names(d)[grepl("-01$",names(d))]
  x <- as.matrix(d[,samples])
  ix <- lapply(ref,function(v) which(names0 %in% mem$original[which(mem$source=="Senbabaoglu_S1" & mem$set==v & mem$in_source_rnaseq=="YES")]))
  es <- kernel$ssgsea(x,ix,alpha=.25,parallel.sz=1,parallel.type="SOCK",normalization=FALSE,verbose=FALSE)
  for(k in names(ref)){
    report <- native[native$panel==k,]
    rebuilt <- es[k,report$sample]
    stopifnot(!anyNA(rebuilt))
    linear <- lm(report$author~rebuilt)
    rows[[length(rows)+1]] <- data.frame(input,panel=k,n=length(rebuilt),members=length(ix[[k]]),
      spearman=cor(report$author,rebuilt,method="spearman"),pearson=cor(report$author,rebuilt),
      affine_intercept=unname(coef(linear)[1]),affine_slope=unname(coef(linear)[2]),affine_RMSE=sqrt(mean(resid(linear)^2)))
  }
}
write.table(do.call(rbind,rows),file.path(out,"historical_GSVA_agreement.tsv"),sep="\t",row.names=FALSE,quote=FALSE)

