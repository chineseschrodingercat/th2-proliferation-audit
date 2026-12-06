suppressPackageStartupMessages(library(survival))
script<-sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE))
root<-dirname(dirname(normalizePath(script))); out<-file.path(root,"Results/round04/T1"); cache<-file.path(root,"Data/derived/round04/pan")
gate<-read.delim(file.path(out,"gate_by_cancer.tsv"),na.strings=c("","NA"))
rows<-list()
for(j in seq_len(nrow(gate))){
 r<-gate[j,]; if(r$full_status!="ok" || r$rest_status!="ok")next
 cl<-read.delim(file.path(cache,paste0(r$cancer,"_clinical.tsv")),na.strings=c("","NA"))
 ss<-read.delim(file.path(cache,paste0(r$cancer,"_",r$method,"_scores.tsv")))
 d<-merge(cl,ss,by="patient");d<-d[!is.na(d$time)&d$time>0&d$event %in% 0:1&!is.na(d$age)&d$age>0&d$age<=120,]
 terms<-"age";if(as.logical(r$stage_used)){d<-d[!is.na(d$stage),];terms<-c(terms,"stage")}
 stopifnot(nrow(d)==r$n)
 values<-list()
 for(v in c("Th2_full","Th2_remaining")){
   d$z<-as.numeric(scale(d[[v]]))
   m<-coxph(reformulate(c("z",terms),"Surv(time,event)"),data=d,x=TRUE,ties="efron")
   values[[v]]<-residuals(m,type="dfbeta")[,1]
 }
 se<-sqrt(sum((values[[1]]-values[[2]])^2))
 rows[[length(rows)+1]]<-data.frame(cancer=r$cancer,method=r$method,endpoint=r$endpoint,n=nrow(d),delta=r$delta,sandwich_se=se,boot=r$bootstrap_success)
}
write.table(do.call(rbind,rows),file.path(out,"all_fits_influence.tsv"),sep="\t",quote=FALSE,row.names=FALSE)

