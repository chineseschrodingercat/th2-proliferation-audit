script<-sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE))
root<-dirname(dirname(normalizePath(script)));source(file.path(dirname(script),"r04_fit_helpers.R"))
s<-read.delim(file.path(root,"Results/renal_followup/published_cohort_scores.tsv"))
out<-file.path(root,"Results/round04/T2")
rnd<-matrix(readBin(file.path(root,"Data/derived/round04/T2_random18.bin"),"double",n=nrow(s)*1000,endian="little"),nrow=nrow(s))
fits<-list();null<-list()
groups<-list(PRCC=grepl("PRCC|CIMP",s$pathology),ccRCC=s$pathology=="ccRCC",ChRCC=s$pathology=="ChRCC",Type2_nonCIMP=s$pathology=="PRCC T2")
for(g in names(groups)){
  idx<-which(groups[[g]] & s$days>0 & !is.na(s$days)); d<-s[idx,]
  d$subtype<-droplevels(factor(d$pathology));ep<-Surv(d$days,d$event)
  tags<-if(g=="PRCC")c("unadjusted","subtype","E2F","both") else "unadjusted"
  for(v in c("Th2_full","Th2_candidate8","Th2_remaining","E2F_TARGETS"))d[[v]]<-as.numeric(scale(d[[v]]))
  for(spec in tags){
    adj<-switch(spec,unadjusted=character(0),subtype="subtype",E2F="E2F_TARGETS",both=c("subtype","E2F_TARGETS"))
    df<-1+3*("subtype"%in%adj)+("E2F_TARGETS"%in%adj)
    ok<-sum(d$event)>=10*df
    for(v in c("Th2_full","Th2_candidate8","Th2_remaining")){
      b<-lo<-hi<-ph<-NA_real_
      if(ok){
        fit<-coxph(reformulate(c(v,adj),"Surv(days,event)"),data=d,ties="efron",x=TRUE)
        b<-unname(coef(fit)[v]);ci<-exp(confint(fit))[v,];lo<-unname(ci[1]);hi<-unname(ci[2]);ph<-cox.zph(fit)$table[v,"p"]
      }
      fits[[length(fits)+1]]<-data.frame(group=g,model=spec,panel=v,n=nrow(d),events=sum(d$event),df,eligible=ok,beta=b,HR=exp(b),lo,hi,PH_p=ph)
      if(ok && v=="Th2_remaining" && spec %in% c("subtype","unadjusted")){
        xx<-if(length(adj)) model.matrix(reformulate(adj),d)[,-1,drop=FALSE] else matrix(numeric(0),nrow(d),0)
        bet<-apply(rnd[idx,,drop=FALSE],2,function(col)fast_beta(cbind(as.numeric(scale(col)),xx),ep))
        null[[length(null)+1]]<-cbind(data.frame(group=g,model=spec),as.data.frame(as.list(summ_null(b,bet))))
      }
    }
  }
}
write.table(do.call(rbind,fits),file.path(out,'models.tsv'),sep="\t",row.names=FALSE,quote=FALSE,na="")
write.table(do.call(rbind,null),file.path(out,'matched18.tsv'),sep="\t",row.names=FALSE,quote=FALSE,na="")

