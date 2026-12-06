script <- sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE))
root<-dirname(dirname(normalizePath(script)));source(file.path(dirname(script),"r04_fit_helpers.R"))
signed<-Sys.getenv("R04_SIGNED")=="1"
cache<-file.path(root,"Data/derived/round04",if(signed)"pan_signed" else "pan");k<-commandArgs(TRUE)[1]
out<-file.path(root,if(signed)"Results/round04/signed_sensitivity/T1/by_cancer" else "Results/round04/T1/by_cancer");dir.create(out,recursive=TRUE,showWarnings=FALSE)
clin<-read.delim(file.path(cache,paste0(k,"_clinical.tsv")),check.names=FALSE,na.strings=c("","NA"))
na_stage<-length(unique(na.omit(clin$stage)))<2
if(na_stage)clin$stage<-NA_character_
clin$age10<-clin$age/10
keep<-complete.cases(clin[,c("age","time","event")]) & clin$age>0 & clin$age<=120 & clin$time>0 & clin$event %in% 0:1
if(!na_stage) keep<-keep&!is.na(clin$stage)
d<-clin[keep,];d$stage<-droplevels(factor(d$stage,levels=c("I","II","III","IV")))
staged<-!na_stage && nlevels(d$stage)>=2
clinical<-if(staged)c("age10","stage") else "age10"
n<-nrow(d);ev<-sum(d$event);df_main<-2+if(staged)nlevels(d$stage)-1 else 0
pan<-c("Th2_full","Th2_candidate8","Th2_remaining","E2F_TARGETS")
meta<-list();nulls<-list();fits<-list()
for(method in c("ssGSEA","centered")) {
  ss<-read.delim(file.path(cache,paste0(k,"_",method,"_scores.tsv")))
  stopifnot(identical(ss$patient,clin$patient))
  z<-d
  if(n>=2)z[,pan]<-scale(ss[keep,pan])
  allowed<-n>=2 && ev>=10*df_main && length(unique(z$age10))>1
  why<-if(!n) 'no_recommended_or_valid_endpoint' else if(!allowed) 'insufficient_events_or_age_variation' else 'ok'
  bs<-rep(NA_real_,1000)
  flags<-c(Th2_full=FALSE,Th2_remaining=FALSE)
  betas<-c(Th2_full=NA,Th2_remaining=NA)
  for(adj in c(FALSE,TRUE)) for(model in c(pan,"Th2_full+E2F_TARGETS")) {
    vars<-strsplit(model,"+",fixed=TRUE)[[1]]
    status<-if(!n) 'no_valid_endpoint' else if(adj && (!allowed || ev<10*(df_main+length(vars)-1))) 'event_rule' else if(!adj && ev<5) 'event_rule' else 'ok'
    terms<-if(adj)c(vars,clinical) else vars
    if(status=='ok'){
      m<-tryCatch(withCallingHandlers(coxph(reformulate(terms,"Surv(time,event)"),data=z,ties="efron",x=TRUE),
                    warning=function(w)stop(conditionMessage(w))),error=function(e)NULL)
      if(is.null(m)||any(!is.finite(coef(m))))status<-'nonestimable'
    }
    b<-se<-pp<-ph<-NA_real_
    if(status=='ok'){
      b<-unname(coef(m)[vars[1]]);se<-sqrt(vcov(m)[vars[1],vars[1]])
      pp<-2*pnorm(-abs(b/se))
      ph<-tryCatch(cox.zph(m)$table[vars[1],"p"],error=function(e)NA_real_)
      if(adj && model %in% names(flags)){flags[model]<-TRUE;betas[model]<-b}
    }
    fits[[length(fits)+1]]<-data.frame(cancer=k,method,endpoint=clin$endpoint[1],adjusted=adj,model,
      n,events=ev,stage_used=staged,status,beta=b,HR=exp(b),lo=exp(b-1.96*se),hi=exp(b+1.96*se),p=pp,PH_p=ph)
  }
  if(all(flags)){
    xx<-model.matrix(reformulate(clinical),z)[,-1,drop=FALSE]
    stopifnot(nrow(xx)==n)
    ep<-Surv(z$time,z$event);x1<-cbind(z$Th2_full,xx);x2<-cbind(z$Th2_remaining,xx)
    set.seed(902026)
    bs<-replicate(1000,{i<-sample.int(n,n,TRUE);fast_beta(x1[i,,drop=FALSE],ep[i,])-fast_beta(x2[i,,drop=FALSE],ep[i,])})
  }else if(allowed)why<-'nonestimable_observed'
  good<-sum(is.finite(bs));ci<-if(good>=900) unname(quantile(bs,c(.025,.975),na.rm=TRUE)) else c(NA,NA)
  meta[[length(meta)+1]]<-data.frame(cancer=k,method,endpoint=clin$endpoint[1],patients_expr=nrow(clin),n,events=ev,
    stage_used=staged,n_stage_levels=nlevels(d$stage),df_main,reason=why,boot_success=good,
    delta=as.numeric(betas[1]-betas[2]),se=if(good>=900)sd(bs,na.rm=TRUE) else NA_real_,lo=ci[1],hi=ci[2])
  if(n>=2 && ev>=5){
    use_adj<-all(flags)
    ep<-Surv(z$time,z$event)
    xx<-if(use_adj)model.matrix(reformulate(clinical),z)[,-1,drop=FALSE] else matrix(numeric(0),n,0)
    f<-file.path(cache,paste0(k,"_",method,"_controls.bin"))
    background<-matrix(readBin(f,"double",n=3000*nrow(clin),endian="little"),nrow=nrow(clin))
    vals<-apply(background[keep,,drop=FALSE],2,function(v)fast_beta(cbind(as.numeric(scale(v)),xx),ep))
    base<-fast_beta(cbind(z$Th2_full,xx),ep);rest<-fast_beta(cbind(z$Th2_remaining,xx),ep)
    for(label in c("delete_delta","match26","match18")){
      v<-switch(label,delete_delta=base-vals[1:1000],match26=vals[1001:2000],match18=vals[2001:3000])
      obs<-switch(label,delete_delta=base-rest,match26=base,match18=rest)
      nulls[[length(nulls)+1]]<-cbind(data.frame(cancer=k,method,random_type=label,adjusted=use_adj,n,events=ev),
                                        as.data.frame(as.list(summ_null(obs,v))))
    }
  }
}
for(key in c("meta","fits","nulls")){
  d0<-do.call(rbind,get(key)); if(!is.null(d0))write.table(d0,file.path(out,paste0(k,"_",key,".tsv")),quote=FALSE,row.names=FALSE,sep="\t",na="")
}

