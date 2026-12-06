suppressPackageStartupMessages(library(survival))
script <- sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE))
root <- dirname(dirname(normalizePath(script)))
out <- file.path(root,"Results","three_cohorts","Sen2016")
tc <- read.delim(file.path(out,"tcga_scores_endpoints.tsv"),check.names=FALSE)
sa <- read.delim(file.path(out,"sato_scores_endpoints.tsv"),check.names=FALSE)
tc$age10 <- tc$age/10
tc$stage <- factor(tc$stage,levels=c("I","II","III","IV"))
panels <- c("Th2_full","Th2_candidate8","Th2_remaining","E2F_TARGETS","author_Th2")
fits <- list()
entries <- list()
for(endpoint in c("TCGA_CDR_DSS","TCGA_composite_vital","SATO_public_all_cause")){
  if(endpoint=="SATO_public_all_cause"){
    tab <- sa
    tab$time <- tab$time_months
    tab$event <- tab$event_public
    signatures <- setdiff(panels,"author_Th2")
    schemes <- c("available","common")
  }else{
    tab <- tc
    sel <- if(endpoint=="TCGA_CDR_DSS") "DSS" else "composite"
    tab$time <- tab[[paste0("days_",sel)]]
    tab$event <- tab[[paste0("event_",sel)]]
    signatures <- panels
    schemes <- c("available","common","common_author")
  }
  for(scheme in schemes) {
    ok <- !is.na(tab$time) & tab$time>0 & tab$event %in% c(0,1)
    if(scheme!="available" && endpoint!="SATO_public_all_cause") {
      ok <- ok & complete.cases(tab[,c("purity","stage","age10",setdiff(signatures,"author_Th2"))])
      if(scheme=="common_author") ok <- ok & is.finite(tab$author_Th2)
    }
    entries[[length(entries)+1]] <- data.frame(endpoint,scheme,patient=tab$patient,eligible=ok,
                              time=tab$time,event=tab$event,stringsAsFactors=FALSE)
    for(key in signatures){
      if(key=="author_Th2" && scheme=="common") next
      d <- tab[ok & is.finite(tab[[key]]),]
      for(v in unique(c(key,"E2F_TARGETS"))) d[[v]] <- as.numeric(scale(d[[v]]))
      specs <- if(scheme=="available") list(unadjusted=character()) else if(endpoint=="SATO_public_all_cause")
        list(unadjusted=character(),proliferation="E2F_TARGETS") else
        list(unadjusted=character(),proliferation="E2F_TARGETS",purity="purity",
             proliferation_purity=c("E2F_TARGETS","purity"),clinical=c("age10","stage"),
             clinical_proliferation_purity=c("age10","stage","E2F_TARGETS","purity"))
      for(spec in names(specs)){
        adj <- specs[[spec]]
        if(key %in% adj) next
        fit <- coxph(reformulate(c(key,adj),"Surv(time,event)"),data=d,ties="efron",x=TRUE)
        ci <- exp(confint(fit))[key,]
        ph <- cox.zph(fit)$table
        fits[[length(fits)+1]] <- data.frame(endpoint,scheme,panel=key,adjustment=spec,n=nrow(d),events=sum(d$event),
           HR=unname(exp(coef(fit)[key])),lower=unname(ci[1]),upper=unname(ci[2]),
           p=summary(fit)$coefficients[key,5],PH_p=ph[key,"p"],global_PH=ph["GLOBAL","p"])
      }
    }
  }
}
write.table(do.call(rbind,fits),file.path(out,"survival.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
write.table(do.call(rbind,entries),file.path(out,"survival_flow.tsv"),sep="\t",row.names=FALSE,quote=FALSE)

sub <- sa[complete.cases(sa[,c("time_months","event_public","Th2_full")]) & sa$time_months>0,]
sub$score <- as.numeric(scale(sub$Th2_full))
dead <- which(sub$event_public==1)
tipping <- list()
for(k in 0:2) {
  changes <- if(k==0) list(integer()) else combn(dead,k,simplify=FALSE)
  hrs <- vapply(changes,function(ix) {
    ev <- sub$event_public;ev[ix] <- 0
    exp(unname(coef(coxph(Surv(sub$time_months,ev)~score,data=sub,ties="efron"))[1]))
  },numeric(1))
  tipping[[k+1]] <- data.frame(other_deaths=k,scenarios=length(hrs),n=nrow(sub),
                               putative_cancer_deaths=length(dead)-k,min_HR=min(hrs),max_HR=max(hrs))
}
write.table(do.call(rbind,tipping),file.path(out,"sato_cause_sensitivity.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
tv <- coxph(Surv(time_months,event_public)~score+tt(score),data=sub,ties="efron",
            tt=function(x,t,...) x*log((t+1)/37))
tr <- lapply(c(12,36,60),function(month){
  wt <- c(1,log((1+month)/37))
  eff <- sum(wt*coef(tv));se <- sqrt(as.numeric(t(wt)%*%vcov(tv)%*%wt))
  data.frame(month,n_risk=sum(sub$time_months>=month),HR=exp(eff),
             lower=exp(eff-1.96*se),upper=exp(eff+1.96*se),p_interaction=summary(tv)$coef[2,5])
})
write.table(do.call(rbind,tr),file.path(out,"sato_time_varying.tsv"),sep="\t",row.names=FALSE,quote=FALSE)

