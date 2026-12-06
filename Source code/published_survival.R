suppressPackageStartupMessages(library(survival))
script <- sub("^--file=", "", grep("^--file=",commandArgs(),value=TRUE))
root <- dirname(dirname(normalizePath(script)))
out <- file.path(root,"Results","renal_followup")
p <- read.delim(file.path(out,"published_cohort_scores.tsv"),check.names=FALSE)
rnd <- read.delim(gzfile(file.path(root,"Data","derived","ricketts_followup","random_scores.tsv.gz")),check.names=FALSE)
stopifnot(identical(p$patient,rnd$patient))
groups <- list(ccRCC=p$pathology=="ccRCC", PRCC=grepl("PRCC|CIMP",p$pathology),
               ChRCC=p$pathology=="ChRCC",
               Type2_histology=p$histology_detail=="Type 2 Papillary RCC",
               Type2_excl_CIMP=p$pathology=="PRCC T2")
km <- list()
risk <- list()
cox <- list()
counts <- list()
nulls <- list()
contrast <- list()
for (group in names(groups)) {
  idx <- which(groups[[group]] %in% TRUE)
  for (zero in c(FALSE,TRUE)) {
    good <- idx[!is.na(p$days[idx]) & if(zero) p$days[idx]>=0 else p$days[idx]>0]
    for (key in c("Th2_full","Th2_candidate8","Th2_remaining")) {
      cut <- median(p[[key]][idx])
      high <- p[[key]][good]>cut
      time <- p$days[good]
      event <- p$event[good]
      test <- survdiff(Surv(time,event)~high)
      logp <- pchisq(test$chisq,1,lower.tail=FALSE)
      counts[[length(counts)+1]] <- data.frame(group,score=key,include_zero=zero,n_rna=length(idx),
        n=length(good),events=sum(event),low=sum(!high),high=sum(high),threshold=cut,p=logp)
      if (zero) next
      fit <- coxph(Surv(time,event)~scale(p[[key]][good]),ties="efron")
      ci <- exp(confint(fit)); beta <- unname(coef(fit))
      cox[[length(cox)+1]] <- data.frame(group,score=key,n=length(good),events=sum(event),
          beta,HR=exp(beta),lower=unname(ci[1]),upper=unname(ci[2]))
      if (key=="Th2_full") {
        for (h in c(FALSE,TRUE)) {
          sub <- high==h
          k <- survfit(Surv(time[sub],event[sub])~1)
          km[[length(km)+1]] <- data.frame(group,high=h,time=c(0,k$time),
             survival=c(1,k$surv),risk=c(sum(sub),k$n.risk),events=c(0,k$n.event),censors=c(0,k$n.censor))
          for (day in seq(0,6000,by=1000)) risk[[length(risk)+1]] <- data.frame(
             group,high=h,day,n_at_risk=sum(time[sub]>=day))
        }
      }
    }
  }
  good <- idx[!is.na(p$days[idx]) & p$days[idx]>0]
  endpoint <- Surv(p$days[good],p$event[good])
  covars <- as.matrix(rnd[good,-1])
  beta_one <- function(x) {
    x <- scale(x)
    res <- coxph.fit(x,endpoint,strata=NULL,offset=rep(0,length(good)),init=0,
        control=coxph.control(),weights=rep(1,length(good)),method="efron",rownames=seq_along(good))
    unname(res$coefficients)
  }
  beta <- apply(covars,2,beta_one)
  # All RNA patients contribute to expression correlations.
  rho <- as.numeric(cor(as.matrix(rnd[idx,-1]),p$E2F_TARGETS[idx],method="spearman"))
  kind <- ifelse(startsWith(names(beta),"delete_"),"random_delete8","matched_26")
  target_full <- beta_one(p$Th2_full[good])
  target_rest <- beta_one(p$Th2_remaining[good])
  target_rho <- cor(p$Th2_full[idx],p$E2F_TARGETS[idx],method="spearman")
  nulls[[group]] <- data.frame(group,draw=names(beta),kind,beta,rho)
  metrics <- list(deletion_delta=target_full-beta[kind=="random_delete8"],
                  background_beta=beta[kind=="matched_26"],background_rho=rho[kind=="matched_26"])
  obs <- c(deletion_delta=target_full-target_rest,background_beta=target_full,background_rho=target_rho)
  for (m in names(metrics)) {
    v <- metrics[[m]]; threshold <- obs[[m]]
    stopifnot(all(is.finite(v)),length(v)==1000)
    contrast[[length(contrast)+1]] <- data.frame(group,metric=m,observed=threshold,
      null_median=median(v),null_q025=unname(quantile(v,.025)),null_q975=unname(quantile(v,.975)),
      ge=sum(v>=threshold),draws=length(v),p_empirical=(1+sum(v>=threshold))/(length(v)+1))
  }
}
for (nm in c("counts","km","risk","cox","nulls","contrast")) {
  write.table(do.call(rbind,get(nm)),file.path(out,paste0("figure6C_",nm,".tsv")),sep="\t",
              row.names=FALSE,quote=FALSE,na="")
}

