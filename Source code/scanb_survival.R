suppressPackageStartupMessages(library(survival))
script <- sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE))
root <- dirname(dirname(normalizePath(script)))
out <- file.path(root,"Results","three_cohorts","SCANB")
meta <- read.delim(file.path(out,"sample_metadata.tsv"),check.names=FALSE)
s <- read.delim(file.path(out,"scores.tsv"),check.names=FALSE)
md <- meta[!grepl("repl$",meta$sample),]
md$time <- as.numeric(md[["overall survival days"]])
md$event <- as.numeric(md[["overall survival event"]])
md$age10 <- as.numeric(md[["age at diagnosis"]])/10
md$er <- as.numeric(md[["er status"]])
md$size10 <- as.numeric(md[["tumor size"]])/10
md$size10[md$size10<=0] <- NA
md$node <- factor(md[["lymph node status"]],levels=c("NodeNegative","NodePositive"))
md$grade <- factor(md$nhg,levels=c("G1","G2","G3"))
valid <- is.finite(md$time)&md$time>0&md$event %in% c(0,1)&is.finite(md$age10)
known <- valid & md$er %in% c(0,1)
sets <- list(ER_known=known,ER_positive=known & md$er %in% 1,ER_negative=known & md$er %in% 0,
  all_age=valid,clinical=known & complete.cases(md[,c("size10","node","grade")]))
sets$clinical_baseline <- sets$clinical
for(nm in names(sets)) md[[nm]] <- sets[[nm]]
write.table(md[,c("sample","time","event","age10","er",names(sets))],file.path(out,"OS_flow.tsv"),row.names=FALSE,sep="\t",quote=FALSE)
panels <- c("Th2_full","Th2_candidate8","Th2_remaining","E2F_TARGETS","G2M_CHECKPOINT")
models <- c(as.list(panels),list(c("Th2_full","E2F_TARGETS"),c("Th2_full","G2M_CHECKPOINT")))
res <- list(); delta <- list()
for(method in c("ssGSEA","centered_mean","z_mean","legacy")) {
  dat <- merge(md,s[s$method==if(method=="legacy") "z_mean" else method,],by="sample")
  stopifnot(nrow(dat)==3273)
  if(method=="legacy"){
    for(v in c("Th2_full","Th2_candidate8","Th2_remaining","old_prolif")) dat[[v]] <- dat[[paste0("legacy_",v)]]
  }
  for(gr in if(method=="legacy") c("ER_known","ER_positive","ER_negative") else names(sets)){
    d <- dat[dat[[gr]],]
    terms0 <- if(gr=="clinical") c("age10","er","size10","node","grade") else if(gr %in% c("ER_known","clinical_baseline") && method!="legacy") c("age10","er") else "age10"
    use <- if(method=="legacy") c(as.list(c("Th2_full","Th2_candidate8","Th2_remaining","old_prolif")),list(c("Th2_full","old_prolif"))) else models
    for(v in unique(unlist(use))){
      ref <- if(method=="legacy") dat[[v]] else d[[v]]
      d[[v]] <- (d[[v]]-mean(ref))/sd(ref)
    }
    for(vars in use){
      f <- reformulate(c(vars,terms0),"Surv(time,event)")
      fit <- coxph(f,data=d,ties="efron",x=TRUE)
      ph <- cox.zph(fit)$table
      ci <- exp(confint(fit))
      for(v in vars) res[[length(res)+1]] <- data.frame(method,group=gr,n=nrow(d),events=sum(d$event),
        covariates=paste(terms0,collapse="+"),model=paste(vars,collapse="+"),term=v,beta=unname(coef(fit)[v]),
        HR=exp(unname(coef(fit)[v])),lower=ci[v,1],upper=ci[v,2],p=summary(fit)$coef[v,5],PH_p=ph[v,"p"],global_PH=ph["GLOBAL","p"])
    }
    if (!(method %in% c("ssGSEA","centered_mean","z_mean")) || !(gr %in% c("ER_known","ER_positive","ER_negative"))) next
    design <- model.matrix(reformulate(terms0),d)[,-1,drop=FALSE]
    x1 <- cbind(d$Th2_full,design); x2 <- cbind(d$Th2_remaining,design)
    ep <- Surv(d$time,d$event); n <- nrow(d)
    pair <- function(ix){
      fast <- function(x) coxph.fit(x[ix,,drop=FALSE],ep[ix,,drop=FALSE],strata=NULL,offset=rep(0,n),init=rep(0,ncol(x)),
            control=coxph.control(),weights=rep(1,n),method="efron",rownames=seq_len(n))$coef[1]
      tryCatch(withCallingHandlers(fast(x1)-fast(x2),warning=function(w) stop(conditionMessage(w))),error=function(e) NA_real_)
    }
    obs <- pair(seq_len(n));set.seed(902026)
    draws <- replicate(1000,pair(sample.int(n,n,replace=TRUE)))
    ci <- if(sum(is.finite(draws))>=900) quantile(draws,c(.025,.975),na.rm=TRUE,names=FALSE) else c(NA,NA)
    delta[[length(delta)+1]] <- data.frame(method,group=gr,n,events=sum(d$event),delta_beta=unname(obs),lo=ci[1],hi=ci[2],success=sum(is.finite(draws)))
  }
}
write.table(do.call(rbind,res),file.path(out,"OS_models.tsv"),row.names=FALSE,sep="\t",quote=FALSE)
write.table(do.call(rbind,delta),file.path(out,"OS_paired_difference.tsv"),row.names=FALSE,sep="\t",quote=FALSE)

