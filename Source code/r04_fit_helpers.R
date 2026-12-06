suppressPackageStartupMessages(library(survival))
fast_beta <- function(x,ep) {
  n<-nrow(x)
  tryCatch(withCallingHandlers({
    fit<-coxph.fit(x,ep,strata=NULL,offset=rep(0,n),init=rep(0,ncol(x)),control=coxph.control(),
              weights=rep(1,n),method="efron",rownames=seq_len(n))
    if(any(!is.finite(fit$coefficients))) NA_real_ else as.numeric(fit$coefficients[1])
  },warning=function(w) stop(conditionMessage(w))),error=function(e) NA_real_)
}
summ_null <- function(obs,v) {
  v<-v[is.finite(v)]
  if(!length(v)||!is.finite(obs))return(c(B=length(v),obs=obs,lo=NA,median=NA,hi=NA,upper_p=NA))
  c(B=length(v),obs=obs,lo=unname(quantile(v,.025)),median=median(v),hi=unname(quantile(v,.975)),
    upper_p=(1+sum(v>=obs))/(1+length(v)))
}

