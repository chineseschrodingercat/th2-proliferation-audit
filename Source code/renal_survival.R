suppressPackageStartupMessages(library(survival))
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE))
root <- dirname(dirname(normalizePath(script)))
out <- file.path(root, "Results", "renal")
panels <- c("Th2_full", "Th2_candidate8", "Th2_remaining", "E2F_TARGETS", "G2M_CHECKPOINT")
models <- c(as.list(panels), list(c("Th2_full","E2F_TARGETS"),c("Th2_full","G2M_CHECKPOINT")))
fits <- list()
flow <- list()
contrasts <- list()

fit_cox <- function(terms, data, x=FALSE) {
  f <- reformulate(terms, "Surv(months, event)")
  # Separation, singularity and iteration limits invalidate a Wald interval.
  tryCatch(withCallingHandlers(
    coxph(f, data=data, ties="efron", x=x, singular.ok=FALSE),
    warning=function(w) stop(conditionMessage(w))),
    error=function(e) structure(list(message=conditionMessage(e)), class="failed_fit"))
}

for (cohort in c("KIRC","KIRP","KICH")) {
  patient <- read.delim(file.path(root,"Data","raw",cohort,"data_clinical_patient.txt"),
                        comment.char="#", quote="", check.names=FALSE)
  stopifnot(!anyDuplicated(patient$PATIENT_ID))
  stage <- toupper(trimws(patient$AJCC_PATHOLOGIC_TUMOR_STAGE))
  valid <- !is.na(stage) & grepl("^STAGE (I|II|III|IV)[ABC]?$",stage)
  stage[!valid] <- NA_character_
  stage <- sub("[ABC]$","",sub("^STAGE ","",stage))
  patient$stage <- factor(stage,levels=c("I","II","III","IV"))
  patient$age10 <- ifelse(patient$AGE > 0 & patient$AGE <= 120, patient$AGE / 10, NA)
  patient$months <- ifelse(patient$OS_MONTHS > 0,patient$OS_MONTHS,NA)
  patient$event <- unname(c("0:LIVING"=0,"1:DECEASED"=1)[patient$OS_STATUS])
  scores <- read.delim(file.path(out,paste0(cohort,"_scores.tsv")),check.names=FALSE)
  members <- list()
  for (method in unique(scores$method)) {
    s <- scores[scores$method == method,]
    stopifnot(!anyDuplicated(s$PATIENT_ID))
    d <- merge(s,patient[,c("PATIENT_ID","stage","age10","months","event")],by="PATIENT_ID",all.x=TRUE)
    keep <- rep(TRUE,nrow(d))
    reason <- rep("included",nrow(d))
    for (v in c("months","event","age10","stage",panels)) {
      bad <- keep & is.na(d[[v]])
      reason[bad] <- paste0("missing_or_invalid_",v)
      keep[bad] <- FALSE
    }
    if (method=="ssGSEA") {
      members <- data.frame(PATIENT_ID=d$PATIENT_ID, SAMPLE_ID=d$SAMPLE_ID, decision=reason)
      write.table(members,file.path(out,paste0(cohort,"_OS_selection.tsv")),sep="\t",row.names=FALSE,quote=FALSE)
    }
    dat <- droplevels(d[keep,])
    stopifnot(all(vapply(dat[,panels],sd,numeric(1))>0))
    dat[,panels] <- scale(dat[,panels])
    events <- sum(dat$event)
    flow[[length(flow)+1]] <- data.frame(cohort,method,expression=nrow(d),complete=nrow(dat),events)
    for (adjusted in c(FALSE, TRUE)) {
      for (terms in models) {
        if (!adjusted && length(terms)>1) next
        terms_fit <- if (adjusted) c(terms,"age10","stage") else terms
        ncoef <- length(terms) + if (adjusted) nlevels(dat$stage) else 0
        threshold <- if (adjusted) 10*ncoef else 5
        state <- if (events<threshold) "too_few_events" else "ok"
        fit <- NULL
        if (state=="ok") {
          fit <- fit_cox(terms_fit,dat,x=TRUE)
          if (inherits(fit,"failed_fit")) state <- fit$message
        }
        ph <- NULL
        if (state=="ok") ph <- tryCatch(cox.zph(fit)$table,error=function(e) NULL)
        for (v in terms) {
          b <- se <- p <- p_ph <- p_global <- NA_real_
          if (state=="ok") {
            b <- coef(fit)[[v]]
            se <- sqrt(vcov(fit)[v,v])
            p <- 2*pnorm(-abs(b/se))
            if (!is.null(ph)) {
              p_ph <- ph[v,"p"]
              p_global <- ph["GLOBAL","p"]
            }
          }
          fits[[length(fits)+1]] <- data.frame(cohort,method,adjusted,
            model=paste(terms,collapse="+"),term=v,n=nrow(dat),events,minimum_events=threshold,
            status=state,beta=b,se,HR=exp(b),lower95=exp(b-qnorm(.975)*se),
            upper95=exp(b+qnorm(.975)*se),p,p_ph,p_global)
        }
      }
    }
    base_terms <- c("age10","stage")
    status <- if(events >= 10*(1+nlevels(dat$stage))) "ok" else "too_few_events"
    pts <- rep(NA_real_,2)
    ci <- rep(NA_real_,2)
    success <- 0L
    rel <- NA_real_
    switched <- NA
    if (status=="ok") {
      pair <- function(data) {
        vapply(c("Th2_full","Th2_remaining"),function(v) {
          f <- fit_cox(c(v,base_terms),data)
          if (inherits(f,"failed_fit")) return(NA_real_)
          unname(coef(f)[v])
        },numeric(1))
      }
      pts <- pair(dat)
      set.seed(902026)
      diffs <- replicate(1000, {
        b <- pair(dat[sample.int(nrow(dat),replace=TRUE),])
        b[1]-b[2]
      })
      success <- sum(is.finite(diffs))
      if (success >= 900) ci <- quantile(diffs[is.finite(diffs)],c(.025,.975),names=FALSE)
      full_fit <- fit_cox(c("Th2_full",base_terms),dat)
      if (all(is.finite(pts)) && !inherits(full_fit,"failed_fit")) {
        lower <- pts[1] - qnorm(.975)*sqrt(vcov(full_fit)["Th2_full","Th2_full"])
        if (lower>0) rel <- 1-pts[2]/pts[1]
        switched <- pts[1]*pts[2] < 0
      } else status <- "point_fit_failed"
    }
    contrasts[[length(contrasts)+1]] <- data.frame(cohort,method,n=nrow(dat),events,status,
      beta_full=pts[1],beta_remaining=pts[2],delta_beta=pts[1]-pts[2],lower95=ci[1],
      upper95=ci[2],bootstrap_success=success,relative_attenuation=rel,sign_reversal=switched)
  }
}
for (name in c("fits","flow","contrasts")) {
  tab <- do.call(rbind,get(name))
  write.table(tab,file.path(out,paste0("OS_",name,".tsv")),sep="\t",row.names=FALSE,quote=FALSE,na="")
}
print(do.call(rbind,flow))
