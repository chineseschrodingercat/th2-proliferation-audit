suppressPackageStartupMessages(library(survival))
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE))
root <- dirname(dirname(normalizePath(script)))
out <- file.path(root,"Results","renal")
f <- read.delim(file.path(root,"Data","raw","KIRC","data_clinical_patient.txt"),comment.char="#")
s <- read.delim(file.path(out,"KIRC_scores.tsv"))
sel <- read.delim(file.path(out,"KIRC_OS_selection.tsv"))
dat <- merge(s[s$method=="ssGSEA" & s$PATIENT_ID %in% sel$PATIENT_ID[sel$decision=="included"],],f,
             by="PATIENT_ID")
dat$stage <- factor(dat$AJCC_PATHOLOGIC_TUMOR_STAGE)
dat$age10 <- dat$AGE/10
dat$event <- as.integer(dat$OS_STATUS=="1:DECEASED")
result <- list()
for (v in c("Th2_full","Th2_remaining")) {
  dat$score <- as.numeric(scale(dat[[v]]))
  for (spec in c("stage_coefficient","stage_strata")) {
    eq <- if (spec=="stage_coefficient") Surv(OS_MONTHS,event)~score+age10+stage else
      Surv(OS_MONTHS,event)~score+age10+strata(stage)
    m <- coxph(eq,data=dat,ties="efron",x=TRUE)
    zph <- cox.zph(m)$table
    ci <- exp(confint(m)["score",])
    for (term in rownames(zph))
      result[[length(result)+1]] <- data.frame(signature=v,spec,n=nrow(dat),events=sum(dat$event),
        HR=exp(unname(coef(m)["score"])),lower95=unname(ci[1]),upper95=unname(ci[2]),
        diagnostic_term=term,PH_p=zph[term,"p"])
  }
}
write.table(do.call(rbind,result),file.path(out,"KIRC_PH_diagnostic.tsv"),row.names=FALSE,sep="\t",quote=FALSE)
