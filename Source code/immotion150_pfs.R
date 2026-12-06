suppressPackageStartupMessages(library(survival))
script <- sub("^--file=", "", grep("^--file=",commandArgs(),value=TRUE))
root <- dirname(dirname(normalizePath(script)))
out <- file.path(root,"Results","IMmotion150")
dir.create(out,showWarnings=FALSE,recursive=TRUE)
base <- file.path(root,"Data","raw","IMmotion150")
md <- read.delim(file.path(base,"data_clinical_sample.txt"),comment.char="#",quote="")
pt <- read.delim(file.path(base,"data_clinical_patient.txt"),comment.char="#",quote="")
stopifnot(!anyDuplicated(md$SAMPLE_ID),!anyDuplicated(md$PATIENT_ID),!anyDuplicated(pt$PATIENT_ID))
co <- merge(md[,c("PATIENT_ID","SAMPLE_ID","NON_ICI_RX","SAMPLE_TREATMENT")],pt,by="PATIENT_ID",all.x=TRUE)
clean <- function(x) ifelse(is.na(x) | tolower(trimws(x)) %in% c("","none","na"),"none",trimws(x))
rx <- paste(clean(co$ICI_RX),clean(co$NON_ICI_RX),sep="+")
arms <- c("Atezolizumab+none"="Atezo","Atezolizumab+Bevacizumab"="Atezo+Bev","none+Sunitinib"="Sunitinib")
co$arm <- unname(arms[rx])
stopifnot(!anyNA(co$arm),length(unique(co$arm))==3)
co$legacy_arm <- ifelse(clean(co$ICI_RX)=="none",co$NON_ICI_RX,co$ICI_RX)
co$event <- unname(c("1:Progressed"=1,"0:Not_Progressed"=0)[co$PFS_STATUS])
co$eligible <- with(co,SAMPLE_TREATMENT=="Pre" & !is.na(arm) & !is.na(event) & is.finite(PFS_MONTHS) & PFS_MONTHS>0)
write.table(co[,c("PATIENT_ID","SAMPLE_ID","ICI_RX","NON_ICI_RX","arm","legacy_arm","PFS_MONTHS","event","eligible")],
            file.path(out,"patient_flow.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
co <- co[co$eligible %in% TRUE,]
panels <- c("Th2_full","Th2_candidate8","Th2_remaining","E2F_TARGETS","G2M_CHECKPOINT")
scores <- read.delim(file.path(root,"Results","renal","IMmotion150_scores.tsv"),check.names=FALSE)
d <- merge(co,scores,by=c("PATIENT_ID","SAMPLE_ID"))
stopifnot(nrow(d)==3*nrow(co))
x <- read.delim(file.path(base,"data_mrna_seq_tpm.txt"),check.names=FALSE)
x <- x[!duplicated(x[[1]]),]
rownames(x) <- x[[1]]
legacy_impl <- list(Th2_full=strsplit("PMCH AHI1 PTGIS CXCR6 EVI5 IL26 MB NEIL3 GSTA4 PHEX SMAD2 CENPF ANK1 ADCY1 LAIR2 SNRPD1 MICAL2 DHFR WDHD1 BIRC5 SLC39A14 HELLS LIMA1 CDC25C CDC7 GATA3"," ")[[1]],
  Th2_candidate8=strsplit("NEIL3 CENPF DHFR WDHD1 BIRC5 HELLS CDC25C CDC7"," ")[[1]],
  legacy_prolif=strsplit("MKI67 TOP2A CCNB1 BUB1 CDK1 AURKA PLK1 MCM2 TYMS RRM2 CCNA2 KIF2C CDC20 UBE2C"," ")[[1]])
legacy_impl$Th2_remaining <- setdiff(legacy_impl$Th2_full,legacy_impl$Th2_candidate8)
z <- t(scale(t(log2(as.matrix(x[unique(unlist(legacy_impl)),-1])+1))))
old <- co
for(v in names(legacy_impl)) old[[v]] <- colMeans(z[legacy_impl[[v]],old$SAMPLE_ID])
rho <- cor(old[,names(legacy_impl)],method="spearman")
write.table(rho,file.path(out,"legacy_spearman.tsv"),sep="\t",col.names=NA,quote=FALSE)
fits <- list()
run <- function(dat,method,strata_var,models) {
  stopifnot(!anyDuplicated(dat$PATIENT_ID))
  for(v in unique(unlist(models))) dat[[v]] <- as.numeric(scale(dat[[v]]))
  out <- list()
  for(vars in models) {
    eq <- reformulate(c(vars,paste0("strata(",strata_var,")")),"Surv(PFS_MONTHS,event)")
    m <- coxph(eq,data=dat,ties="efron",x=TRUE)
    ci <- exp(confint(m))
    ph <- cox.zph(m)$table
    for(v in vars) out[[length(out)+1]] <- data.frame(method,strata_var,model=paste(vars,collapse="+"),term=v,
      n=nrow(dat),events=sum(dat$event),HR=exp(unname(coef(m)[v])),lower=ci[v,1],upper=ci[v,2],
      p=summary(m)$coefficients[v,5],PH_p=ph[v,"p"],global_PH_p=ph["GLOBAL","p"])
  }
  do.call(rbind,out)
}
for(method in unique(d$method)) {
  models <- c(as.list(panels),list(c("Th2_full","E2F_TARGETS"),c("Th2_full","G2M_CHECKPOINT")))
  fits[[length(fits)+1]] <- run(d[d$method==method,],method,"arm",models)
}
for(sv in c("legacy_arm","arm"))
  fits[[length(fits)+1]] <- run(old,"legacy_z_mean",sv,c(as.list(names(legacy_impl)),list(c("Th2_full","legacy_prolif"))))
tab <- do.call(rbind,fits)
write.table(tab,file.path(out,"PFS_models.tsv"),row.names=FALSE,sep="\t",quote=FALSE)
flow <- aggregate(cbind(n=rep(1,nrow(co)),events=co$event),list(arm=co$arm),sum)
write.table(flow,file.path(out,"arm_counts.tsv"),row.names=FALSE,sep="\t",quote=FALSE)
print(flow)
print(tab[tab$method=="ssGSEA",c("model","term","HR","lower","upper","PH_p")])

ss <- d[d$method=="ssGSEA",]
td <- list()
for(v in c("Th2_full","Th2_candidate8","Th2_remaining")) {
  ss$score <- as.numeric(scale(ss[[v]]))
  fit <- coxph(Surv(PFS_MONTHS,event)~score+tt(score)+strata(arm),data=ss,ties="efron",
               tt=function(x,t,...) x*log((1+t)/7))
  ci <- vcov(fit)
  for (month in c(3,6,12)) {
    weight <- c(1,log((1+month)/7))
    effect <- sum(weight*coef(fit))
    se <- sqrt(as.numeric(t(weight)%*%ci%*%weight))
    td[[length(td)+1]] <- data.frame(panel=v,month,n_risk=sum(ss$PFS_MONTHS>=month),
      HR=exp(effect),lower=exp(effect-1.96*se),upper=exp(effect+1.96*se),
      p_time_interaction=summary(fit)$coefficients["tt(score)",5])
  }
}
write.table(do.call(rbind,td),file.path(out,"PFS_time_varying.tsv"),row.names=FALSE,sep="\t",quote=FALSE)

