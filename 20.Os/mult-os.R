
#
#
rm(list = ls())
setwd("C:\\Users\\Administrator\\Desktop\\神母reset\\27.Os")

load("rs_RSF.rdata")

a1 <- rs_RSF[["AE"]]
a2 <- rs_RSF[["TARGET"]]



#--------------------------------------------------#
library(survival)
library(survminer)

cut <- surv_cutpoint(a1,'OS.time','OS','RS',minprop = 0.3)
cat <- surv_categorize(cut) 

a=cut[["cutpoint"]][["cutpoint"]]##surv_cutpoint决定最佳截断点
a
table(cat$RS)

fit <- survfit(Surv(OS.time,OS)~RS,cat)
surv_pvalue(fit,cat)
#p < 0.0001
##KM 记住上面输出的HR和logrank P
pdf(file = 'KM-AE.pdf',height = 5,width = 5,onefile = F)
ggsurvplot(fit,data=cat,
           palette= c("red","steelblue"),
           conf.int=FALSE,size=1.2,#线条粗细
           pval='logrank test\np < 0.0001', ##这里写上你的注释
           legend.labs=c("High","Low"), 
           legend.title="Risk",
           xlab="Time(years)",
           risk.table=TRUE,
           break.time.by = 2,
           risk.table.title="Number at risk",
           risk.table.height=.3,
           risk.table.y.text = FALSE)
dev.off()



#--------------------------------------------------#
library(survival)
library(survminer)

cut <- surv_cutpoint(a2,'OS.time','OS','RS',minprop = 0.3)
cat <- surv_categorize(cut) 

a=cut[["cutpoint"]][["cutpoint"]]##surv_cutpoint决定最佳截断点
a
table(cat$RS)

fit <- survfit(Surv(OS.time,OS)~RS,cat)
surv_pvalue(fit,cat)
#p < 0.0001
##KM 记住上面输出的HR和logrank P
pdf(file = 'KM-TARGET.pdf',height = 5,width = 5,onefile = F)
ggsurvplot(fit,data=cat,
           palette= c("red","steelblue"),
           conf.int=FALSE,size=1.2,#线条粗细
           pval='logrank test\np = 0.00017', ##这里写上你的注释
           legend.labs=c("High","Low"), 
           legend.title="Risk",
           xlab="Time(years)",
           risk.table=TRUE,
           break.time.by = 2,
           risk.table.title="Number at risk",
           risk.table.height=.3,
           risk.table.y.text = FALSE)
dev.off()


#end

