
#
rm(list = ls())
setwd("C:\\Users\\Administrator\\Desktop\\神母reset\\26.os+roc")

library(survival)
library(survminer)

load("rs_RSF.rdata")

TCGA_clin <- rs_RSF[["GSE49710"]]
cut <- surv_cutpoint(TCGA_clin,'OS.time','OS','RS',minprop = 0.3)
cat <- surv_categorize(cut) 

a=cut[["cutpoint"]][["cutpoint"]]##surv_cutpoint决定最佳截断点
a
#-2.304259
table(cat$RS)

fit <- survfit(Surv(OS.time,OS)~RS,cat)
surv_pvalue(fit,cat)
#p < 0.0001

##KM 记住上面输出的HR和logrank P
pdf(file = 'KM-test.pdf',height = 5,width = 5,onefile = F)
ggsurvplot(fit,data=cat,
           palette= c("orange","steelblue"),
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


##ROC
library(timeROC)
predict_1_year<- 1
predict_3_year<- 3
predict_5_year<- 5
ROC<-timeROC(T=TCGA_clin$OS.time,delta=TCGA_clin$OS,
             marker=TCGA_clin$RS,cause=1,
             weighting="marginal",
             times=c(predict_1_year,predict_3_year,predict_5_year),ROC=TRUE)

pdf("ROC-test.pdf",height = 5,width = 5)
plot(ROC,time=predict_1_year,col='#E31A1C',title=FALSE,lwd=5)
plot(ROC,time=predict_3_year,col="steelblue",add=TRUE,title=FALSE,lwd=5)
plot(ROC,time=predict_5_year,col="#FDBF6F",add=TRUE,title=FALSE,lwd=5)
legend("bottomright",
       c(paste("AUC of 1 year survival: ",round(ROC$AUC[1],3)),
         paste("AUC of 3 year survival: ",round(ROC$AUC[2],3)),
         paste("AUC of 5 year survival: ",round(ROC$AUC[3],3))),col=c("#E31A1C","steelblue",'#FDBF6F'),lwd=3)
dev.off()

TCGA_clin$Group <- ifelse(TCGA_clin$RS>a,"High","Low")
TCGA_clin2 <- TCGA_clin
save(TCGA_clin2,file = "TCGA_clin2.rdata")


#end

