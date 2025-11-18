
#
rm(list = ls())
setwd('C:\\Users\\Administrator\\Desktop\\神母reset\\11.亚型森林图')

load('clinical2.rdata')
pre_cox <- clinical2[,c(1,3,4,6)]
pre_cox <- na.omit(pre_cox)
#colnames(pre_cox)[colnames(pre_cox)=="pca.score_Level"] <- "Level"
#pre_cox$Age <- as.factor(ifelse(pre_cox$Age<=60,'<=60','>60'))
#pre_cox$Stage[pre_cox$Stage=='Stage I'] <- 'Stage I/II'
#pre_cox$Stage[pre_cox$Stage=='Stage II'] <- 'Stage I/II'
#pre_cox$Stage[pre_cox$Stage=='Stage III'] <- 'Stage III/IV'
#pre_cox$Stage[pre_cox$Stage=='Stage IV'] <- 'Stage III/IV'

#pre_cox <- pre_cox[,-c(4:7)]
#table(pre_cox$Grade)
#pre_cox$Grade[pre_cox$Grade==""] <- NA
#pre_cox <- na.omit(pre_cox)

table(pre_cox$Subtype)
pre_cox$Subtype[pre_cox$Subtype=="C1"] <- "2_C1"
pre_cox$Subtype[pre_cox$Subtype=="C2"] <- "3_C2"
pre_cox$Subtype[pre_cox$Subtype=="C3"] <- "1_C3"

#pre_cox$Subtype[pre_cox$Subtype=="C1"] <- "6_C1"
#pre_cox$Subtype[pre_cox$Subtype=="C2"] <- "3_C2"
#pre_cox$Subtype[pre_cox$Subtype=="C3"] <- "5_C3"
#pre_cox$Subtype[pre_cox$Subtype=="C4"] <- "4_C4"
#pre_cox$Subtype[pre_cox$Subtype=="C5"] <- "2_C5"
#pre_cox$Subtype[pre_cox$Subtype=="C6"] <- "1_C6"



library(survival)
library(survminer)
pre_cox$OS <- as.numeric(pre_cox$OS)
pre_cox$OS.time <- as.numeric(pre_cox$OS.time)

colnames(pre_cox)
#对如下变量做多因素cox回归分析
covariates <- c("Subtype")
#构建生存分析的公式
s=as.formula(paste('Surv(OS.time,OS)~', paste(covariates,collapse = "+")))
#cox回归分析
model <- coxph(s, data = pre_cox )
ggforest(model, data = pre_cox, 
         main = "Hazard ratio", 
         cpositions = c(0.10, 0.22, 0.4), 
         fontsize = 1.0, 
         refLabel = "1", noDigits = 4)

#保存到pdf文件中
ggsave(file="ggforest.pdf",width=8,height = 5)
dev.off()

#end

