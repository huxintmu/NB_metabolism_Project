
#
rm(list = ls())
setwd('C:\\Users\\Administrator\\Desktop\\神母reset\\10.cluter_os')

#读取expr和clin
load('Mph_feature.rdata')
load("GSE49710_clin.rdata")

LIHC_clin <- GSE49710_clin
LIHC_expr <- Mph_feature
identical(colnames(LIHC_expr),rownames(LIHC_clin))

clinical <- LIHC_clin
tcga_mRNA <- LIHC_expr

data <- as.matrix(tcga_mRNA)
range(data)

#聚类
library(ConsensusClusterPlus)
cc <- ConsensusClusterPlus(data, 
                           maxK = 9, 
                           reps = 1000, 
                           pItem = 0.8, 
                           pFeature = 1, 
                           clusterAlg = "km", 
                           distance = "euclidean",
                           seed = 202405,
                           title = "聚类结果",
                           plot = "pdf") 

#输出结果
clusterNum=3                  #分几类，根据判断标准判断
cluster=cc[[clusterNum]][["consensusClass"]]
write.table(cluster,file="cluster.txt",sep="\t",quote=F,col.names=F)

cluster <- read.table("cluster.txt")
colnames(cluster) <- c("sample","Subtype")
cluster$Subtype <- paste0("C",cluster$Subtype)

all <- merge(clinical,cluster,by.x =0,by.y = 1)

#os
library("survival")
library("survminer")
all$OS.time=as.numeric(all$OS.time)
all$OS=as.numeric(all$OS)


data.survdiff <- survdiff(data=all,Surv(all$OS.time,all$OS)~Subtype)
p.val = 1 - pchisq(data.survdiff$chisq, length(data.survdiff$n) - 1)
#OS
fit <- survfit(Surv(OS.time,OS) ~ Subtype,data = all)

pdf(file = 'cluster-OS.pdf',height = 6,width = 5.5,onefile = F)
ggsurvplot(
  fit, 
  data = all,
  ggtheme = theme_bw(), 
  conf.int = F,
  censor = F,
  palette = c("#D95F02","#1B9E77","steelblue","pink","black"), 
  #legend.labs=c('C1','C2','C3','C4','C5'),
  #legend.labs=c('C1','C2','C3','C4'),
  #legend.labs=c('C1','C2'),
  legend.labs=c('C1','C2','C3'),
  legend.title = "Subtype",
  font.legend = 11,
  pval = paste(pval = ifelse(p.val < 0.001,"p < 0.001",
                             paste("p = ",round(p.val,3), sep = ""))),
  xlab="Time(years)",
  risk.table=TRUE,
  break.time.by = 3,
  risk.table.title="Number at risk",
  risk.table.height=.3,
  risk.table.y.text = FALSE
)
dev.off()

#保存数据
clinical2 <- all
save(clinical2,file = 'clinical2.rdata')

#end