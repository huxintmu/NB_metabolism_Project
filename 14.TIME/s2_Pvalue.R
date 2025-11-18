
#
#
rm(list = ls())
setwd("C:\\Users\\Administrator\\Desktop\\神母reset\\16.TIME")

load("pre_Pvalue.rdata")
load("c2c3_clin.rdata")

TCGA_clin2 <- c2c3_clin
x <- intersect(rownames(TCGA_clin2),rownames(est.tcga))
TCGA_clin3 <- TCGA_clin2[x,]
colnames(TCGA_clin3)[6] <- "Group"

#est
est_all <- merge(TCGA_clin3,est.tcga,by=0)
#est_all$StromalScore
#est_all$ImmuneScore
colnames(est_all)[7] <- "Group"

#加载R包
library(ggplot2)
library(ggpubr)
library(ggsci)

#ICI
ICI_all <- merge(t(indata),TCGA_clin3,by=0)
ICI_all <- ICI_all[,c(1,15,2:9)]#第一列是行名，第二列是分组，后面是基因
rownames(ICI_all) <- ICI_all[,1]
ICI_all <- ICI_all[,-1]

for (i in colnames(ICI_all)[2:9]) {
  ggplot(ICI_all,aes(Group,ICI_all[,i],fill=Group))+ 
    scale_fill_manual(values = c("red","steelblue")) + #用自定义颜色填充
    geom_boxplot(notch = TRUE, outlier.size = -1,color="black", lwd=0.5, alpha = 0.5) +
    geom_point(shape = 21, size=1.5,
               position = position_jitterdodge(), 
               color="black", alpha = 0.9) +
    xlab('')+ylab('log2 ( TPM + 1 )')+
    stat_compare_means(label.y = 1)
  ggsave(paste0(i,"_ICI_.pdf"),width=4,height=5)
}


#TIME

TIME_all <- merge(t(tcga.immune.gsva),TCGA_clin3,by=0)
TIME_all <- TIME_all[,c(1,31,2:25)]#第一列是行名，第二列是分组，后面是基因
rownames(TIME_all) <- TIME_all[,1]
TIME_all <- TIME_all[,-1]

for (i in colnames(TIME_all)[2:25]) {
  ggplot(TIME_all,aes(Group,TIME_all[,i],fill=Group))+ 
    scale_fill_manual(values = c("red","steelblue")) + #用自定义颜色填充
    geom_boxplot(notch = TRUE, outlier.size = -1,color="black", lwd=0.5, alpha = 0.5) +
    geom_point(shape = 21, size=1.5,
               position = position_jitterdodge(), 
               color="black", alpha = 0.9) +
    xlab('')+ylab('Infiltrating Abundance')+
    stat_compare_means(label.y = 1)
  ggsave(paste0(i,"_TIME_.pdf"),width=4,height=5)
}


#