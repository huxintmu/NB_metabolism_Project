
#
rm(list = ls())
setwd("D:\\1_Project_杂\\10.神母reset\\39.GSE73517_SUBTPYE")

load("GSE73517_clin2.rdata")
colnames(GSE73517_clin2)[8] <- "cluster"
GSE73517_clin2$Stage[GSE73517_clin2$Stage=="Stage2.1"] <- "Stage2"
GSE73517_clin2$Stage[GSE73517_clin2$Stage=="Stage2.2"] <- "Stage2"
table(GSE73517_clin2$Stage,GSE73517_clin2$cluster)

fisher.test(table(GSE73517_clin2$Stage,GSE73517_clin2$cluster),simulate.p.value=TRUE)

data <- data.frame(Cluster1=c(0,0,0,11,3),
                   Cluster2=c(1,1,6,36,6),
                   Cluster3=c(9,8,4,9,11),
                   row.names = c('Stage1','Stage2','Stage3','Stage4','Stage4S'))
fisher.test(data,simulate.p.value=TRUE)#0.0004998
table(GSE73517_clin2$cluster)
data2 <- data.frame(Cluster1=c(0/14,0/14,0/14,11/14,3/14),
                    Cluster2=c(1/50,1/50,6/50,36/50,6/50),
                    Cluster3=c(9/41,8/41,4/41,9/41,11/41),
                    row.names = c('Stage1','Stage2','Stage3','Stage4','Stage4S'))
data2 <- round(data2,4)
library(tidyr)
data3 <- gather(data2,'Subtype','Value')
data3$Result <- rep(c('Stage1','Stage2','Stage3','Stage4','Stage4S'),3)

library(ggplot2)
ggplot(data3,aes(Subtype,Value,fill=Result))+
  geom_bar(stat = 'identity',color='#303030')+
  theme_bw()+
  scale_fill_brewer(palette = 'Set3')+
  ggtitle('p-value = 0.0004998')+theme(plot.title = element_text(hjust = 0.5))+
  xlab('Group')+ylab('Percentage')+labs(fill='Responder')
ggsave('Stage.pdf',width = 4,height = 5)
dev.off()

#end
