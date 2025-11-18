
#
rm(list = ls())
setwd("D:\\1_Project_杂\\10.神母reset\\39.GSE73517_SUBTPYE")

load("GSE73517_clin2.rdata")
colnames(GSE73517_clin2)[8] <- "cluster"

table(GSE73517_clin2$Chr_1p_status,GSE73517_clin2$cluster)

fisher.test(table(GSE73517_clin2$Chr_1p_status,GSE73517_clin2$cluster))

data <- data.frame(Cluster1=c(5,0,9,0),
                   Cluster2=c(33,1,15,1),
                   Cluster3=c(6,0,33,2),
                   row.names = c('1p-deletion','1p-gain','1p-normal','1p-whole gain'))
fisher.test(data)#4.027e-06
table(GSE73517_clin2$cluster)
data2 <- data.frame(Cluster1=c(5/14,0/14,9/14,0/14),
                    Cluster2=c(33/50,1/50,15/50,1/50),
                    Cluster3=c(6/41,0/41,33/41,2/41),
                    row.names = c('1p-deletion','1p-gain','1p-normal','1p-whole gain'))
data2 <- round(data2,4)
library(tidyr)
data3 <- gather(data2,'Subtype','Value')
data3$Result <- rep(c('1p-deletion','1p-gain','1p-normal','1p-whole gain'),3)

library(ggplot2)
ggplot(data3,aes(Subtype,Value,fill=Result))+
  geom_bar(stat = 'identity',color='#303030')+
  theme_bw()+
  scale_fill_brewer(palette = 'Set3')+
  ggtitle('p-value = 4.027e-06')+theme(plot.title = element_text(hjust = 0.5))+
  xlab('Group')+ylab('Percentage')+labs(fill='Responder')
ggsave('1p.pdf',width = 4,height = 5)
dev.off()


