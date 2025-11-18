
#
rm(list = ls())
setwd("D:\\1_Project_杂\\10.神母reset\\39.GSE73517_SUBTPYE")

load("GSE73517_clin2.rdata")
colnames(GSE73517_clin2)[8] <- "cluster"

table(GSE73517_clin2$Chr_11q_status,GSE73517_clin2$cluster)

fisher.test(table(GSE73517_clin2$Chr_11q_status,GSE73517_clin2$cluster))
#0.0007136

data <- data.frame(Cluster1=c(7,5,0,2),
                   Cluster2=c(12,33,1,4),
                   Cluster3=c(10,14,0,17),
                   row.names = c('11q-deletion','11q-normal','11q-whole gain','11q-whole loss'))
fisher.test(data)#0.0007136
table(GSE73517_clin2$cluster)
data2 <- data.frame(Cluster1=c(7/14,5/14,0/14,2/14),
                    Cluster2=c(12/50,33/50,1/50,4/50),
                    Cluster3=c(10/41,14/41,0/41,17/41),
                    row.names = c('11q-deletion','11q-normal','11q-whole gain','11q-whole loss'))
data2 <- round(data2,4)
library(tidyr)
data3 <- gather(data2,'Subtype','Value')
data3$Result <- rep(c('11q-deletion','11q-normal','11q-whole gain','11q-whole loss'),3)

library(ggplot2)
ggplot(data3,aes(Subtype,Value,fill=Result))+
  geom_bar(stat = 'identity',color='#303030')+
  theme_bw()+
  scale_fill_brewer(palette = 'Set3')+
  ggtitle('p-value = 0.0007136')+theme(plot.title = element_text(hjust = 0.5))+
  xlab('Group')+ylab('Percentage')+labs(fill='Responder')
ggsave('11q.pdf',width = 4,height = 5)
dev.off()


