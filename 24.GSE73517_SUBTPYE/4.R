
#
rm(list = ls())
setwd("D:\\1_Project_杂\\10.神母reset\\39.GSE73517_SUBTPYE")

load("GSE73517_clin2.rdata")
colnames(GSE73517_clin2)[8] <- "cluster"

table(GSE73517_clin2$Chr_17q_status,GSE73517_clin2$cluster)

fisher.test(table(GSE73517_clin2$Chr_17q_status,GSE73517_clin2$cluster))

data <- data.frame(Cluster1=c(10,1,10),
                   Cluster2=c(32,9,9),
                   Cluster3=c(10,3,28),
                   row.names = c('17q-gain','17q-normal','17q-whole gain'))
fisher.test(data)#2.608e-05
table(GSE73517_clin2$cluster)
data2 <- data.frame(Cluster1=c(10/14,1/14,3/14),
                    Cluster2=c(32/50,9/50,9/50),
                    Cluster2=c(10/41,3/41,28/41),
                    row.names = c('17q-gain','17q-normal','17q-whole gain'))
data2 <- round(data2,4)
library(tidyr)
data3 <- gather(data2,'Subtype','Value')
data3$Result <- rep(c('17q-gain','17q-normal','17q-whole gain'),3)

library(ggplot2)
ggplot(data3,aes(Subtype,Value,fill=Result))+
  geom_bar(stat = 'identity',color='#303030')+
  theme_bw()+
  scale_fill_brewer(palette = 'Set3')+
  ggtitle('p-value = 2.608e-05')+theme(plot.title = element_text(hjust = 0.5))+
  xlab('Group')+ylab('Percentage')+labs(fill='Responder')
ggsave('17q.pdf',width = 4,height = 5)
dev.off()

#end
