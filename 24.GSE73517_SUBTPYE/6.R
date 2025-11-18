
#
rm(list = ls())
setwd("D:\\1_Project_杂\\10.神母reset\\39.GSE73517_SUBTPYE")

load("GSE73517_clin2.rdata")
colnames(GSE73517_clin2)[8] <- "cluster"
table(GSE73517_clin2$Risk,GSE73517_clin2$cluster)

fisher.test(table(GSE73517_clin2$Risk,GSE73517_clin2$cluster))

data <- data.frame(Cluster1=c(9,3,2),
                   Cluster2=c(40,3,7),
                   Cluster3=c(7,3,31),
                   row.names = c('high-risk','intermediate-risk','low-risk'))
fisher.test(data)#2.982e-10
table(GSE73517_clin2$cluster)
data2 <- data.frame(Cluster1=c(9/14,3/14,2/14),
                    Cluster2=c(40/50,3/50,7/50),
                    Cluster3=c(7/41,3/41,21/41),
                    row.names = c('high-risk','intermediate-risk','low-risk'))
data2 <- round(data2,4)
library(tidyr)
data3 <- gather(data2,'Subtype','Value')
data3$Result <- rep(c('high-risk','intermediate-risk','low-risk'),3)

library(ggplot2)
ggplot(data3,aes(Subtype,Value,fill=Result))+
  geom_bar(stat = 'identity',color='#303030')+
  theme_bw()+
  scale_fill_brewer(palette = 'Set3')+
  ggtitle('p-value = 2.982e-10')+theme(plot.title = element_text(hjust = 0.5))+
  xlab('Group')+ylab('Percentage')+labs(fill='Responder')
ggsave('Risk.pdf',width = 4,height = 5)
dev.off()

#end
