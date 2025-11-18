
#
rm(list = ls())
setwd("D:\\1_Project_杂\\10.神母reset\\39.GSE73517_SUBTPYE")

load("GSE73517_clin2.rdata")
colnames(GSE73517_clin2)[8] <- "cluster"
table(GSE73517_clin2$mycn_status,GSE73517_clin2$cluster)

fisher.test(table(GSE73517_clin2$mycn_status,GSE73517_clin2$cluster))

data <- data.frame(Cluster1=c(1,13),
                   Cluster2=c(31,19),
                   Cluster3=c(1,40),
                   row.names = c('MYCN-amplified','MYCN-nonamplified'))
fisher.test(data)#6.811e-11
table(GSE73517_clin2$cluster)

data2 <- data.frame(Cluster1=c(1/14,13/14),
                    Cluster2=c(31/50,19/50),
                    Cluster3=c(1/41,10/41),
                    row.names = c('MYCN-amplified','MYCN-nonamplified'))
data2 <- round(data2,4)
library(tidyr)
data3 <- gather(data2,'Subtype','Value')
data3$Result <- rep(c('MYCN-amplified','MYCN-nonamplified'),3)

library(ggplot2)
ggplot(data3,aes(Subtype,Value,fill=Result))+
  geom_bar(stat = 'identity',color='#303030')+
  theme_bw()+
  scale_fill_brewer(palette = 'Set3')+
  ggtitle('p-value = 6.811e-11')+theme(plot.title = element_text(hjust = 0.5))+
  xlab('Group')+ylab('Percentage')+labs(fill='Responder')
ggsave('MYCN.pdf',width = 4,height = 5)
dev.off()

#end
