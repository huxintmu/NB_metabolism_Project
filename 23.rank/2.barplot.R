
#
rm(list = ls())
setwd("D:\\1A_project\\4.对外合作项目\\15.神母_铁死亡_氨基酸\\41.RF")

df <- data.table::fread("importance.txt",data.table = F)
rownames(df) <- df[,1]
df <- df[,c(1,4)]
colnames(df) <- c("gene","importance")
#df2$gene <- factor(df2$gene,levels = c(1,2,3,4))
df2 <- df[order(df$importance,decreasing = T),]
#df2$gene <- paste0("")

library(ggplot2)
#importance
p <- ggplot(df2,aes(gene,importance))
#p+geom_bar(stat = 'identity')
#p+geom_bar(stat = 'identity',fill="grey",colour='red')
p+geom_bar(stat = 'identity',aes(fill=gene))+theme(axis.text = element_text(size = 8, angle=60)) 
ggsave("importance.pdf",width = 20,height = 5)

#
