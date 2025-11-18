
#
rm(list = ls())
setwd("D:\\1A_project\\4.对外合作项目\\15.神母_铁死亡_氨基酸\\3.ArrayExpress_8248")

exp <- data.table::fread("expression_values.txt",data.table = F)
sdrf <- data.table::fread("E-MTAB-8248.sdrf.txt",data.table = F)
ann <- data.table::fread("GPL16876-29646.txt",data.table = F)[,c(5,18)]

expr2 <- merge(ann,exp,by=1,all = F)[,-1]
expr3 <- expr2[expr2$GeneSymbol!="",]

library(magrittr)
library(tidyr)
library(dplyr)
library(tibble)

expr4 <- expr3%>%
  group_by(GeneSymbol)%>%
  summarise_all(max)%>% 
  column_to_rownames(var = 'GeneSymbol')
range(expr4)

clin <- sdrf[,c(1,4,10,15,25)]
colnames(clin) <- c("Sample","Age","OS","OS.time","Stage")
clin$Age <- clin$Age/30
rownames(clin) <- clin[,1]
clin <- clin[,c(1,3,4,2,5)]
x <- intersect(rownames(clin),colnames(expr4))

AE_expr <- expr4[,x]
AE_clin <- clin[x,]
save(AE_expr,AE_clin,file = "AE.rdata")

#end


