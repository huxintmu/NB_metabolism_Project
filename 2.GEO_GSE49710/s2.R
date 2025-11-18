
#
rm(list=ls())
setwd('D:\\1A_project\\4.对外合作项目\\15.神母_铁死亡_氨基酸\\2.GEO_GSE49710')
options(stringsAsFactors = F)
library(data.table)
library(tibble)
library(dplyr)
library(GEOquery)
#======================================================#
eset <- getGEO(filename = 'GSE62564_series_matrix.txt.gz',getGPL = F)
phe <- pData(eset)
clin <- phe[,c(51,60:62)]
colnames(clin) <- c('Age','OS','OS.time','Gender')
#OS.time由月化年
clin$OS.time <- as.numeric(clin$OS.time)
clin$OS <- as.numeric(clin$OS)
clin$OS.time <- clin$OS.time/365
clin$Age <- as.numeric(clin$Age)
clin$Age <- clin$Age/30
#========================================================#
#合并
load("expr.rdata")
rownames(clin) <- colnames(expr)[2:499]

library(magrittr)
library(tidyr)
library(dplyr)
library(tibble)

expr2 <- expr%>%
  group_by(GeneSymbol)%>%
  summarise_all(max)%>% 
  column_to_rownames(var = 'GeneSymbol')

range(expr2)


x <- intersect(colnames(expr2),rownames(clin))
expr3 <- expr2[,x]
clin <- clin[x,]
GSE49710_expr <- expr3
GSE49710_clin <- clin
save(GSE49710_expr,GSE49710_clin,file = 'GSE49710.rdata')

#end



