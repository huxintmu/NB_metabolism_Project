
#
rm(list = ls())
setwd('C:\\Users\\Administrator\\Desktop\\神母reset\\8.GTEX')
library(data.table)
library(magrittr)
library(tidyr)
library(dplyr)
library(tibble)

expr <- fread('gtex_RSEM_gene_tpm.tsv',h=T,check.names = F)#读入表达文件
ann <- read.table('probeMap_gencode.v23.annotation.gene.probemap',h=T)%>%.[,1:2]#读入注释文件
test <- expr[1:5,1:5]
clin <- fread('GTEX_phenotype.tsv')
table(clin$`_primary_site`)
clin <- clin[clin$`_primary_site`=="Adrenal Gland",]
x <- intersect(colnames(expr),clin$Sample)
expr <- as.data.frame(expr)
expr2 <- expr[,c("sample",x)]

#id转换成gene symbol
expr3 <- expr2%>%
  inner_join(ann,by=c('sample'='id'))%>%
  select(-sample)%>%
  group_by(gene)%>%
  summarise_all(max)%>% ##重复基因取最大值max；平均值用mean
  column_to_rownames(var = 'gene')

rm(expr)
rm(expr2)
#过滤掉在所有样本中没有表达值的gene
#y <- apply(expr3, 1, function(x) sum(x==0) < ncol(expr3)*0.7)#在70%样本中不表达的RNA
#table(y)
#expr4 <- expr3[y,]
expr4 <- expr3
#保存所有RNA的表达数据
GTEX_expr <- expr4
range(GTEX_expr)
save(GTEX_expr,file = 'GTEX_expr.rdata')
#end
