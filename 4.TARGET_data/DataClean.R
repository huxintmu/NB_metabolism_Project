
#
rm(list = ls())
setwd('D:\\1A_project\\4.对外合作项目\\15.神母_铁死亡_氨基酸\\4.TARGET_data')
library(data.table)
library(magrittr)
library(tidyr)
library(dplyr)
library(tibble)

expr <- fread('TARGET-NBL.htseq_fpkm.tsv',h=T,check.names = F)#读入表达文件
ann <- read.table('gencode.v22.annotation.gene.probeMap',h=T)%>%.[,1:2]#读入注释文件

#id转换成gene symbol
expr2 <- expr%>%
  inner_join(ann,by=c('Ensembl_ID'='id'))%>%
  select(-Ensembl_ID)%>%
  group_by(gene)%>%
  summarise_all(max)%>% ##重复基因取最大值max；平均值用mean
  column_to_rownames(var = 'gene')

#去掉正常样本
expr3 <- expr2[,substr(colnames(expr2),14,15)!='11']
#过滤掉在所有样本中没有表达值的gene
expr4 <- expr3[rowMeans(expr3)>0,]
#FPKM转化为TPM
fpkmToTpm <- function(fpkm){exp(log(fpkm) - log(sum(fpkm)) + log(1e6))}
expr4 <- 2^expr4-1
expr4 <- apply(expr4,2,fpkmToTpm)

#保存所有RNA的表达数据
all_expr <- as.data.frame(expr4)
save(all_expr,file = 'all_expr.rdata')

#==========================================#
#===========读取并整理临床文件=============#
#==========================================#
rm(list = ls())
sur <- read.table('TARGET-NBL.survival.tsv',h=T,check.names = F)
##这里的OS.time是以天为单位的，转化为以年为单位
sur$OS.time <- sur$OS.time/365
sur <- sur[,-3]
#去掉生存时间或者生存状态是NA的样本
sur <- na.omit(sur)#这里没有发现

clin <- fread('TARGET-NBL.clinical.tsv')
colnames(clin)
#选择自己想要的临床性状

clin <- clin[,c(1,6,3,24,14)]
colnames(clin) <- c('sample','Age','Gender',"COG_Risk_Group",'Stage')
#下面这行代码的意思是按照自己喜欢的顺序重排临床性状
clin <- clin[,c(1,2,3,5,4)]
#合并sur和clin
clinical<-merge(sur,clin,by='sample',all=F)

#开始整理其他临床性状，这步最繁琐
table(clinical$Age)#年龄中发现没有NA
table(clinical$Gender)#性别中没有发现NA


#到此为止，临床数据都整理好了
save(clinical,file='clinical.rdata')

#===临床文件和表达矩阵取交集===#
rm(list = ls())

load('all_expr.rdata')
load('clinical.rdata')
rownames(clinical) <- clinical[,1]
com_sam  <- Reduce(intersect,list(rownames(clinical),colnames(all_expr)))

#这里可以看到既有临床数据又有表达矩阵的样本是150个
LIHC_tpm_allRNA <- all_expr[,com_sam]
dim(LIHC_tpm_allRNA)
range(LIHC_tpm_allRNA)
LIHC_tpm_allRNA <- as.data.frame(LIHC_tpm_allRNA)

LIHC_clinical <- clinical[com_sam,]

TCGA_expr <- LIHC_tpm_allRNA
range(TCGA_expr)#TPM
TCGA_clin <- LIHC_clinical
identical(rownames(TCGA_clin),colnames(TCGA_expr))

TCGA_expr <- log2(TCGA_expr+1)
range(TCGA_expr)

TARGET_expr <- TCGA_expr
TARGET_clin <- TCGA_clin
#保存一下
save(TARGET_expr,TARGET_clin,file = 'TARGET.rdata')

#end
