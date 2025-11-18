
#
rm(list = ls())
setwd("D:\\1A_project\\4.对外合作项目\\15.神母_铁死亡_氨基酸\\2.GEO_GSE49710")
library(stringr)
#library(AnnoProbe)
#library(GEOquery)
library(limma)

raw_dir = "GSE49710RAW/"
raw_datas = paste0(raw_dir,"/",dir(raw_dir))

x <- read.maimages(raw_datas,
                   source="agilent", 
                   green.only=TRUE,
                   other.columns = "gIsWellAboveBG")

dim(x)
y <- backgroundCorrect(x, method="normexp")
y <- normalizeBetweenArrays(y, method="quantile")
class(y)
Control <- y$genes$ControlType==1L;table(Control)
NoSymbol <- is.na(y$genes$ProbeName);table(NoSymbol)
IsExpr <- rowSums(y$other$gIsWellAboveBG > 0) >= 16;table(IsExpr)
Isdup <- duplicated(y$genes$ProbeName);table(Isdup)
yfilt <- y[!Control & !NoSymbol & IsExpr & !Isdup, ]
dim(yfilt)
exp = yfilt@.Data[[1]]
boxplot(exp)
exp[1:2,1:2]
colnames(exp) = sapply(colnames(exp), function(x)unlist(strsplit(x,'_'))[1])
colnames(exp) = sapply(colnames(exp), function(x)unlist(strsplit(x,'//'))[2])

#给表达矩阵添加行名
anno = yfilt$genes
nrow(anno);nrow(exp)
rownames(exp)=rownames(anno)
ids = unique(anno$ProbeName)
exp = exp[!duplicated(anno$ProbeName),]
rownames(exp) = ids
exp[1:4,1:4]

#读入基因注释文件转换基因ID
library(data.table)
ann <- fread('GPL16876-29646.txt',data.table = F,skip = 16)[,c(5,18)]
ann <- ann[ann$GeneSymbol!="",]

expr <- merge(ann,exp,by.x = 1,by.y = 0)
expr <- expr[,-1]
range(expr[,2:31])
save(expr,file = "expr.rdata")

#end

