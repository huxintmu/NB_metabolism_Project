
#start
rm(list = ls())
setwd('C:\\Users\\Administrator\\Desktop\\神母reset\\22.GSVA_meta')
#环境设置
#options("repos"=c(CRAN="https://mirrors.tuna.tsinghua.edu.cn/CRAN/"))
#options(BioC_mirror="https://mirrors.tuna.tsinghua.edu.cn/bioconductor")
#if(!require("data.table")) install.packages("data.table",update = F,ask = F)
#if(!require("GSVA")) BiocManager::install("GSVA",update = F,ask = F)

### 直接讲解：ssGSEA
### 需要表达量数据和marker数据
### marker数据的获取
### Pan-cancer Immunogenomic Analyses Reveal Genotype-Immunophenotype Relationships and Predictors of Response to Checkpoint Blockade
### https://www.cell.com/cms/10.1016/j.celrep.2016.12.019/attachment/f353dac9-4bf5-4a52-bb9a-775e74d5e968/mmc3.xlsx

### 1.准备细胞marker
cellMarker <- data.table::fread("all_METABOLISM.csv",data.table = F)
cellMarker <-  cellMarker[,c(5,4)]
colnames(cellMarker)[2] <- "celltype"
colnames(cellMarker)[1] <- "Metagene"

cellMarker <- lapply(split(cellMarker,cellMarker$celltype), function(x){
  dd = x$Metagene
  unique(dd)
})

save(cellMarker,file = "cellMarker_ssGSEA.Rdata")

### 2.准备表达量矩阵
### 行是基因，列是样本
load('GSE49710_expr.rdata')
TCGA_expr <- GSE49710_expr
range(TCGA_expr)

expr <- TCGA_expr
expr <- as.matrix(expr)

### 3.使用ssGSEA量化免疫浸润
library(GSVA)
gsva_data <- gsva(expr,cellMarker, method = "ssgsea")
save(gsva_data,file = 'gsva_data.rdata')

#end




