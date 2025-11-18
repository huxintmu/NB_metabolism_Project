
#
rm(list = ls())
setwd("C:\\Users\\Administrator\\Desktop\\神母reset\\17.C2C3_DEG")

load("c2c3_clin.rdata")
load("c2c3_expr.rdata")

gtf_mRNA <- data.table::fread('gtfmRNA22.txt',data.table = F)[[3]]
gtf_lncRNA <- data.table::fread('gtflncRNA22.txt',data.table = F)[[3]]

#提取到mRNA
mRNA_expr <- c2c3_expr[rownames(c2c3_expr)%in%gtf_mRNA,]#15015
range(mRNA_expr)
TCGA_mRNA <- mRNA_expr
save(TCGA_mRNA,file = 'TCGA_mRNA.rdata')

#提取到lncRNA
lncRNA_expr <- c2c3_expr[rownames(c2c3_expr)%in%gtf_lncRNA,]#116
TCGA_lncRNA <- lncRNA_expr
save(TCGA_lncRNA,file = 'TCGA_lncRNA.rdata')

#end




