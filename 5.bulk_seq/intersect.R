
#
rm(list = ls())
setwd("D:\\1A_project\\4.对外合作项目\\15.神母_铁死亡_氨基酸\\5.bulk_seq")

load("AE.rdata")
load("GSE49710.rdata")
load("TARGET.rdata")

com_gene <- Reduce(intersect,list(rownames(AE_expr),
                                  rownames(GSE49710_expr),
                                  rownames(TARGET_expr)))

AE_expr <- na.omit(AE_expr[com_gene,])
save(AE_expr,file = "AE_expr.rdata")
save(AE_clin,file = "AE_clin.rdata")

GSE49710_expr <- na.omit(GSE49710_expr[com_gene,])
save(GSE49710_expr,file = "GSE49710_expr.rdata")
save(GSE49710_clin,file = "GSE49710_clin.rdata")

TARGET_expr <- na.omit(TARGET_expr[com_gene,])
save(TARGET_expr,file = "TARGET_expr.rdata")
save(TARGET_clin,file = "TARGET_clin.rdata")

#end
