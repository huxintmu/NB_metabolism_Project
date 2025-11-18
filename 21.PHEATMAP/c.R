
###开始
rm(list = ls())
setwd('C:\\Users\\Administrator\\Desktop\\神母reset\\28.PHEATMAP')
#================================#
gene <- read.table("output_multiCox.txt",h=T)
#load("prog_lncRNA.rdata")
load("TCGA_clin2.rdata")
load("GSE49710_expr.rdata")
TCGA_expr <- GSE49710_expr
range(TCGA_expr)

gene <- gene$id
model_expr <- TCGA_expr[gene,]

expr <- model_expr
clin <- TCGA_clin2[,-c(1,2)]

clin <- clin[order(clin$RS,decreasing = T),]

table(clin$Group)
#================================#

pre_heatdata <- t(scale(t(expr[,rownames(clin)])))
pre_heatdata[pre_heatdata>1] <-1###这里的数值自己调，哪个好看就怎么来
pre_heatdata[pre_heatdata< -1] <--1###这里的数值自己调，哪个好看就怎么来


annColors <- list()
annColors[['Group']] <- c('High'='orange','Low'='steelblue')

library(pheatmap)
pdf(file="pheatmap.pdf",width = 8,height = 8)
pheatmap(pre_heatdata,
         #color = colorRampPalette(c('navy','white','firebrick3'))(1000),
         annotation_col = clin,
         annotation_colors = annColors,
         gaps_col = 154,
         treeheight_row = 30,
         show_rownames = T, 
         show_colnames = F,
         cluster_rows = T,
         cluster_cols = F)
dev.off()
#手动保存成PDF，宽10高8.
###结束



