
###开始
rm(list = ls())
setwd('C:\\Users\\Administrator\\Desktop\\神母reset\\30.ph')
#================================#
gene <- read.table("output_multiCox.txt",h=T)
load("c2c3_clin.rdata")
load("TCGA_clin2.rdata")
load("GSE49710_expr.rdata")
TCGA_expr <- GSE49710_expr
range(TCGA_expr)

gene <- gene$id
model_expr <- TCGA_expr[gene,]

expr <- model_expr

clin <- TCGA_clin2[,-c(1,2)]
clin2 <- merge(clin,c2c3_clin,by=0)
clin <- clin2[,c(1,5,8,2,3,9)]
rownames(clin) <- clin[,1]
clin <- clin[,-1]

clin <- clin[order(clin$RS,decreasing = T),]

table(clin$Group)
#================================#

pre_heatdata <- t(scale(t(expr[,rownames(clin)])))
pre_heatdata[pre_heatdata>1] <-1###这里的数值自己调，哪个好看就怎么来
pre_heatdata[pre_heatdata< -1] <--1###这里的数值自己调，哪个好看就怎么来


annColors <- list()
annColors[['Group']] <- c('High'='red4','Low'='steelblue')
annColors[['Subtype']] <- c('C2'='orange','C3'='seagreen')
annColors[['Gender']] <- c('F'='pink','M'='blue')

library(pheatmap)
pdf(file="pheatmap.pdf",width = 8,height = 8)
pheatmap(pre_heatdata,
         #color = colorRampPalette(c('navy','white','firebrick3'))(1000),
         annotation_col = clin,
         annotation_colors = annColors,
         gaps_col = 131,
         treeheight_row = 30,
         show_rownames = T, 
         show_colnames = F,
         cluster_rows = T,
         cluster_cols = F)
dev.off()
#手动保存成PDF，宽10高8.
###结束



