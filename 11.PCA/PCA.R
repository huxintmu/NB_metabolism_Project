
#
rm(list = ls())
setwd('C:\\Users\\Administrator\\Desktop\\神母reset\\12.亚型PCA')

load('Mph_feature.rdata')
load('clinical2.rdata')

allPheClin_v2 <- clinical2[order(clinical2$Subtype),]
rownames(allPheClin_v2) <- allPheClin_v2[,1]

#!!!!!!做PCA之前表达矩阵一定要排序！！！！！！！
all_GC_expr <- Mph_feature[,rownames(allPheClin_v2)]
identical(rownames(allPheClin_v2),colnames(all_GC_expr))
range(all_GC_expr)
#用`prcomp`进行PCA分析
#all_GC_expr <- log2(all_GC_expr+1)
#range(all_GC_expr)
#all_GC_expr <- t(scale(t(all_GC_expr)))
expr_df <- t(all_GC_expr)
pca.results <- prcomp(expr_df, center = TRUE, scale. = FALSE)
#定义足够多的颜色，用于展示分组
mycol <- c("#11AA4D","red","#58CDD9","#7A142C","#5D90BA","#431A3D","#91612D","#6E568C","#E0367A","#D8D155","#64495D","#7CC767")

library(ggplot2)
library(plyr)
library(ggord)
#library(yyplot)
#有可能你的网络在安装yyplot时遇到困难，我把geom_ord_ellipse函数单独下载，通过本地进行加载。
#调用yyplot包里的geom_ord_ellipse函数
source('./geom_ord_ellipse.R') #该文件位于当前文件夹

#用ggord画基本PCA图
ggord(pca.results, grp_in = allPheClin_v2$Subtype, repel=TRUE,
      ellipse = F, 
      size = 2, 
      alpha=0.5, 
      cols = mycol[1:length(unique(allPheClin_v2$Subtype))],
      arrow = NULL,txt = NULL) + 
  theme(panel.grid =element_blank()) + 
  geom_ord_ellipse(ellipse_pro = .95, 
                   size=1.5, 
                   lty=1) 
#保存到pdf文件
ggsave("PCA_classic.pdf", width = 6, height = 6)

#end
