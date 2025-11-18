
#
rm(list = ls())
setwd('C:\\Users\\Administrator\\Desktop\\神母reset\\15.GSVA')

gsva_data <- data.table::fread("gsva_output.csv",data.table = F)
rownames(gsva_data) <- gsva_data[,1]
gsva_data <- gsva_data[,-1]

load('c2c3_clin.rdata')
colnames(c2c3_clin)[6] <- "Group"

allPheClin_v2 <- c2c3_clin

gsva_data <- gsva_data[,rownames(allPheClin_v2)]
identical(colnames(gsva_data),rownames(allPheClin_v2))

ICI <- as.data.frame(gsva_data)
Mito_cluster <- allPheClin_v2[,c(2,6)]
#排序
Mito_cluster <- Mito_cluster[order(Mito_cluster$Group),]
table(Mito_cluster$Group)
#rownames(Mito_cluster) <- Mito_cluster[,1]
#Mito_cluster <- Mito_cluster[,-1]
#排序
ICI <- ICI[,rownames(Mito_cluster)]
identical(colnames(ICI),rownames(Mito_cluster))

#---------------------------------------------------------------------#


#差异分析
library(limma)
#把之前的结果填到这里
group_list <- factor(rep(c('C2','C3'),c(142,157)))
design <- model.matrix(~0+group_list)
colnames(design) <- levels(group_list)
rownames(design) <- colnames(ICI)
contrast.matrix <- makeContrasts('C2-C3',levels = design)
fit <- lmFit(ICI,design = design)
fit2 <- contrasts.fit(fit,contrast.matrix)
fit2 <- eBayes(fit2)
#输出全部差异结果
alldiff=topTable(fit2,coef = 1,n = Inf)
#根据自己的需求设置筛选条件
sigdiff <- subset(alldiff,P.Value<0.001)
#保存一下
write.csv(sigdiff,'hall_sigdiff.csv')
write.csv(alldiff,'hall_alldiff.csv')


#====================================================================#
#pheatmap
library(pheatmap)

ICI <- ICI[rownames(sigdiff),]

pre_heat <- ICI
#区分不明显用这行代码
pre_heat <- as.data.frame(t(scale(t(pre_heat))))
pre_heat[pre_heat > 1] <-1
pre_heat[pre_heat < -1] <- -1


annColors <- list()
annColors[['Group']] <- c('C2'='steelblue','C3'='seagreen')
Mito_cluster <- Mito_cluster[,-1,drop=F]

pdf("GSVA_heatmap.pdf",height=8,width=12)
pheatmap(pre_heat,
         #color = colorRampPalette(c('skyblue','gray47','red'))(1000),
         annotation_col = Mito_cluster,
         annotation_colors = annColors,
         treeheight_row = 0,
         gaps_col = 142,
         show_rownames = T, 
         show_colnames = F,
         cluster_rows = T,
         cluster_cols = F)
dev.off()

#end

