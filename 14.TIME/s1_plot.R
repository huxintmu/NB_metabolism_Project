
rm(list = ls())
setwd("C:\\Users\\Administrator\\Desktop\\神母reset\\16.TIME")

library(utils)
#rforge <- "http://r-forge.r-project.org"
#install.packages("estimate", repos=rforge, dependencies=TRUE)
#install.packages("R.utils")
library(GSVA)
library(ComplexHeatmap)
source("pheatmap_translate.R") # 如果不想放弃较老版本的R及其对应的老ComplexHeatmap，可以只加载新版ComplexHeatmap里的这个函数，该脚本出自2.9.4版ComplexHeatmap
library(circlize)
library(viridis)
library(gplots)
library(data.table)
library(estimate)
source("annTrackScale.R") # 加载函数，对数值进行标准化并对极端值做截断
Sys.setenv(LANGUAGE = "en") #显示英文报错信息
options(stringsAsFactors = FALSE) #禁止chr转成factor

# 加载自定义函数
standarize.fun <- function(indata=NULL, halfwidth=NULL, centerFlag=T, scaleFlag=T) {  
  outdata=t(scale(t(indata), center=centerFlag, scale=scaleFlag))
  if (!is.null(halfwidth)) {
    outdata[outdata>halfwidth]=halfwidth
    outdata[outdata<(-halfwidth)]= -halfwidth
  }
  return(outdata)
}

#利用PCA计算MeTIL得分
#参考文献：Jeschke J, Bizet M, Desmedt C et al. DNA methylation-based immune response signature improves patient diagnosis in multiple cancers, Journal of Clinical Investigation 2017;127:3090-3102.

# 读入用MOVICS获取的muscle-invasive bladder cancer (MIBC)亚型
load("c2c3_clin.rdata")
TCGA_clin2 <- c2c3_clin
ccc <- as.data.frame(TCGA_clin2[,c(6)])
rownames(ccc) <- rownames(TCGA_clin2)
colnames(ccc) <- "Group"
annCol.tcga <- ccc
#annCol.tcga <- annCol.tcga[order(annCol.tcga$Group),] 

# 读取450K甲基化数据
# 甲基化数据只要用到5个探针的marker就可以，所以这里我的输入数据是简化的，方便传输
#meth <- fread("TCGA-BLCA.methylation450.tsv.gz",sep = "\t",check.names = F,stringsAsFactors = F,header = T,data.table = F)
#rownames(meth) <- meth[,1]; meth <- as.data.frame(na.omit(meth[,-1]))

# 匹配亚型
#colnames(meth) <- substr(colnames(meth), start = 1,stop = 16)
#meth <- meth[,which(substr(colnames(meth), 14, 15) == "01")]
#meth[1:5,1:5]
#x <- intersect(rownames(annCol.tcga),colnames(meth))
#meth <- meth[,x] 

#annCol.tcga2 <- annCol.tcga
#annCol.tcga2$sample <- rownames(annCol.tcga)
#annCol.tcga2 <- annCol.tcga2[order(annCol.tcga2$Group),]
#annCol.tcga2 <- annCol.tcga2[x,]
#annCol.tcga2 <- annCol.tcga2[order(annCol.tcga2$Group),]
#annCol.tcga <- as.data.frame(annCol.tcga2[,-2])
#rownames(annCol.tcga) <- rownames(annCol.tcga2)
#colnames(annCol.tcga) <- "Group"

#MeTIL.marker <- c("cg20792833","cg20425130","cg23642747","cg12069309","cg21554552")
#meth.metil <- na.omit(meth[MeTIL.marker,])
#MeTIL <- na.omit(meth[MeTIL.marker,])
#MeTIL <- t(scale(t(MeTIL)))

# 计算MeTIL得分
#pca.MeTIL <- prcomp(MeTIL,center = F,scale. = F)
#MeTIL <- pca.MeTIL$rotation[,1]
#annCol.tcga$MeTIL <- MeTIL

#rm(meth)
#计算免疫微环境
#使用curated免疫签名，包括22个CIBERSORT签名以及2个MCPcounter签名
#参考文献：Xiao Y, Ma D, Zhao S, et al. Multi-Omics Profiling Reveals Distinct Microenvironment Characterization and Suggests Immune Escape Mechanisms of Triple-Negative Breast Cancer. Clin Cancer Res. 2019
# 加载表达数据
load("c2c3_expr.rdata")
TCGA_expr2 <- c2c3_expr
range(TCGA_expr2)#已经log2
TCGA_expr2 <- c2c3_expr
x <- intersect(rownames(annCol.tcga),colnames(TCGA_expr2))
tpm <- TCGA_expr2[,x]#表达矩阵也要和前面的样本数一致

immune.signature <- read.table("Curated_Immune_Cell_Signature.txt",sep = "\t",check.names = F,stringsAsFactors = F,header = T,row.names = NULL)

# 构建计算GSVA的列表
cell.type <- unique(immune.signature$CellType)
immune.sig.ccr <- list()
for (i in cell.type) {
  immune.sig.ccr[[i]] <- immune.signature[which(immune.signature$CellType == i),"Symbol"]
}

# 免疫检查点相关基因
imm.targets <- c("CD274","PDCD1","CD247","PDCD1LG2","CTLA4","TNFRSF9","TNFRSF4","TLR9") 

# 免疫细胞的排序
immune.sig.ccr.order <- c("T.cells.CD8", 
                          "T.cells.regulatory..Tregs.",
                          "T.cells.CD4.naive",
                          "T.cells.follicular.helper",
                          "B.cells.naive",
                          "B.cells.memory",
                          "T.cells.gamma.delta",
                          "Dendritic.cells.activated",
                          "Macrophages.M1",
                          "NK.cells.activated",
                          "Plasma.cells",
                          "T.cells.CD4.memory.resting",
                          "T.cells.CD4.memory.activated",
                          "Mast.cells.activated",
                          "NK.cells.resting",
                          "Macrophages.M0",
                          "Macrophages.M2",
                          "Eosinophils",
                          "Monocytes",
                          "Dendritic.cells.resting",
                          "Mast.cells.resting",
                          "Neutrophils",
                          "Endothelial cells",
                          "Fibroblasts")

# 计算immune/stromal得分
#注意此处输入文件应该是log2（tpm+1），由于tpm已经log2了，这里无需再次log2
#indata <- log2(tpm + 1)
indata <- tpm 
# 保存到文件
write.table(indata,file = "TCGA_log2TPM_hugo.txt",sep = "\t",row.names = T,col.names = NA,quote = F)

filterCommonGenes(input.f = "TCGA_log2TPM_hugo.txt" , output.f="TCGA_log2TPM_hugo_ESTIMATE.txt", id="GeneSymbol")

estimateScore("TCGA_log2TPM_hugo_ESTIMATE.txt","TCGA_log2TPM_hugo_estimate_score.txt", platform="affymetrix")

est.tcga <- read.table(file = "TCGA_log2TPM_hugo_estimate_score.txt",header = T,row.names = NULL,check.names = F,stringsAsFactors = F,sep = "\t")
rownames(est.tcga) <- est.tcga[,2]; colnames(est.tcga) <- est.tcga[1,]; est.tcga <- est.tcga[-1,c(-1,-2)];
est.tcga <- sapply(est.tcga, as.numeric); rownames(est.tcga) <- c("StromalScore","ImmuneScore","ESTIMATEScore","TumorPurity"); est.tcga.backup = as.data.frame(est.tcga); colnames(est.tcga.backup) <- colnames(indata)

# 对数值进行标准化并对极端值做截断
est.tcga <- annTrackScale(indata = est.tcga, halfwidth = 2, poolsd = F); est.tcga <- as.data.frame(t(est.tcga)) 
rownames(est.tcga) <- colnames(tpm)

tcga.immune.gsva <- gsva(as.matrix(tpm),
                         immune.sig.ccr,
                         method = "gsva")

#开始画图
#用complexheatmap里的pheatmap分别画三个热图，然后拼在一起

# 设置颜色
clust.col <- c("#DD492E","#40548A","#32A087","#EC7D21")
heatmap.BlBkRd <- c("#54FEFF","#32ABAA","#125456","#000000","#510000","#A20000","#F30000")
blue <- "#5bc0eb"
gold <- "#ECE700"
cyan <- "#00B3D0"

annCol.tcga$ImmuneScore <- as.numeric(est.tcga[rownames(annCol.tcga),"ImmuneScore"])
annCol.tcga$StromalScore <- as.numeric(est.tcga[rownames(annCol.tcga),"StromalScore"])
annCol.tcga <- annCol.tcga[order(annCol.tcga$Group),]
table(annCol.tcga$Group)
colnames(annCol.tcga)[1] <- "Group"

annColors.tcga <- list() # 构建热图的图例颜色
annColors.tcga[["Group"]] <- c("C2" = clust.col[1],
                               "C3" = clust.col[2])
annColors.tcga[["ImmuneScore"]] <- inferno(64)
annColors.tcga[["StromalScore"]] <- viridis(64)

## 热图1：免疫检查点基因表达
indata <- tpm[intersect(rownames(tpm),imm.targets),]
hm1 <- pheatmap(standarize.fun(indata[imm.targets,rownames(annCol.tcga)],halfwidth = 2), 
                border_color = NA, 
                annotation_col = annCol.tcga[,c("Group","StromalScore","ImmuneScore")],
                annotation_colors = annColors.tcga[c("Group","StromalScore","ImmuneScore")],
                color = colorpanel(64,low=blue,mid = "black",high=gold),
                show_rownames = T, 
                show_colnames = F, 
                cellheight = 12, 
                gaps_col = 142,
                cellwidth = 1.5, 
                name = "ICI", 
                cluster_rows = F, 
                cluster_cols = F) 

#pdf("CheckPoint_heatmap.pdf",width = 10,height = 10)
hm1



## 热图2：肿瘤免疫微环境富集得分
hm2 <- pheatmap(standarize.fun(tcga.immune.gsva[immune.sig.ccr.order,rownames(annCol.tcga)],halfwidth = 1), # 富集得分标准化并排序
                border_color = NA,
                color = NMF:::ccRamp(x = heatmap.BlBkRd,n = 64),
                gaps_row = c(14,22), 
                show_rownames = T,
                show_colnames = F,
                cellheight = 12,
                gaps_col = 142,
                cellwidth = 1.5,
                name = "TIME",
                cluster_rows = F,
                cluster_cols = F)

#pdf("TIMEheatmap.pdf",width = 10,height = 10)
hm2



# 合并热图并输出
pdf("TIME_group.pdf",width = 10,height = 10)
draw(hm1 %v% hm2 , 
     heatmap_legend_side = "right", 
     annotation_legend_side = "right")
invisible(dev.off())

save(indata,tcga.immune.gsva,est.tcga,file = "pre_Pvalue.rdata")

#end

