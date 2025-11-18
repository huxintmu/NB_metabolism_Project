
#
rm(list = ls())
setwd("D:\\1_Project_杂\\10.神母reset\\40.C2C3小分子药物")

load("c2c3_expr.rdata")
load("c2c3_clin.rdata")

allPheClin_v3 <- c2c3_clin[order(c2c3_clin$Subtype,decreasing = F),]
table(allPheClin_v3$Subtype)
expr <- c2c3_expr[,rownames(allPheClin_v3)]
identical(rownames(allPheClin_v3),colnames(expr))
range(expr)

#差异分析
library(limma)
#把之前的结果填到这里
group_list <- factor(rep(c('H','L'),c(142,157)))
design <- model.matrix(~0+group_list)
colnames(design) <- levels(group_list)
rownames(design) <- colnames(expr)
contrast.matrix <- makeContrasts('H-L',levels = design)
fit <- lmFit(expr,design = design)
fit2 <- contrasts.fit(fit,contrast.matrix)
fit2 <- eBayes(fit2)
#输出全部差异结果
alldiff=topTable(fit2,coef = 1,n = Inf)
#根据自己的需求设置筛选条件
sigdiff <- subset(alldiff,abs(logFC)>1 &adj.P.Val<0.05)
#保存一下
write.csv(sigdiff,'sigdiff.csv')
write.csv(alldiff,'alldiff.csv')

#options("repos"= c(CRAN="https://mirrors.tuna.tsinghua.edu.cn/CRAN/"))
#options(BioC_mirror="http://mirrors.tuna.tsinghua.edu.cn/bioconductor/")
#BiocManager::install("PharmacoGx")
#BiocManager::install("CoreGx", force = TRUE)
#install.packages("shinyjs")
#install.packages("shinydashboard")
#install.packages("magicaxis")
#install.packages("lsa")
#install.packages("relations")

library(PharmacoGx)
library(parallel)
library(dplyr)
library(stringr)
library(tidyverse)
library(tibble)
library(clusterProfiler)
library(ggplot2)
library(ggrepel)
library(ggthemes)
library(gridExtra)
Sys.setenv(LANGUAGE = "en") #显示英文报错信息
options(stringsAsFactors = FALSE) #禁止chr转成factor


# 提取药物处理矩阵
load("CMAP_gene_signatures.RData")
camp_sig <- CMAP.genePerturbations[,,c("tstat")] %>% data.frame()

# 基因名转换
camp_sig$ENTREZID <- do.call(rbind, strsplit(rownames(camp_sig),'\\.'))[,2]

SYMBOL <- bitr(camp_sig$ENTREZID, fromType = "ENTREZID",
               toType = "SYMBOL", OrgDb = "org.Hs.eg.db")

camp_sig <- merge(SYMBOL, camp_sig, by = "ENTREZID")
camp_sig <- column_to_rownames(camp_sig, var = "SYMBOL"); camp_sig <- camp_sig[,-1]

# 保存数据
saveRDS(camp_sig, "camp_sig.rds")


DEGS <- data.table::fread("sigdiff.csv",data.table = F)

dis_sig <- as.data.frame(DEGS[,c(1,2)])
colnames(dis_sig) <- c("id","fc")
dis_sig$fc[dis_sig$fc>0] <- 1
dis_sig$fc[dis_sig$fc<0] <- -1
# 读入drug signature
camp_sig <- readRDS("camp_sig.rds")

# 读入XSum函数
source("Core_function.R")

# 选择XSum的topN（Yang et al的研究提到topN选择200效果可能比较好，但这个结论可能不适用与cmap的数据，这里我们选择topN = 500）
XLogFC <- eXtremeLogFC(camp_sig, N = 500)

up_gene <- dis_sig$id[dis_sig$fc == 1]
dn_gene <- dis_sig$id[dis_sig$fc == -1]

xsum <- data.frame(score=XSum(XLogFC, up_gene, dn_gene))
xsum <- rownames_to_column(xsum, var = "id")

# 把结果标准化至-1到1（这步也可不做）
xsum_pos <- xsum[xsum$score>0,]
xsum_pos$score <- xsum_pos$score/max(xsum_pos$score)

xsum_neg <- xsum[xsum$score<0,]
xsum_neg$score <- xsum_neg$score/min(xsum_neg$score) * -1

xsum <- rbind(xsum_pos, xsum_neg)

# 将结果从低到高排序
xsum <- xsum[order(xsum$score),]
head(xsum)

xsum$number <- 1:nrow(xsum)

# 突出显示top5的药物，标出药物名
select <- xsum[1:5,]

# 开始画图
ggplot(xsum, aes(number,score))+
  geom_point(size=3, color="grey50") + 
  geom_point(data = select, alpha = 1, 
             size = 5, color = "#5ec7dd") + 
  geom_label_repel(data = select, aes(label=id), 
                   color = "white",
                   alpha = 1, point.padding = 1, 
                   size = 5, fill = "#009bc7",
                   segment.size = 1, nudge_x=-0.5, 
                   segment.color = "grey50",
                   direction = "x",
                   hjust = 1) + 
  theme_classic()

ggsave("CMAP_XSum.pdf", width = 5.5, height = 5)

#


