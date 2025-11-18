
#
rm(list = ls())
setwd('C:\\Users\\Administrator\\Desktop\\神母reset\\15.GSVA')

load('c2c3_expr.rdata')
load('c2c3_clin.rdata')

colnames(c2c3_clin)[6] <- "Group"
TCGA_clin2 <- c2c3_clin
TCGA_expr <- c2c3_expr

TG_clin3 <- TCGA_clin2[order(TCGA_clin2$Group),]
table(TG_clin3$Group)
TG_expr <- TCGA_expr[,rownames(TG_clin3)]
identical(rownames(TG_clin3),colnames(TG_expr))

library(msigdbr)
library(dplyr)
library(data.table)
library(GSVA)
library(limma)
library(stringr)
library(ggplot2)
Sys.setenv(LANGUAGE = "en") #显示英文报错信息
options(stringsAsFactors = FALSE) #禁止chr转成factor

#查看msigdbr包里自带的物种
msigdbr_show_species()
#其他物种可自行到GSEA官网下载，http://software.broadinstitute.org/gsea/downloads.jsp
h <- msigdbr(species = "Homo sapiens", # 物种拉丁名
             category = "H") #此处以hallmark为例，你也可以选择MSigDB的其他注释
# 示例数据表达矩阵的基因名是gene symbol，这里就选gene_symbol。
# 如果你的表达矩阵以ENTREZ ID作为基因名，就把下面这段的gene_symbol换成entrez_gene
h <- select(h, gs_name, gene_symbol) %>% #或entrez_gene
  as.data.frame %>% 
  split(., .$gs_name) %>% 
  lapply(., function(x)(x$gene_symbol)) #或entrez_gene
# 在每个geneset里面去掉重复的基因
gs <- lapply(h, unique)
# 接下来去掉那些在两个或更多个pathways里出现过的genes
count <- table(unlist(gs))
keep <- names(which(table(unlist(gs)) < 2))
gs <- lapply(gs, function(x) intersect(keep, x))
# 过滤之后，很多pathway一个gene都不剩了，去掉这些
gs <- gs[lapply(gs, length) > 0]
# 预览过滤后的结果
head(gs)
# 保存到文件，方便以后重复使用
save(gs, file = "hallmark.gs.RData")


#===========================================================#
# 读入前面生成的通路中的基因列表
(load("hallmark.gs.RData")) #保存在当前文件夹

# 读入基因表达矩阵
gsym.expr <- TG_expr 

# 这一句就完成了GSVA分析
gsva_es <- gsva(as.matrix(gsym.expr), gs)

# 预览GSVA分析返回的矩阵
head(gsva_es)

# 把通路的表达量保存到文件
write.csv(gsva_es, "gsva_output.csv", quote = F)

#通路的差异表达分析
# 分组
table(TG_clin3$Group)#
group_list <- data.frame(sample = colnames(gsva_es), group = c(rep("A", 142), rep("B", 157)))
head(group_list)

# 设置对比
design <- model.matrix(~ 0 + factor(group_list$group))
colnames(design) <- levels(factor(group_list$group))
rownames(design) <- colnames(gsva_es)
design

# 构建差异比较矩阵
contrast.matrix <- makeContrasts(A-B, levels = design)

# 差异分析，High-Low
fit <- lmFit(gsva_es, design)
fit2 <- contrasts.fit(fit, contrast.matrix)
fit2 <- eBayes(fit2)
x <- topTable(fit2, coef = 1, n = Inf, adjust.method = "BH", sort.by = "P")
head(x)
x  <- x[x$P.Value<0.001,]

#把通路的limma分析结果保存到文件
write.csv(x, "gsva_limma.csv", quote = F)

#输出t值，用做FigureYa39bar的输入数据
pathway <- str_replace(row.names(x), "HALLMARK_", "")
df <- data.frame(ID = pathway, score = x$t)
write.csv(df, "easy_input2_for39bar.csv", quote = F, row.names = F)


#================================================================#
#开始画图

df <- read.csv("easy_input2_for39bar.csv")
head(df)

#按照score的值分组
cutoff <- 4
#df$group <- df$score

df$group <-  cut(df$score, breaks = c(-Inf, -cutoff, cutoff, Inf),labels = c(1,2,3))


#按照score排序
sortdf <- df[order(df$score),]
sortdf$ID <- factor(sortdf$ID, levels = sortdf$ID)
head(sortdf)


ggplot(sortdf, aes(ID, score, fill = group)) + geom_bar(stat = 'identity') + 
  coord_flip() + 
  scale_fill_manual(values = c('dodgerblue4', 'snow3', 'orange'), guide = FALSE) + 
  
  #画2条虚线
  geom_hline(yintercept = c(-cutoff,cutoff), 
             color="white",
             linetype = 2, #画虚线
             size = 0.3) + #线的粗细
  
  #写label
  geom_text(data = subset(df, score < 0),
            aes(x=ID, y= 0, label= paste0(" ", ID), color = group),#bar跟坐标轴间留出间隙
            size = 3, #字的大小
            hjust = "inward" ) +  #字的对齐方式
  geom_text(data = subset(df, score > 0),
            aes(x=ID, y= -0.1, label=ID, color = group),
            size = 3, hjust = "outward") +  
  scale_colour_manual(values = c("black","snow3","black"), guide = FALSE) +
  
  xlab("") +ylab("t value of GSVA score,Group A \n versus Group B")+
  theme_bw() + #去除背景色
  theme(panel.grid =element_blank()) + #去除网格线
  theme(panel.border = element_rect(size = 0.6)) + #边框粗细
  theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(), axis.text.y = element_blank()) #去除y轴

ggsave("gsva.pdf", width = 8, height = 10)
dev.off()

#end

