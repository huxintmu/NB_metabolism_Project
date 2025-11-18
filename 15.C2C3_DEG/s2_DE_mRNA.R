
#
rm(list = ls())
setwd('C:\\Users\\Administrator\\Desktop\\神母reset\\17.C2C3_DEG')

load('TCGA_mRNA.rdata')
load('c2c3_clin.rdata')

tcga_clinical2 <- c2c3_clin[order(c2c3_clin$Subtype,decreasing = F),]
table(tcga_clinical2$Subtype)
expr <- TCGA_mRNA[,rownames(tcga_clinical2)]
identical(colnames(expr),rownames(tcga_clinical2))
#================================================================#
library(limma)
#把之前的结果填到这里
group_list <- factor(rep(c('c2','c3'),c(142,157)))
design <- model.matrix(~0+group_list)
colnames(design) <- levels(group_list)
rownames(design) <- colnames(expr)
contrast.matrix <- makeContrasts('c2-c3',levels = design)
fit <- lmFit(expr,design = design)
fit2 <- contrasts.fit(fit,contrast.matrix)
fit2 <- eBayes(fit2)
#输出全部差异结果
alldiff=topTable(fit2,coef = 1,n = Inf)
#根据自己的需求设置筛选条件
sigdiff <- subset(alldiff,abs(logFC)>1 & P.Value<0.05)
#保存一下
write.csv(sigdiff,'sigdiff.csv')
write.csv(alldiff,'alldiff.csv')

input <- alldiff
#画图
library(ggplot2)
#设置筛选条件
#自定义cutoff
logFC_cutoff=1
P.Value_cutoff=0.05
#将结果作为一列加入数据框
input$Threshold=as.factor(ifelse(input$P.Value<P.Value_cutoff & abs(input$logFC)>=logFC_cutoff,
                                 ifelse(input$logFC>logFC_cutoff,'Up','Down'),'No'))

#看一下分组情况
table(input$Threshold)
#Down    No    Up 
#533 14092   390
#查看logFC的最大值和最小值来确定下面xlim的参数
min(input$logFC)
max(input$logFC)

#参数说明
#geom_point(alpha=1, size=3.5) ：alpha调节点的透明度，size调节点的大小
#xlim(-10,10)：调节横坐标边界

#保存为pdf格式
pdf(file = 'mRNA_volcano.pdf',height = 5,width = 5)
ggplot(data = input,aes(x = logFC,y=-log10(P.Value), 
                        colour=Threshold)) +
  geom_point(alpha=0.3, size=3) +
  scale_color_manual(values=c("blue", "grey","red"))+
  theme_bw()+xlim(-5,5)+
  theme(
    axis.title = element_text(size = 15),
    axis.text = element_text(size = 12),
    legend.title = element_text(size = 15),
    legend.text = element_text(size = 12),
    legend.position = c(1, 1),
    legend.justification = c(1, 1),
    legend.background = element_rect(fill = NULL, colour = "black"))+
  geom_vline(xintercept=c(-logFC_cutoff,logFC_cutoff),lty=2,col="black",lwd=0.4) +
  geom_hline(yintercept = -log10(P.Value_cutoff),lty=2,col="black",lwd=0.4)

dev.off()


#end



