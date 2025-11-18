
#
rm(list = ls())
setwd('C:\\Users\\Administrator\\Desktop\\神母reset\\22.GSVA_meta')

SIG_META <- read.table("SIG_META.txt")

load('clinical2.rdata')
load('gsva_data.rdata')
ICI <- as.data.frame(gsva_data)
Group <- clinical2[,c(1,6)]
colnames(Group)[2] <- "Group"
rownames(Group) <- Group[,1]
#排序
Group <- Group[order(Group$Group,decreasing = F),]
table(Group$Group)
#排序
ICI <- ICI[,rownames(Group)]
rownames(Group) <- Group[,1]
cluster <- as.data.frame(Group[,-1])
rownames(cluster) <- rownames(Group)
colnames(cluster) <- "Group"
Group <- cluster
identical(rownames(Group),colnames(ICI))

ICI <- ICI[SIG_META$V1,]


#====================================================================#
#pheatmap
library(pheatmap)
pre_heat <- ICI
#区分不明显用这行代码
pre_heat <- as.data.frame(t(scale(t(pre_heat))))
pre_heat[pre_heat > 1] <-1
pre_heat[pre_heat < -1] <- -1

annColors <- list()
annColors[['Group']] <- c('C1'='orange',
                          'C2'='steelblue',
                          'C3'='seagreen'
)

#table(cluster$cluster)
pdf("ICI_heatmap_sig.pdf",height=8,width=12)
pheatmap(pre_heat,
         color = colorRampPalette(c("#5bc0eb",'black',"#ECE700"))(100),
         annotation_col = Group,
         annotation_colors = annColors,
         treeheight_row = 50,
         gaps_col = c(199,341),
         show_rownames = T, 
         show_colnames = F,
         cluster_rows = T,
         cluster_cols = F)
dev.off()
#
#============================================================#
##箱线图
library(tidyr)
library(tibble)
library(dplyr)
library(ggplot2)
library(ggpubr)
Group$sample <- rownames(Group)
ggdata <- ICI%>%
  t()%>%
  as.data.frame()%>%
  rownames_to_column(var = 'sample')%>%
  inner_join(Group,by='sample')%>%
  select(-sample)%>%
  select(Group,everything())%>%
  gather(key = 'Cell',value = 'Value',-1)

ggplot(ggdata,aes(x=Cell,y=Value,fill=Group))+
  geom_boxplot(width=0.7,size=0.3,outlier.size = 0.3,outlier.alpha = 0.8)+
  theme_bw()+
  theme(panel.grid = element_blank())+
  stat_compare_means(symnum.args=list(cutpoints = c(0, 0.001, 0.01, 0.05, 1), 
                                      symbols = c("***", "**", "*", "ns")),label = "p.signif")+
  theme(axis.text.x = element_text(angle = 60,hjust = 1))+
  #scale_fill_brewer(palette = 'Set1')+
  scale_fill_manual(values = c('orange','steelblue',"seagreen")) +
  theme(legend.position = 'top')+
  xlab('')+ylab('Infiltrating Abundance')+
  labs(fill='Group')
ggsave(filename = 'ICI_boxplot_sig.pdf',height = 8,width = 8)
dev.off()

#end


