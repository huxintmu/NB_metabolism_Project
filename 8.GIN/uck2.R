
rm(list = ls())
setwd("E:\\1_Project_杂\\10.神母reset\\9.GIN")
library(survminer)
library(tidyverse)
source('Perturbation.R') ## from https://github.com/Marscolono/SSPGI
banet <- read.csv(file="Background.network.txt", head=F, sep="\t") #background network data
pathway <- load(file="Reactom.Rdata") #pathway data from reactom

load('GTEX_expr.rdata')
range(GTEX_expr)
load('GSE49710_expr.rdata')
range(GSE49710_expr)
#GSE49710_expr2 <- as.data.frame(t(scale(t(GSE49710_expr))))
#range(GSE49710_expr2)
GSE49710_expr2 <- GSE49710_expr

n_UCK2 <- as.data.frame(t(GTEX_expr["UCK2",]))
n_UCK2$UCK2_group <- "Normal"
t_UCK2 <- as.data.frame(t(GSE49710_expr2["UCK2",]))
t_UCK2$UCK2_group <- "Tumor"
all_UCK2 <- rbind(n_UCK2,t_UCK2)

all <- all_UCK2

library(ggplot2)
library(ggpubr)
library(ggsci)

wilcox.test(UCK2~UCK2_group,data = all)##计算出p值，在下面ggtitle中填入
ggplot(all,aes(UCK2_group,UCK2,color=UCK2_group))+
  geom_boxplot(notch = T)+
  geom_jitter(width = 0.2)+
  scale_color_brewer(palette = 'Set1')+
  #scale_color_manual(values = c('',''))##你想自定义得颜色，如果自定义需要把上面一句代码注释掉
  xlab('')+
  ggtitle('p-value < 2.2e-16')+theme(plot.title = element_text(hjust = 0.5))
ggsave('UCK2-Level.pdf',width = 4,height=5)
dev.off()





ALL_META <- data.table::fread("all_METABOLISM.csv",data.table = F)
ALL_META_gene <- unique(ALL_META$gene_symbol)#948

temp_net <- reactom.pathway.total1

x <- ALL_META_gene
tar_net <- temp_net[temp_net$V3%in%x,]
net_gene <- union(tar_net$V3,tar_net$V4)

tar_net2 <- temp_net[temp_net$V4%in%x,]
net_gene2 <- union(tar_net2$V3,tar_net2$V4)

net_gene3 <- union(net_gene,net_gene2)#1765
save(net_gene3,file = "net_gene3.rdata")

all_GC_expr <- TCGA_expr

x <- Reduce(intersect,list(rownames(GTEX_expr),
                           rownames(GSE49710_expr),
                           net_gene3 
))
#1495

#load('TCGA_clin.rdata')
#all_GC_clin <- TCGA_clin

#x2 <- intersect(x,rownames(all_GC_expr))
#expr <- all_GC_expr[x2,]
#=====开始建模=====#
#exp <- expr 
#os <- all_GC_clin[,c(1:3)]
#coxdata <- merge(os,t(exp),by.x=1,by.y=0)
#library(survival)
library(survminer)
result=data.frame()
#for(i in colnames(coxdata[,4:ncol(coxdata)])){
#  cox <- coxph(Surv(OS.time, OS) ~ get(i), data = coxdata)
#  coxSummary = summary(cox)
# result=rbind(result,
#               cbind(id=i,
#                     HR=coxSummary$conf.int[,"exp(coef)"],
#                     HR.95L=coxSummary$conf.int[,"lower .95"],
#                     HR.95H=coxSummary$conf.int[,"upper .95"],
#                     pvalue=coxSummary$coefficients[,"Pr(>|z|)"]))
#}
#result2 <- data.frame(id=result$id,
#                      apply(result[,-1], 2, function(x)as.numeric(as.character(x))))
#
#prog.sig.lnc.id <- as.character(result2$id[result2$pvalue < 0.05])
#length(prog.sig.lnc.id)#130

#================================#
nn <- as.data.frame(GTEX_expr[x,])
tt <- as.data.frame(GSE49710_expr[x,])

normal_ee <- nn #expression matrix of normal samples
tumor_ee <- tt #expression matrix of cancer samples

normal_ee2 <- cbind(normal_ee, apply(normal_ee, 1, mean))
rank_normal <- rank.matrix(normal_ee2)
rank_tumor <- rank.matrix(tumor_ee)

x = cbind(rank_normal, rank_tumor)
dim(x)
dim(GSE49710_expr)
n_normal = 128
n_cancer = 498
#banet?
net=banet
deltarank.result <- delta.rank(net, x, n_normal, n_cancer)
save(deltarank.result, file="deltarank.result.Rdata")

aaa <- as.data.frame(deltarank.result[[1]])
aaa$pair <- paste0(aaa$V1,"&",aaa$V2)

### caculate the intersection-perturbation matrix
IP_normal <- EPm(deltarank.result[[2]], deltarank.result[[3]])
IP_cancer <- EPm(deltarank.result[[2]], deltarank.result[[4]])  

save(IP_normal, file="IP_normal.Rdata")
save(IP_cancer, file="IP_cancer.Rdata")

### select features (Sd+ kw test)
data <- t(cbind(IP_cancer, IP_normal))
dim(data)
group <- as.factor(c(rep("cancer", 498), rep("normal", 128)))

kw.test <- function(x){
  data<- as.data.frame(cbind(x, group))
  colnames(data) <- c("value", "group")
  p<- kruskal.test(value ~ group, data =data)$p.value
  return(p)
}
P.value <- apply(data, 2, kw.test)
range(P.value)
f1 <- order(P.value)
f1 <- f1[1:11052]
#44208*0.25
sd = apply(IP_cancer, 1, sd)   
f2 =rev(order(sd))
f2 <- f2[1:11052]

fea.loc <- intersect(f1, f2) #location of feature
feature <- IP_cancer[fea.loc,] #feature matrix used for clustering

Mph_feature <- feature
save(Mph_feature,file = "Mph_feature.rdata")

aaa2 <- aaa[fea.loc,]
Mph_pair <- aaa2
save(Mph_pair,file = "Mph_pair.rdata")

Mph_pathway <- reactom.pathway.total1[reactom.pathway.total1$edges %in% Mph_pair$pair,]
save(Mph_pathway,file = "Mph_pathway.rdata")

#
