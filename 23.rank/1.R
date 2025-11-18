
#
rm(list = ls())
setwd("C:\\Users\\Administrator\\Desktop\\神母reset\\33.贡献度排名")
#热图
load('GSE49710_expr.rdata')
load('TCGA_clin2.rdata')

gene_input <- data.table::fread("output_multiCox.txt",data.table = F)
uni_gene <- intersect(rownames(GSE49710_expr),gene_input$id)

heat_input <- TCGA_clin2


expr <- GSE49710_expr[uni_gene,]
clin <- heat_input[,-c(1,2)]
clin <- clin[order(clin$Group,decreasing = F),]

dd <- merge(clin,t(expr),by=0)
rownames(dd) <- dd[,1]
dd2 <- dd[,-c(1,2)]

model_data <- dd2
colnames(model_data)[1] <- "group"

#RF
options(expressions = 5e5)
library(randomForest)
library(caret)
library(pROC)
train <- model_data
set.seed(123)
trainlist <- createDataPartition(train$group,p=0.7,list = F)

trainset <- train[trainlist,]
testset <- train[-trainlist,]

#train
rf.train <- randomForest(as.factor(group)~.,data = trainset,
                         importance=T,na.action = na.pass)
rf.train

#test
rf.test <- predict(rf.train,newdata = testset,type = 'class')

rf.cf <- caret::confusionMatrix(as.factor(rf.test),as.factor(testset$group))

#ROC

rf.test2 <- predict(rf.train,newdata = testset,type = 'prob')
head(rf.test2)

roc.rf <- multiclass.roc(testset$group,rf.test2)
roc.rf 

#使用函数 importance()
importance_otu <- data.frame(importance(rf.train))
head(importance_otu)

#可以根据某种重要性的高低排个序，例如根据“Mean Decrease Accuracy”指标
importance_otu <- importance_otu[order(importance_otu$MeanDecreaseAccuracy, decreasing = TRUE), ]
head(importance_otu)

#输出表格
write.table(importance_otu, 'importance.txt', sep = '\t', col.names = NA, quote = FALSE)

##交叉验证帮助选择特定数量的 gene
#十折交叉验证
aaaa <- trainset[,2:ncol(trainset)]
bbbb <- as.factor(trainset$group)
trainset.cv <- replicate(5, rfcv(aaaa, bbbb, cv.fold = 10,step = 1.5), simplify = FALSE)
trainset.cv


#提取验证结果绘图
trainset.cv2 <- data.frame(sapply(trainset.cv, '[[', 'error.cv'))
trainset.cv2$gene <- rownames(trainset.cv2)
trainset.cv2 <- reshape2::melt(trainset.cv2, id = 'gene')
trainset.cv2$gene <- as.numeric(as.character(trainset.cv2$gene))

#拟合线图
library(ggplot2)
library(splines)  #用于在 geom_smooth() 中添加拟合线，或者使用 geom_line() 替代 geom_smooth() 绘制普通折线

p <- ggplot(trainset.cv2, aes(gene, value)) +
  geom_smooth(se = FALSE,  method = 'glm', formula = y~ns(x, 6)) +
  theme(panel.grid = element_blank(), panel.background = element_rect(color = 'black', fill = 'transparent')) +
  labs(title = '',x = 'Number of gene', y = 'Cross-validation error')

p

#大约提取前 XX个重要的 gene
p + geom_vline(xintercept = 3)
ggsave('number.pdf',width = 6,height = 4)
#根据 OTUs 重要性排序后选择，例如根据“Mean Decrease Accuracy”指标
importance_otu <- importance_otu[order(importance_otu$MeanDecreaseAccuracy, decreasing = TRUE), ]
head(importance_otu)

#输出表格
write.table(importance_otu[1:3, ], 'importance_gene_top.txt', sep = '\t', col.names = NA, quote = FALSE)

#end





