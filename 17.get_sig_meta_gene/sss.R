
#start
rm(list = ls())
setwd('C:\\Users\\Administrator\\Desktop\\神母reset\\24.get_sig_meta_gene')

cellMarker <- data.table::fread("all_METABOLISM.csv",data.table = F)
cellMarker <-  cellMarker[,c(5,4)]
colnames(cellMarker)[2] <- "celltype"
colnames(cellMarker)[1] <- "Metagene"


SIG_META <- read.table("SIG_META.txt")

sss <- cellMarker[cellMarker$celltype%in%SIG_META$V1,]
save(sss,file = "sss.rdata")
length(unique(sss$Metagene))#390

#
