
#
rm(list = ls())
setwd("C:\\Users\\Administrator\\Desktop\\神母reset\\7.代谢基因集")

library(msigdbr)
Sys.setenv(LANGUAGE = "en") #显示英文报错信息
options(stringsAsFactors = FALSE) #禁止chr转成factor

#查看msigdbr包里自带的物种
msigdbr_show_species()
h <- msigdbr(species = "Homo sapiens")
#查看数据库kegg、go等等
table(h$gs_subcat)
h2 <- h[h$gs_subcat%in%c("CP:KEGG"),]
#pattern参数内输入想要寻找的关键词
h6 <- h2[grep(pattern = "METABOLISM",x = h2$gs_name),]
table(h6$gs_name)
length(unique(h6$gs_name))#41条唯一通路
length(unique(h6$human_gene_symbol))#948唯一个基因
write.csv(h6,"all_METABOLISM.csv")
#end



