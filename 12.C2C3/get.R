
#
rm(list = ls())
setwd("C:\\Users\\Administrator\\Desktop\\神母reset\\13.提取C2C3")

load("clinical2.rdata")
load("GSE49710_expr.rdata")

c2 <- clinical2[clinical2$Subtype=="C2",]
c3 <- clinical2[clinical2$Subtype=="C3",]
c2c3 <- rbind(c2,c3)
rownames(c2c3) <- c2c3[,1]
c2c3_clin <- c2c3 
save(c2c3_clin,file = "c2c3_clin.rdata")
c2c3_expr <- GSE49710_expr[,rownames(c2c3_clin)]
save(c2c3_expr,file = "c2c3_expr.rdata")

#end
