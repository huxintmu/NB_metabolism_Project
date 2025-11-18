
#
setwd('C:\\Users\\Administrator\\Desktop\\gtf')

library(dplyr)
Sys.setenv(LANGUAGE = "en") #显示英文报错信息
options(stringsAsFactors = FALSE) #禁止chr转成factor

# protein_coding RNA
gtf_mrna_v22 <- rtracklayer::import('gencode.v22.annotation.gtf') %>% as.data.frame()
gtf_mrna_v22 <- dplyr::select(gtf_mrna_v22,c("gene_id","gene_type", "gene_name")) %>% 
  subset(., gene_type == "protein_coding") %>% unique()
gtf_mrna_v22$gene_id <- str_split(gtf_mrna_v22$gene_id, "\\.") %>% lapply(., "[[", 1) %>% unlist()
write.table(gtf_mrna_v22, "gtfmRNA22.txt", row.names = F, sep = "\t")

# lncRNA
gtf_lnc_v22 <- rtracklayer::import("gencode.v22.long_noncoding_RNAs.gtf.gz") %>%  as.data.frame() %>% dplyr::select(., c("gene_id", "gene_type", "gene_name")) %>% unique()
gtf_lnc_v22$gene_id <- str_split(gtf_lnc_v22$gene_id, "\\.") %>% lapply(., "[[", 1) %>% unlist()
write.table(gtf_lnc_v22, "gtflncRNA22.txt", row.names = F, sep = "\t")

#end