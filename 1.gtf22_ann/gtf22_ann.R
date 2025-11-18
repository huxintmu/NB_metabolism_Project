
#
setwd('D:\\1A_project\\4.对外合作项目\\15.神母_铁死亡_氨基酸\\1.gtf22_ann')

library(dplyr)
Sys.setenv(LANGUAGE = "en") #显示英文报错信息
options(stringsAsFactors = FALSE) #禁止chr转成factor

# protein_coding RNA
gtf_mrna_v22 <- rtracklayer::import('gencode.v22.annotation.gtf.gz') %>% as.data.frame()
gtf_mrna_v22 <- dplyr::select(gtf_mrna_v22,c("gene_id","gene_type", "gene_name","transcript_id")) %>% 
  subset(., gene_type == "protein_coding") %>% unique()
gtf_mrna_v22$gene_id <- strsplit(gtf_mrna_v22$gene_id, "\\.") %>% lapply(., "[[", 1) %>% unlist()
gtf_mrna_v22$transcript_id <- strsplit(gtf_mrna_v22$transcript_id, "\\.") %>% lapply(., "[[", 1) %>% unlist()
save(gtf_mrna_v22,file = "gtf_mrna_v22.rdata")

# lncRNA
gtf_lnc_v22 <- rtracklayer::import("gencode.v22.long_noncoding_RNAs.gtf.gz") %>%  as.data.frame() %>% dplyr::select(., c("gene_id", "gene_type", "gene_name", "transcript_id")) %>% unique()
gtf_lnc_v22$gene_id <- strsplit(gtf_lnc_v22$gene_id, "\\.") %>% lapply(., "[[", 1) %>% unlist()
gtf_lnc_v22$transcript_id <- strsplit(gtf_lnc_v22$transcript_id, "\\.") %>% lapply(., "[[", 1) %>% unlist()
save(gtf_lnc_v22,file = "gtf_lnc_v22.rdata")

#end


