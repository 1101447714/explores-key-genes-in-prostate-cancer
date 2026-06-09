#############  GWAS文件准备  #########
## 一键清空环境变量
rm(list = ls())

## 加载R包
library(DrugTargetMR)
## 说明1： 将GWAS标准文件，再次处理为.sumstats文件。
## 说明2： fusion_prepare_sumstat()函数返回的file_sumstat，为输出文件的路径
file_sumstat <- fusion_prepare_sumstat(file_path = "E:/fuxian_TWAS/泌尿系肿瘤/前列腺癌/ieu-b-4809.txt",
                                       out_path ="E:/fuxian_TWAS/泌尿系肿瘤/前列腺癌/" )

##根据上面输出的文件，制作的file_sumstat文件，然后进行导入其中。
## 提前导入用于fusion分析的sumstat_data数据，类型为data.frame，可减少循环过程中的运算量
sumstat_data <- data.table::fread("E:/fuxian_TWAS/泌尿系肿瘤/前列腺癌/ieu-b-4809.sumstats",data.table=F)


## 获取weights和weights_dir对应的参数，制作成data.frame
dir_untar <- "E:/fuxian_TWAS/data_fusion/权重文件/Mancuso-GTEx多组织基因权重/GTExv8.ALL2/"
dir_weight <- list.files(dir_untar,recursive = FALSE, full.names = TRUE)
file_weights <-  unlist(lapply(dir_weight, FUN = function(x){ dir(x,pattern = ".pos$",recursive = F,full.names = T)}))
file_weights <- file_weights[!grepl(".nofilter.pos",file_weights)]
df_weights <- data.frame(file_weights = file_weights,weights_dir = dirname(file_weights))
df_weights$tissues <- basename(df_weights$file_weights)

## 查看
View(df_weights)





## 使用循环，挨个组织执行FUSION分析
#一个组织执行1：22条染色体，分析22次，那么49个组织就是22×49次 
for (i in 1:nrow(df_weights)) {
  fusion_assoc(sumstat_data = sumstat_data,
               weights = df_weights$file_weights[i],
               weights_dir =df_weights$weights_dir[i],
               ref_ld_chr_prefix = "E:/fuxian_TWAS/data_fusion/LDREF_hg38/1000G.EUR.",
               ref_ld_chr_num = c(1:22),
               out_path ="E:/fuxian_TWAS/泌尿系肿瘤/前列腺癌/results/results_fusion/",
               out_prefix = df_weights$tissues[i])
}


### 结果整理
res_fusion_files <- dir("E:/fuxian_TWAS/泌尿系肿瘤/前列腺癌/results/results_fusion/",pattern = ".csv",recursive = F,full.names = T)
res_fusion <- data.frame()

for (i in res_fusion_files) {
  temp_res <- read.csv(i)
  temp_res <- temp_res[!is.na(temp_res$TWAS.P),]
  temp_res$TWAS.P.fdr <- p.adjust(temp_res$TWAS.P,method = "fdr")
  
  res_fusion <- rbind(res_fusion,temp_res)
}

# 保留TWAS.P.fdr<0.05对应的行，并将结果写出
res_fusion_f <- res_fusion[res_fusion$TWAS.P.fdr < 0.05,]
res_fusion_f$gene_id <- substr(res_fusion_f$ID,1,regexpr("\\.",res_fusion_f$ID)-1)
res_fusion_f <- merge(res_fusion_f,Ensembl_GRCh38,by="gene_id",all.x=T)
write.csv(res_fusion,file = "E:/fuxian_TWAS/泌尿系肿瘤/前列腺癌/results/results_fusion/GTExv8.ALL.summary.gene_p_fdr.csv")
write.csv(res_fusion_f,file = "E:/fuxian_TWAS/泌尿系肿瘤/前列腺癌/results/results_fusion/GTExv8.ALL.summary.gene_p_fdr_filtered.csv")

# 统计每个组织中的基因数量
sum1 <- as.data.frame(table(res_fusion_f$PANEL))

# 统计一共发现多少个基因
sum2 <- length(unique(res_fusion_f$gene_id))
