## 一键清空环境变量
rm(list = ls())

## 加载R包
library(DrugTargetMR)

## 坐标轴转换：将hg38版坐标轴，转换为hg19版本。
transform_hg38ToHg19(file_path = "F:/fuxian_TWAS/泌尿系肿瘤/前列腺癌/ieu-b-4809.txt",
                     out_path = "F:/fuxian_TWAS/泌尿系肿瘤/前列腺癌/")


## 增加样本量信息:20908 case and 312803 controls
append_col_customs(file_path = "F:/fuxian_TWAS/泌尿系肿瘤/前列腺癌/ieu-b-4809_hg19.txt",
                   add_col_names = "samplesize",
                   add_col_value = 9132+173493,##这个地方必须要更改，前面是疾病组+对照组
                   out_path = "F:/fuxian_TWAS/泌尿系肿瘤/前列腺癌/")


## 执行magma分析
postgwas_magma(magma_exe = "G:/SMR_药物靶点/SMR_yazhoubing/smr-1.3.1-win-x86_64/smr-1.3.1-win.exe",
               gwas_path ="F:/fuxian_TWAS/泌尿系肿瘤/前列腺癌/ieu-b-4809_hg19.txt",
               bfile = "F:/fuxian_TWAS/data_magma/LD/g1000_eur/g1000_eur",
               geneloc_file = "F:/fuxian_TWAS/data_magma/MAGMA_gene_boundary_files/ENSGv110.coding.genes.GRCh37.txt",  # 基因注释为hg37版本
               geneset_anno = T,
               geneset_file = "F:/fuxian_TWAS/data_magma/Gene_set_files/MSigDB_20231Hs_MAGMA.txt",
               genecovar_file = "F:/fuxian_TWAS/data_magma/Gene_expression_files/gtex_v8_ts_avg_log2TPM_54tissues.txt",
               out_path = "F:/fuxian_TWAS/results/result_magma",
               out_prefix = "ieu-b-4809_magma")




## 结果查看与整理
magma_genes <- read.csv("E:/fuxian_TWAS/泌尿系肿瘤/前列腺癌/results/result_magma/magma_step2_snp_loc.genes.out.mapped.csv")
magma_genes$p_fdr <- p.adjust(magma_genes$P,method = "fdr")
magma_genes_f <- magma_genes[magma_genes$p_fdr < 0.05,]

# 将结果写出
write.csv(magma_genes_f,file = "E:/fuxian_TWAS/泌尿系肿瘤/前列腺癌/results/result_magma/magma_snp2genes_filter_adj_p.csv",row.names = F)
