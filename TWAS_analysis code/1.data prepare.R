# 加载R包
library(DrugTargetMR)
# 数据预处理成mr分析的标准格式

prepare_ieu(file_path = "F:/fuxian_TWAS/泌尿系肿瘤/前列腺癌/ieu-b-4809.vcf.gz",
            generate_mr = T,
            generate_smr = T,
            out_path = "F:/fuxian_TWAS/泌尿系肿瘤/前列腺癌/")


