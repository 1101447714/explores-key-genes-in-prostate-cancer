###使用TCGA_PRAD生存文件绘制KM生存曲线
# 清理工作环境
rm(list=ls())
# 设置项目名称并加载数据
proj = "TCGA-PRAD"
load(paste0(proj,".Rdata")) # 加载TCGA-BRCA项目的原始数据
library(stringr) # 加载字符串处理包
### 1.整理表达矩阵 ####
#### 1.1 去除normal样本 ####
table(Group) # 查看样本分组情况（tumor/normal）
exprSet = exp[,Group=='tumor'] # 只保留肿瘤样本
ncol(exp) # 原始样本数
ncol(exprSet) # 过滤后的样本数

#### 1.2 基因过滤 ####
# # (1) 过滤低表达基因：在50%以上样本中表达量>0
# k = apply(exprSet,1, function(x){sum(x>0)>0.5*ncol(exprSet)})
# table(k) # 查看过滤情况
# exprSet = exprSet[k,] # 应用过滤
# nrow(exprSet) # 剩余基因数

# (2) 过滤低表达基因：在50%以上样本中表达量>10
k = apply(exprSet,1, function(x){sum(x>10)>0.5*ncol(exprSet)})
table(k)
exprSet = exprSet[k,]
nrow(exprSet)

#### 1.3 数据标准化 ####
# 使用edgeR包的CPM方法标准化并取log2
exprSet=log2(edgeR::cpm(exprSet)+1)

#### 1.4 样本去重 ####
# 按病人ID去重（保留每个病人的第一个样本）
colnames(exprSet) = sort(colnames(exprSet)) # 排序样本ID
k = !duplicated(str_sub(colnames(exprSet),1,12)) # 提取前12位作为病人ID
exprSet = exprSet[,k] # 应用去重

#--------------------------生存信息处理--------------------------
#### 2.1 数据合并 ####
#含有生存数据的.Rdata文件
library(dplyr)
load("PRAD.Rdata")
meta = left_join(data, clinical, by = c("X_PATIENT"= "bcr_patient_barcode")) # 合并生存和临床数据
meta = distinct(meta, sample, .keep_all = T) # 去除重复样本
nrow(meta)
length(unique(meta$sample))
meta = distinct(meta,sample,.keep_all = T)

#### 2.2 样本过滤 ####
# 过滤生存时间<30天或信息不全的样本
k1 = meta$OS.time >= 30 # 生存时间>=30天
k2 = !is.na(meta$OS.time) & !is.na(meta$OS) # 生存信息完整
meta = meta[k1&k2,]
head(meta)

#### 2.3 选列、简化列名
# 小技巧：搜索列名
tmp = data.frame(colnames(meta))
View(tmp)

#### 2.3 数据清洗 ####
# 选择需要的列并重命名
meta = meta[, c('sample','OS','OS.time','race_list','age_at_initial_pathologic_diagnosis','gender','stage_event_tnm_categories')]
colnames(meta) = c('ID','event','time','race','age','gender','stage')

str(meta)
meta$gender = as.character(meta$gender)
meta$stage = as.character(meta$stage)
meta$race = as.character(meta$race)


#### 2.4 简化、规范内容# 
# (1) 结局事件# 
# 生存分析的输入数据里，要求结局事件必须用0和1表示，1表示阳性结局。# 

table(meta$event)#0是活着；1是死亡

# (2) 生存时间 
# 认清生存时间的单位（通常是月，也可以用天和年）;
range(meta$time)
meta$time = meta$time/30
range(meta$time)
#

library(stringr)

# 1. 提取 T/N/M 分期
meta$T_stage <- str_extract_all(meta$stage, "T[0-9a-z]+")
meta$T_stage <- sapply(meta$T_stage, function(x) {
  if (length(x) == 0) return("Unknown")
  T_values <- str_extract(x, "[0-9]")
  x[which.max(as.numeric(T_values))]
})

meta$N_stage <- ifelse(str_detect(meta$stage, "N1"), "N1",
                       ifelse(str_detect(meta$stage, "N0"), "N0", "Unknown"))
meta$M_stage <- ifelse(str_detect(meta$stage, "M1"), "M1",
                       ifelse(str_detect(meta$stage, "M0"), "M0", "Unknown"))

# 2. 默认缺失的 N/M 为 N0/M0
meta$N_stage[meta$N_stage == "Unknown"] <- "N0"
meta$M_stage[meta$M_stage == "Unknown"] <- "M0"

##
# 保留所有 ID 不等于 "TCGA-CH-5738-01" 的行
meta <- meta[meta$ID != c("TCGA-CH-5738-01","TCGA-Y6-A9XI-01"), ]##删除TNM分期中Unknown的行

##
# 3. 定义临床分期函数
assign_clinical_stage <- function(T_stage, N_stage, M_stage) {
  T_num <- as.numeric(str_extract(T_stage, "[0-9]"))
  
  if (M_stage == "M1") {
    return("Stage IV")
  } else if (N_stage == "N1") {
    return("Stage III")
  } else if (T_num >= 3) {
    return("Stage III")
  } else if (T_num == 2) {
    T_subtype <- str_extract(T_stage, "[a-z]+")
    if (T_subtype %in% c("b", "c")) {
      return("Stage II")
    } else {
      return("Stage I")
    }
  } else if (T_num == 1) {
    return("Stage I")
  } else {
    return("Unknown")
  }
}

# 4. 生成临床分期列
meta$clinical_stage <- mapply(assign_clinical_stage, meta$T_stage, meta$N_stage, meta$M_stage)

# 5. 删除中间列（可选）【删除TNM列，因为已经分出临床几期几期了】
meta1 <- subset(meta, select = -c(stage,T_stage, N_stage, M_stage))##删除中间不需要的列

# 清洗stage列数据
meta1$clinical_stage = str_remove(meta1$clinical_stage, "Stage ")


# (3)检查各列的信息是否规范 
# 没有冗余信息 
# 缺失的信息用NA代替

meta1[meta1==""] = NA
table(meta1$clinical_stage)
meta1$clinical_stage = meta1$clinical_stage %>% 
  str_remove("Stage ") 
table(meta1$clinical_stage,useNA = "always")
table(meta1$race,useNA = "always")
table(meta1$gender,useNA = "always")
str(meta1)

### 3.实现表达矩阵与临床信息的匹配 
# 即：meta的每一行与exprSet每一列一一对应
# 提取 meta1 的样本 ID
meta1_sample_ids <- rownames(meta1)

# 提取 exprSet 的样本 ID
exprSet_sample_ids <- colnames(exprSet)

# 查看样本 ID 的前几项
head(meta1_sample_ids)
head(exprSet_sample_ids)
## 将meta1的行名设为ID列（确保行名是样本ID）
rownames(meta1) <- meta1$ID
head(rownames(meta1))
head(colnames(exprSet))

# 截取表达矩阵列名的前15个字符
# TCGA标准ID格式：TCGA-XX-XXXX-01A-01-XXXX-XX（前15字符唯一标识样本）
colnames(exprSet) = str_sub(colnames(exprSet),1,15)##保存1-15
# 取两个数据集中共同的样本ID
s = intersect(rownames(meta1),colnames(exprSet))
# 查看共同样本数量
length(s)
# 表达矩阵：只保留共同样本的列
exprSet = exprSet[,s]
# 临床数据：只保留共同样本的行
meta1 = meta1[s,]

dim(exprSet)
dim(meta1)
# 检查：meta1的行名 是否 完全等于 exprSet的列名
identical(rownames(meta1),colnames(exprSet))
##保存临床信息和表达矩阵清洗好的数据
save(meta1,exprSet,proj,file = paste0(proj,"_333sur_model.Rdata"))
####

#=========================================
#选取9个感兴趣的基因建立模型并验证
rm(list = ls())
proj = "TCGA-PRAD"
load(paste0(proj,"_333sur_model.Rdata")) # 加载匹配好的数据
ls()   # 查看加载了哪些对象
exprSet[1:4,1:4]  # 查看表达矩阵前4行4列
str(meta1)   # 查看临床数据结构
#g = c("VPS54","RUVBL1","ASNS","IFT140","SEC61A1","SUMF2","EFCAB13","SLC25A37")

g = c("VPS54","TBX1","CLPTM1L","ADCY6","RUVBL1","ASNS","SUMF2","EFCAB13","CHMP2B")


load(paste0(proj,".Rdata"))
library(stringr)

### 1.整理表达矩阵
#### 1.1去除normal样本
table(Group)# 查看分组情况：normal vs tumor
exprSet = exp[,Group=='tumor'] # 筛选肿瘤样本
ncol(exp)
ncol(exprSet)

exprSet = as.data.frame(exprSet)# 转为数据框

# 将 g 中的基因名作为行名来子集 exprSet
exprSet_sub = exprSet[rownames(exprSet) %in% g, ]

# 查看子集后的数据
save(exprSet_sub,file ="exprSet_sub333.Rdata")


##
rm(list = ls())
proj = "TCGA-PRAD"
load(paste0(proj,"_333sur_model.Rdata"))
ls()
exprSet[1:4,1:4]
str(meta1)
load("TCGA-PRAD.Rdata")

#加载含有生存的.Rdata文件
#含有生存数据的.Rdata文件
library(dplyr)
load("PRAD.Rdata")
meta = left_join(data, clinical, by = c("X_PATIENT"= "bcr_patient_barcode")) # 合并生存和临床数据
meta = distinct(meta, sample, .keep_all = T) # 去除重复样本
nrow(meta)
length(unique(meta$sample))#去重
meta = distinct(meta,sample,.keep_all = T)
###

load("exprSet_sub333.Rdata")
exprSet_sub[1:4,1:4]
exprSet_sub=log2(edgeR::cpm(exprSet_sub)+1)##cpm的log转换
exprSet_sub[1:4,1:4]
##
#让meta行名和exprSet_sub列名一致
rownames(meta) <- meta$sample
head(rownames(meta))
head(colnames(exprSet_sub))
colnames(exprSet_sub) = str_sub(colnames(exprSet_sub),1,15)
s = intersect(rownames(meta),colnames(exprSet_sub));length(s)
exprSet_sub = exprSet_sub[,s]
meta = meta[s,]
dim(exprSet_sub)
dim(meta)
identical(rownames(meta),colnames(exprSet_sub))
save(meta,exprSet_sub,proj,file = paste0(proj,"_333sur_model2.Rdata"))

##============================
rm(list = ls())
proj = "TCGA-PRAD"
load(paste0(proj,"_333sur_model2.Rdata"))
ls()
exprSet_sub[1:4,1:4]
str(meta)

#
#### 2.3 选列、简化列名
# 小技巧：搜索列名
tmp = data.frame(colnames(meta))
View(tmp)


#### 2.3 数据清洗 ####
# 选择需要的列并重命名
meta = meta[, c('sample','OS','OS.time','race_list','age_at_initial_pathologic_diagnosis','gender','stage_event_tnm_categories')]
colnames(meta) = c('ID','event','time','race','age','gender','stage')

str(meta)
meta$gender = as.character(meta$gender)
meta$stage = as.character(meta$stage)
meta$race = as.character(meta$race)

##
### 2.4 简化、规范内容# 
# (1) 结局事件# 
# 生存分析的输入数据里，要求结局事件必须用0和1表示，1表示阳性结局。# 
# xena的数据是整理好的，其他来源的需要自行检查和整理。

table(meta$event)#0是活着；1是死亡

# (2) 生存时间 
# 认清生存时间的单位（通常是月，也可以用天和年）;

range(meta$time)
meta$time = meta$time/30
range(meta$time)
###
library(stringr)

# 1. 提取 T/N/M 分期
meta$T_stage <- str_extract_all(meta$stage, "T[0-9a-z]+")
meta$T_stage <- sapply(meta$T_stage, function(x) {
  if (length(x) == 0) return("Unknown")
  T_values <- str_extract(x, "[0-9]")
  x[which.max(as.numeric(T_values))]
})

meta$N_stage <- ifelse(str_detect(meta$stage, "N1"), "N1",
                       ifelse(str_detect(meta$stage, "N0"), "N0", "Unknown"))
meta$M_stage <- ifelse(str_detect(meta$stage, "M1"), "M1",
                       ifelse(str_detect(meta$stage, "M0"), "M0", "Unknown"))

# 2. 默认缺失的 N/M 为 N0/M0
meta$N_stage[meta$N_stage == "Unknown"] <- "N0"
meta$M_stage[meta$M_stage == "Unknown"] <- "M0"

##
# 保留所有 ID 不等于 "TCGA-CH-5738-01" 的行
meta <- meta[meta$ID != c("TCGA-TK-A8OK-01"), ]##删除TNM分期中Unknown的行

##
# 3. 定义临床分期函数
assign_clinical_stage <- function(T_stage, N_stage, M_stage) {
  T_num <- as.numeric(str_extract(T_stage, "[0-9]"))
  
  if (M_stage == "M1") {
    return("Stage IV")
  } else if (N_stage == "N1") {
    return("Stage III")
  } else if (T_num >= 3) {
    return("Stage III")
  } else if (T_num == 2) {
    T_subtype <- str_extract(T_stage, "[a-z]+")
    if (T_subtype %in% c("b", "c")) {
      return("Stage II")
    } else {
      return("Stage I")
    }
  } else if (T_num == 1) {
    return("Stage I")
  } else {
    return("Unknown")
  }
}

# 4. 生成临床分期列
meta$clinical_stage <- mapply(assign_clinical_stage, meta$T_stage, meta$N_stage, meta$M_stage)
##如果上述报错，则回去看空值（unknown，是否删除完整）

# ========== 1. 检查并处理NA ==========
# 查看NA情况
na_check <- data.frame(
  T_NA = sum(is.na(meta$T_stage)),
  N_NA = sum(is.na(meta$N_stage)),
  M_NA = sum(is.na(meta$M_stage))
)
print(na_check)

# 5. 删除中间列（可选）
meta2 <- subset(meta, select = -c(stage,T_stage, N_stage, M_stage))##删除中间不需要的列

##这是将弄好分期的数据框meta2的clinical_stage列进行字符串的格式
meta2$clinical_stage = as.character(meta2$clinical_stage)
##后面分析都用meta2，因为meta2是从meta数据框清洗出来的
##
#做相应单个基因基因的KM曲线
# (2) 生存时间 
# 认清生存时间的单位（通常是月，也可以用天和年）;

range(meta$time)
meta$time = meta$time/30
range(meta$time)
##


library(survival)
library(survminer)
g = rownames(exprSet_sub)[9];g##这个[8]数字是可以更改的，数字几取得就是第几列基因
# 取第4个基因的名字
exprSet_sub <- exprSet_sub[, !colnames(exprSet_sub) %in% c("TCGA-CH-5738-01", "TCGA-Y6-A9XI-01", "TCGA-TK-A8OK-01")]##删除exprset_sub数据框中的数据，使其与meta2保持一致；

meta2$gene = ifelse(exprSet_sub[g,]> median(exprSet_sub[g,]),'high','low')
#新增一列在meta2中，按基因表达量中位数分组，
#提取 第几个基因[4/x/x],在所有样本中的表达量,计算中位数,高于中位数 = high,低于中位数 = low
#新增一列分组信息
table(meta2$gene)

sfit=survfit(Surv(time, event)~gene, data=meta2)
#拟合KM生存曲线,用时间和生存来拟合
ggsurvplot(sfit,pval =TRUE, data = meta2, risk.table = TRUE)
?ggsurvplot

##====绘制带标签的
library(survival)
library(survminer)

# 选择基因（第4个：IFT140）
g = rownames(exprSet_sub)[4]; g

# 删除异常样本（与meta2保持一致）
exprSet_sub <- exprSet_sub[, !colnames(exprSet_sub) %in% 
                             c("TCGA-CH-5738-01", "TCGA-Y6-A9XI-01", "TCGA-TK-A8OK-01")]

# 按中位数分组
meta2$gene_group = ifelse(exprSet_sub[g,] > median(exprSet_sub[g,]), 'High', 'Low')
table(meta2$gene_group)

# 拟合KM曲线
sfit = survfit(Surv(time, event) ~ gene_group, data = meta2)

# ========== 绘制带标签的KM曲线 ==========
p <- ggsurvplot(
  sfit,
  data = meta2,
  
  # 标题和标签
  title = paste("Kaplan-Meier Survival Curve:", g),           # 主标题：基因名
  xlab = "Time (Months)",                                      # X轴标签
  ylab = "Overall Survival Probability",                       # Y轴标签
  subtitle = "Grouped by median expression",                   # 副标题
  caption = "Data from TCGA-PRAD",                             # 底部注释
  
  # 图例标签
  legend.title = paste(g, "Expression"),                       # 图例标题
  legend.labs = c("High expression", "Low expression"),          # 图例分组名
  
  # 统计信息
  pval = TRUE,                                                 # 显示p值
  pval.method = TRUE,                                          # 显示检验方法
  pval.method.coord = c(0, 0.1),                               # p值方法位置
  pval.coord = c(0, 0.05),                                     # p值位置
  
  # 风险表
  risk.table = TRUE,                                           # 显示风险表
  risk.table.title = "Number at risk",                         # 风险表标题
  risk.table.col = "strata",                                   # 按分组着色
  risk.table.y.text = FALSE,                                   # 不显示Y轴文字
  
  # 中位生存线
  surv.median.line = "hv",                                     # 显示中位生存期
  
  # 置信区间
  conf.int = FALSE,                                            # 不显示置信区间
  
  # 配色
  palette = c("#E64B35", "#4DBBD5"),                           # 红=High, 蓝=Low
  
  # 字体大小
  font.title = c(16, "bold", "black"),
  font.subtitle = c(12, "plain", "grey30"),
  font.x = c(14, "bold"),
  font.y = c(14, "bold"),
  font.legend = c(12, "plain"),
  font.tickslab = c(11, "plain"),
  
  # 主题
  ggtheme = theme_bw() + 
    theme(plot.title = element_text(hjust = 0.5, face = "bold"),
          plot.subtitle = element_text(hjust = 0.5))
)

# 打印图形
print(p)

# 保存
ggsave(paste0("KM_", g, ".pdf"), p$plot, width = 8, height = 7, dpi = 300)
ggsave(paste0("KM_", g, ".png"), p$plot, width = 8, height = 7, dpi = 300)

#========
#循环9个基因完成绘制
library(survival)
library(survminer)

# 删除异常样本（只需做一次）
exprSet_sub <- exprSet_sub[, !colnames(exprSet_sub) %in% 
                             c("TCGA-CH-5738-01", "TCGA-Y6-A9XI-01", "TCGA-TK-A8OK-01")]

# 9个基因循环
genes <- rownames(exprSet_sub)

for (i in seq_along(genes)) {
  gene_name <- genes[i]
  
  # 分组
  meta2$group <- ifelse(exprSet_sub[gene_name,] > median(exprSet_sub[gene_name,]), 
                        'High', 'Low')
  
  # 拟合
  sfit <- survfit(Surv(time, event) ~ group, data = meta2)
  
  # 绘图（带基因名标签）
  p <- ggsurvplot(
    sfit,
    data = meta2,
    title = paste("KM Curve:", gene_name),
    subtitle = "TCGA-PRAD | Median expression grouping",
    xlab = "Time (months)",
    ylab = "Overall survival",
    legend.title = paste(gene_name, "expr"),
    legend.labs = c("High", "Low"),
    pval = TRUE,
    pval.method = TRUE,
    risk.table = TRUE,
    risk.table.title = "No. at risk",
    surv.median.line = "hv",
    palette = c("#E64B35", "#4DBBD5"),
    ncensor.plot = TRUE,  # 显示删失点
    ggtheme = theme_bw()
  )
  
  # 保存
  pdf(paste0("KM_", gene_name, ".pdf"), width = 8, height = 7)
  print(p)
  dev.off()
  
  cat("完成:", gene_name, "\n")
}
