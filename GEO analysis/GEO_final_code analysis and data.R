##全流程【GEO数据整理、分组及差异基因分析】
rm(list = ls())

library(tidyverse)
library(GEOquery)
library(limma)
library(data.table)
library(readxl)
library(ggplot2)
library(ggrepel)
library(cowplot)

setwd("E:/TCGA_分析/GEO_前列腺癌/")

############################################################
# 1. 下载并读取GSE46602表达数据
############################################################

gset <- getGEO("GSE46602", destdir = ".", AnnotGPL = FALSE, getGPL = FALSE)

exp <- exprs(gset[[1]])
boxplot(exp, outline = FALSE, notch = TRUE, las = 2)
exp <- normalizeBetweenArrays(exp)
boxplot(exp, outline = FALSE, notch = TRUE, las = 2)
range(exp)

# 如果表达矩阵范围很大，比如大于100，再进行log2转换
# exp <- log2(exp + 1)
############################################################
# 2. GPL570探针注释转换
############################################################

GPL_anno <- fread("GPL570.txt", data.table = FALSE)

anno <- GPL_anno %>%
  dplyr::select(ID, `Gene Symbol`) %>%
  filter(`Gene Symbol` != "") %>%
  separate(`Gene Symbol`, into = c("gene_symbol", "drop"), sep = " /// ") %>%
  dplyr::select(ID, gene_symbol)

exp2 <- as.data.frame(exp) %>%
  mutate(ID = rownames(.)) %>%
  inner_join(anno, by = "ID") %>%
  dplyr::select(ID, gene_symbol, everything())

# 多个探针对应同一个基因时，取平均值
exp3 <- exp2 %>%
  dplyr::select(-ID) %>%
  aggregate(. ~ gene_symbol, data = ., mean) %>%
  column_to_rownames("gene_symbol")

############################################################
# 3. 提取临床信息并构建分组
############################################################
rt1 <- pData(gset[[1]])

# 保存原始临床信息，方便检查
write.table(
  rt1,
  file = "GSE46602_clinical_information.txt",
  sep = "\t",
  row.names = TRUE,
  col.names = NA,
  quote = FALSE
)

# 根据title判断良性和肿瘤
group_list <- ifelse(
  str_detect(rt1$title, "Benign"),
  "Control",
  "Tumor"
)

table(group_list)

rt2 <- data.frame(
  group = group_list,
  row.names = rownames(rt1)
)

# 保证表达矩阵和分组信息样本顺序一致
exp3 <- exp3[, rownames(rt2)]

identical(colnames(exp3), rownames(rt2))


############################################################
# 4. limma差异分析：Tumor vs Control
############################################################

group_list <- factor(rt2$group, levels = c("Control", "Tumor"))

design <- model.matrix(~ group_list)
colnames(design) <- c("Intercept", "Tumor_vs_Control")

fit <- lmFit(exp3, design)
fit2 <- eBayes(fit)

DEG <- topTable(
  fit2,
  coef = "Tumor_vs_Control",
  number = Inf,
  adjust.method = "BH"
)

DEG <- na.omit(DEG)
DEG$gene <- rownames(DEG)

# 差异筛选标准
logFC_cutoff <- 0.4
p_cutoff <- 0.05

DEG <- DEG %>%
  mutate(
    change = case_when(
      logFC > logFC_cutoff & P.Value < p_cutoff ~ "UP",
      logFC < -logFC_cutoff & P.Value < p_cutoff ~ "DOWN",
      TRUE ~ "NOT"
    )
  )

table(DEG$change)

write.csv(DEG, "GSE46602_all_DEG_results.csv", row.names = FALSE)


############################################################
# 5. 读取富集1.xlsx中的46个候选基因
############################################################

gene_list <- read_excel("TWAS筛选的基因.xlsx")

# 默认读取Excel第一列作为基因名
target_genes <- unique(gene_list[[1]])

target_genes <- target_genes[!is.na(target_genes)]
target_genes <- as.character(target_genes)

############################################################
# 6. 从差异分析结果中提取46个候选基因
############################################################

target_DEG <- DEG %>%
  filter(gene %in% target_genes)

found_genes <- target_DEG$gene
missing_genes <- setdiff(target_genes, found_genes)

# 保存46个基因的差异分析结果
write.csv(
  target_DEG,
  "GSE46602_46genes_DEG_results.csv",
  row.names = FALSE
)

# 只提取有差异的候选基因
target_sig <- target_DEG %>%
  filter(change != "NOT")

write.csv(
  target_sig,
  "GSE46602_46genes_significant_DEG_results.csv",
  row.names = FALSE
)


############################################################
# 7. 绘制46个候选基因火山图
############################################################

# 只标注有差异的候选基因
target_DEG <- target_DEG %>%
  mutate(
    label = ifelse(change != "NOT", gene, "")
  )

volcano_46 <- ggplot(
  target_DEG,
  aes(x = logFC, y = -log10(P.Value))
) +
  geom_point(
    aes(color = change),
    size = 4,
    alpha = 0.9
  ) +
  scale_color_manual(
    values = c(
      "UP" = "#F8766D",
      "DOWN" = "#FDAE61",
      "NOT" = "grey35"
    )
  ) +
  geom_text_repel(
    aes(label = label, color = change),
    size = 3.2,
    fontface = "bold",
    max.overlaps = 100,
    box.padding = 0.4,
    point.padding = 0.3,
    segment.color = "grey40",
    segment.size = 0.4,
    show.legend = FALSE
  ) +
  geom_vline(
    xintercept = c(-logFC_cutoff, logFC_cutoff),
    linetype = "dashed",
    color = "grey40",
    linewidth = 0.5
  ) +
  geom_hline(
    yintercept = -log10(p_cutoff),
    linetype = "dashed",
    color = "grey40",
    linewidth = 0.5
  ) +
  labs(
    x = "log2FC",
    y = "-log10 Pvalue",
    title = "Differential expression of 46 candidate genes",
    subtitle = "GSE46602: Tumor vs Benign"
  ) +
  theme_bw() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 15),
    plot.subtitle = element_text(hjust = 0.5, size = 12),
    axis.title = element_text(face = "bold", size = 12),
    legend.position = "none"
  )

print(volcano_46)

ggsave(
  "GSE46602_46genes_volcano.pdf",
  volcano_46,
  width = 8,
  height = 6
)

ggsave(
  "GSE46602_46genes_volcano.png",
  volcano_46,
  width = 8,
  height = 6,
  dpi = 600
)


############################################################
# 8. 绘制46个基因中显著差异基因的条形图
############################################################

target_sig <- target_sig %>%
  arrange(logFC)

target_sig$gene <- factor(target_sig$gene, levels = target_sig$gene)

bar_46 <- ggplot(
  target_sig,
  aes(x = gene, y = logFC, fill = change)
) +
  geom_bar(
    stat = "identity",
    width = 0.7,
    alpha = 0.9
  ) +
  coord_flip() +
  scale_fill_manual(
    values = c(
      "UP" = "#F8766D",
      "DOWN" = "#FDAE61"
    )
  ) +
  geom_hline(
    yintercept = 0,
    color = "black",
    linewidth = 0.5
  ) +
  labs(
    x = "Gene",
    y = "log2FC",
    title = "Significantly differentially expressed genes among 46 candidates",
    fill = "Change"
  ) +
  theme_cowplot() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    axis.title = element_text(face = "bold", size = 12),
    axis.text.y = element_text(face = "bold"),
    legend.position = "top"
  )

print(bar_46)

ggsave(
  "GSE46602_46genes_DEG_barplot.pdf",
  bar_46,
  width = 7,
  height = 5
)

ggsave(
  "GSE46602_46genes_DEG_barplot.png",
  bar_46,
  width = 7,
  height = 5,
  dpi = 600
)


############################################################
############################################################
# 绘制显著差异候选基因横向条形图
############################################################

# 只保留46个基因中显著差异的基因
bar_df <- target_DEG %>%
  filter(change != "NOT") %>%
  arrange(logFC)

# 按logFC排序
bar_df$gene <- factor(bar_df$gene, levels = bar_df$gene)

# 添加-log10 P值
bar_df$neg_log10_p <- -log10(bar_df$P.Value)

# 绘图
p_bar <- ggplot(
  bar_df,
  aes(x = gene, y = logFC, fill = neg_log10_p)
) +
  geom_bar(
    stat = "identity",
    width = 0.85
  ) +
  coord_flip() +
  geom_hline(
    yintercept = 0,
    color = "black",
    linewidth = 0.6
  ) +
  geom_text(
    aes(
      label = round(logFC, 4),
      hjust = ifelse(logFC > 0, 1.15, -0.15)
    ),
    color = "red",
    size = 3,
    fontface = "bold"
  ) +
  scale_fill_gradient(
    low = "#1B2A41",
    high = "#5DADE2",
    name = "-log10 Pvalue"
  ) +
  labs(
    x = "",
    y = "log2FC",
    title = "A"
  ) +
  theme_bw() +
  theme(
    plot.title = element_text(
      hjust = -0.08,
      vjust = 1,
      size = 18,
      face = "bold"
    ),
    axis.title.x = element_text(face = "bold"),
    axis.text.y = element_text(color = "black"),
    legend.position = "right"
  )

p_bar

ggsave(
  "GSE46602_46genes_logFC_barplot.pdf",
  p_bar,
  width = 8,
  height = 6
)

ggsave(
  "GSE46602_46genes_logFC_barplot.png",
  p_bar,
  width = 8,
  height = 6,
  dpi = 600
)

##
############################################################
# 9. 基于GEO数据集中的富集1候选基因进行GO富集分析
# 不区分上调和下调
############################################################

library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(DOSE)
library(stringr)
library(dplyr)
library(ggplot2)

# 使用富集1.xlsx中的全部候选基因
gene_all <- target_genes

# 也可以只使用在GSE46602表达矩阵中找到的候选基因
# gene_all <- found_genes

# 推荐：使用在GEO表达矩阵中实际检测到的候选基因
gene_all <- found_genes

gene_all <- unique(gene_all)
gene_all <- gene_all[!is.na(gene_all)]


############################################################
# 10. SYMBOL转换为ENTREZID
############################################################

ids <- bitr(
  gene_all,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

ids <- ids[!duplicated(ids$SYMBOL), ]

cat("成功转换ENTREZID的基因数量：", nrow(ids), "\n")

write.csv(
  ids,
  "GSE46602_46genes_SYMBOL_to_ENTREZID.csv",
  row.names = FALSE
)

############################################################
# 11. GO富集分析
############################################################

go <- enrichGO(
  gene = ids$ENTREZID,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "ALL",
  pAdjustMethod = "BH",
  pvalueCutoff = 1,
  qvalueCutoff = 1,
  readable = TRUE
)

go.res <- as.data.frame(go)

write.csv(
  go.res,
  "GSE46602_46genes_GO_enrichment_all_results.csv",
  row.names = FALSE
)

go.sig <- go.res %>%
  filter(pvalue < 0.05)

write.csv(
  go.sig,
  "GSE46602_46genes_GO_enrichment_padj0.05.csv",
  row.names = FALSE
)


############################################################
# 12. GO分面条形图：BP / CC / MF
############################################################

if (nrow(go.res) > 0) {
  
  go.df <- go.res %>%
    filter(!is.na(pvalue)) %>%
    group_by(ONTOLOGY) %>%
    arrange(pvalue, .by_group = TRUE) %>%
    slice_head(n = 5) %>%
    ungroup()
  
  go.df$Description <- str_wrap(go.df$Description, width = 35)
  go.df$ONTOLOGY <- factor(go.df$ONTOLOGY, levels = c("BP", "CC", "MF"))
  
  go.df <- go.df %>%
    group_by(ONTOLOGY) %>%
    mutate(
      Description = factor(Description, levels = rev(unique(Description)))
    ) %>%
    ungroup()
  
  p_go_bar <- ggplot(
    go.df,
    aes(x = Count, y = Description, fill = p.adjust)
  ) +
    geom_bar(
      stat = "identity",
      width = 0.75
    ) +
    facet_grid(
      ONTOLOGY ~ .,
      scales = "free_y",
      space = "free_y"
    ) +
    scale_fill_gradient(
      low = "#E95F5F",
      high = "#2C7FB8",
      name = "p.adjust"
    ) +
    labs(
      x = "Count",
      y = NULL,
      title = "GO enrichment analysis of 46 candidate genes"
    ) +
    theme_bw() +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      strip.background = element_rect(fill = "grey85", color = "black"),
      strip.text.y = element_text(angle = 90, face = "bold"),
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      axis.text.y = element_text(size = 8, color = "black"),
      axis.text.x = element_text(size = 9, color = "black"),
      axis.title.x = element_text(size = 10, face = "bold"),
      legend.position = "right"
    )
  
  print(p_go_bar)
  
  ggsave(
    "GSE46602_46genes_GO_facet_barplot.pdf",
    p_go_bar,
    width = 10,
    height = 7
  )
  
  ggsave(
    "GSE46602_46genes_GO_facet_barplot.png",
    p_go_bar,
    width = 10,
    height = 7,
    dpi = 600
  )
}

############################################################
# 13. GO气泡图
############################################################

if (nrow(go.res) > 0) {
  
  go.dot.df <- go.res %>%
    filter(!is.na(p.adjust)) %>%
    group_by(ONTOLOGY) %>%
    arrange(p.adjust, .by_group = TRUE) %>%
    slice_head(n = 10) %>%
    ungroup()
  
  go.dot.df$Description <- str_wrap(go.dot.df$Description, width = 40)
  go.dot.df$logP <- -log10(go.dot.df$p.adjust)
  
  p_go_dot <- ggplot(
    go.dot.df,
    aes(x = logP, y = reorder(Description, logP))
  ) +
    geom_point(
      aes(size = Count, color = ONTOLOGY),
      alpha = 0.85
    ) +
    scale_color_manual(
      values = c(
        "BP" = "#E69F00",
        "CC" = "#56B4E9",
        "MF" = "#009E73"
      )
    ) +
    scale_size_continuous(range = c(3, 9)) +
    labs(
      x = "-log10(adjusted P value)",
      y = NULL,
      title = "GO enrichment dotplot of 46 candidate genes",
      size = "Gene count",
      color = "Ontology"
    ) +
    theme_bw() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
      axis.text.y = element_text(size = 8),
      legend.position = "right"
    )
  
  print(p_go_dot)
  
  ggsave(
    "GSE46602_46genes_GO_dotplot.pdf",
    p_go_dot,
    width = 10,
    height = 9
  )
  
  ggsave(
    "GSE46602_46genes_GO_dotplot.png",
    p_go_dot,
    width = 10,
    height = 9,
    dpi = 600
  )
}
##上述分析完成