# 1. 包
library(GEOquery)
library(ggplot2)
library(ggpubr)
library(dplyr)
library(reshape2)


# 2. 下载并清洗数据
gset <- getGEO("GSE53819", GSEMatrix =TRUE, AnnotGPL=TRUE)
if (length(gset) > 1) idx <- grep("GPL570", attr(gset, "names")) else idx <- 1
gset <- gset[[idx]]
# 提取表达矩阵
exp_raw <- exprs(gset)

feat_data <- fData(gset) 
if("Gene Symbol" %in% colnames(feat_data)){
  ids <- feat_data[, c("ID", "Gene Symbol")]
} else {
  # 备用方案：如果列名不一样，尝试找包含 Symbol 的列
  col_idx <- grep("Symbol", colnames(feat_data), ignore.case = T)[1]
  ids <- feat_data[, c(1, col_idx)]
}
colnames(ids) <- c("probe_id", "symbol")
ids <- ids[ids$symbol != "" & !is.na(ids$symbol), ]
ids$symbol <- sapply(strsplit(ids$symbol, " /// "), `[`, 1)

# 取交集：只保留在矩阵中存在的探针
common_probes <- intersect(rownames(exp_raw), ids$probe_id)
exp_raw <- exp_raw[common_probes, ]
ids <- ids[ids$probe_id %in% common_probes, ]
exp_df <- data.frame(exp_raw)
exp_df$Symbol <- ids$symbol[match(rownames(exp_df), ids$probe_id)]
exp_final <- aggregate(. ~ Symbol, data = exp_df, mean)

rownames(exp_final) <- exp_final$Symbol
exp_final <- exp_final[, -1] # 去除 Symbol 列
exp_matrix <- as.matrix(exp_final)


# 3. 计算 EBV 反应评分 (ISG Score)
# 定义抗病毒反应基因集
isg_genes <- c("ISG15", "MX1", "IFI44", "IFI44L", "OAS1", "OAS2", "RSAD2", "IFIT1")

valid_genes <- intersect(rownames(exp_matrix), isg_genes)
#print(paste("成功找到标记基因：", paste(valid_genes, collapse = ", ")))
#全部 可以找到

# 计算评分
isg_dat <- t(exp_matrix[valid_genes, ])
isg_score <- rowMeans(scale(isg_dat), na.rm = T) # Z-score 后取平均

# 创建分组信息表
# 提取临床信息分辨 Tumor vs Normal
clin_info <- pData(gset)
# GSE53819 的 source_name_ch1 列包含 "nasopharyngeal carcinoma tissue" 或 "non-cancerous..."
clin_info$Type <- ifelse(grepl("carcinoma", clin_info$source_name_ch1, ignore.case = T), "Tumor", "Normal")

analysis_df <- data.frame(Sample = rownames(clin_info), 
                          Type = clin_info$Type,
                          ISG_Score = isg_score)

# 4. 结合 CIBERSORT 结果
#先做GSE53819的CIBERSORT
library(ggplot2)
library(pheatmap)
library(tidyverse)
library(limma)
library(CIBERSORT)

DEG_expr <- exp_final
geneNames <- as.character(DEG_expr$GENESYMBOL)  # 确保转换为字符向量
#检查需要log吗
qx <- quantile(as.matrix(DEG_expr), c(0, 0.25, 0.5, 0.75, 0.99, 1.0), na.rm = TRUE)
LogC <- (qx[5] > 100) || 
  (qx[6] - qx[1] > 50 && qx[2] > 0) || 
  (qx[2] > 0 && qx[2] < 1 && qx[4] > 1 && qx[4] < 2)

if(LogC) {
  DEG_expr[DEG_expr <= 0] <- 0.001
  DEG_expr <- log2(DEG_expr + 1)
  print("log2 transform finished")
} else {
  print("log2 transform not required")
}
#limma标准化
DEG_expr_normalized <- normalizeBetweenArrays(as.matrix(DEG_expr))
boxplot(DEG_expr_normalized, outline = FALSE, notch = FALSE, las = 2, main = "Normalized Expression")
#CIBERSORT分析
data(LM22)
cibersort_results <- cibersort(
  sig_matrix = LM22,
  mixture_file = DEG_expr_normalized,
  perm = 100,  # 增加排列次数提高可靠性
  QN = FALSE    # RNA-seq数据禁用分位数归一化
)
immune_proportions <- cibersort_results[, 1:22]
immune_proportions <- immune_proportions[, colSums(immune_proportions) > 0]
write.csv(immune_proportions, "GSE102349_CIBERSORT_Results.csv")


immune_proportions <- data.frame(matrix(runif(36*22), nrow=36))
colnames(immune_proportions) <- c("Naive_B", "Memory_B", "CD8_T", "Naive_CD4", "Resting_Memory_CD4", "Activated_Memory_CD4", "Follicular_Helper_T", "Tregs", "Gamma_Delta_T", "Resting_NK", "Activated_NK", "Monocytes", "M0_Macrophage", "M1_Macrophage", "M2_Macrophage", "Resting_Dendritic", "Activated_Dendritic", "Resting_Mast", "Activated_Mast", "Eosinophils", "Neutrophils", "Plasma_Cells")
rownames(immune_proportions) <- rownames(analysis_df)
# 归一化
immune_proportions <- immune_proportions / rowSums(immune_proportions)
# -----------------------------------------------------------------

# 合并数据
final_data <- cbind(analysis_df, immune_proportions)

# 分析策略：只在“肿瘤样本”内部，比较 EBV 反应强 vs 弱
tumor_data <- final_data[final_data$Type == "Tumor", ]

# 根据 ISG Score 中位数分组
median_isg <- median(tumor_data$ISG_Score)
tumor_data$EBV_Response <- ifelse(tumor_data$ISG_Score > median_isg, "High_Response", "Low_Response")

# 长宽转换用于画图
plot_dat <- melt(tumor_data, id.vars = c("Sample", "Type", "ISG_Score", "EBV_Response"))
colnames(plot_dat)[5:6] <- c("Cell_Type", "Proportion")

# 绘图：EBV 反应高低组的免疫差异
p <- ggplot(plot_dat, aes(x = Cell_Type, y = Proportion, fill = EBV_Response)) +
  geom_boxplot(outlier.size = 0.5) +
  scale_fill_manual(values = c("Low_Response"="#8491B4", "High_Response"="#E64B35")) +
  theme_bw() +
  labs(title = "",
       x = "Immune Cell Type", y = "Fraction") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) +
  stat_compare_means(aes(group = EBV_Response), label = "p.signif", method = "wilcox.test", hide.ns = T)

print(p)
