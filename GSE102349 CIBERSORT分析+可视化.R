library(ggplot2)
library(pheatmap)
library(tidyverse)
library(limma)
library(CIBERSORT)

# 设置工作目录
setwd("D:/临时文件/cibersort")
rm(list=ls(all=TRUE))

# 1. 数据加载与预处理
# 读取表达矩阵（确保字符串不被转为因子）
DEG_expr <- read.table("GSE102349_NPC_mRNA_processed.txt", 
                       header = TRUE, 
                       sep = "\t", 
                       row.names = 1,
                       stringsAsFactors = FALSE)  # 关键修复：防止字符串转为因子

# 提取基因符号并创建唯一行名
geneNames <- as.character(DEG_expr$GENESYMBOL)  # 确保转换为字符向量
uniqueGENESYMBOL <- make.unique(geneNames)
rownames(DEG_expr) <- uniqueGENESYMBOL
DEG_expr$GENESYMBOL <- NULL  # 移除基因符号列
DEG_expr$ENTREZID <- NULL    # 移除ENTREZID列（如果存在）

# 2. 数据转换与标准化
# 检查是否需要log2转换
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

# 使用limma进行分位数标准化
DEG_expr_normalized <- normalizeBetweenArrays(as.matrix(DEG_expr))
boxplot(DEG_expr_normalized, outline = FALSE, notch = FALSE, las = 2, main = "Normalized Expression")

# 3. CIBERSORT分析
# 加载LM22特征矩阵
data(LM22)

# 运行CIBERSORT（RNA-seq数据设置QN=FALSE）
cibersort_results <- cibersort(
  sig_matrix = LM22,
  mixture_file = DEG_expr_normalized,
  perm = 100,  # 增加排列次数提高可靠性
  QN = FALSE    # RNA-seq数据禁用分位数归一化
)

# 4. 结果处理与保存
# 提取细胞比例结果（前22列）
immune_proportions <- cibersort_results[, 1:22]

# 删除全零的细胞类型列
immune_proportions <- immune_proportions[, colSums(immune_proportions) > 0]

# 保存结果
write.csv(immune_proportions, "GSE102349_CIBERSORT_Results.csv")

# 5. 热图可视化
# 绘制热图
pheatmap(immune_proportions,  
         color = colorRampPalette(c(rep("skyblue",3.5),"#FEFCFB",rep("#ED5467",3.5)))(50),,
         border_color = "skyblue",
         show_colnames = TRUE, 
         show_rownames = TRUE,
         cluster_rows = TRUE,
         cluster_cols = TRUE,
         scale = "row",          # 按行标准化
         main = "GSE102349 - Immune Cell Proportions Heatmap",
         fontsize_row = 8,
         fontsize_col = 6,
         angle_col = 45)
