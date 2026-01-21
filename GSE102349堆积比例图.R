library(ggplot2)
library(pheatmap)
library(tidyverse)
library(limma)
library(CIBERSORT)
library(reshape2) # 添加reshape2包用于数据转换

# 设置工作目录
setwd("D:/临时文件/cibersort")
rm(list=ls(all=TRUE))

# 1. 数据加载与预处理
DEG_expr <- read.table("GSE102349_NPC_mRNA_processed.txt", 
                       header = TRUE, 
                       sep = "\t", 
                       row.names = 1,
                       stringsAsFactors = FALSE)

# 提取基因符号并创建唯一行名
geneNames <- as.character(DEG_expr$GENESYMBOL)
uniqueGENESYMBOL <- make.unique(geneNames)
rownames(DEG_expr) <- uniqueGENESYMBOL
DEG_expr$GENESYMBOL <- NULL
DEG_expr$ENTREZID <- NULL

# 2. 数据转换与标准化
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

DEG_expr_normalized <- normalizeBetweenArrays(as.matrix(DEG_expr))
boxplot(DEG_expr_normalized, outline = FALSE, notch = FALSE, las = 2, main = "Normalized Expression")

# 3. CIBERSORT分析
data(LM22)
cibersort_results <- cibersort(
  sig_matrix = LM22,
  mixture_file = DEG_expr_normalized,
  perm = 100,
  QN = FALSE
)

# 4. 结果处理与保存
immune_proportions <- cibersort_results[, 1:22]
immune_proportions <- immune_proportions[, colSums(immune_proportions) > 0]
write.csv(immune_proportions, "GSE102349_CIBERSORT_Results.csv")

# 5. 热图可视化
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

# 6. 添加免疫细胞比例堆积图 ----------------------------------------------------------
# 数据整理
# 将结果转换为适合ggplot的长格式数据
result_data <- as.data.frame(immune_proportions)
result_data$Samples <- rownames(result_data)  # 添加样本列

# 使用melt转换数据格式
melted_data <- melt(result_data, 
                    id.vars = "Samples",
                    variable.name = "celltype",
                    value.name = "proportion")

# 定义22种免疫细胞类型的颜色方案
mycolors <- c('#D4E2A7','#88D7A4','#A136A1','#BAE8BC','#C757AF',
              '#DF9FCE','#D5E1F1','#305691','#B6C2E7','#E8EFF7',
              '#9FDFDF','#EEE0F5','#267336','#98CEDD','#CDE2EE',
              '#DAD490','#372E8A','#4C862D','#81D5B0','#BAE8C9',
              '#A7DCE2','#AFDE9C')

# 确保颜色数量与细胞类型数量匹配
if (length(unique(melted_data$celltype)) > length(mycolors)) {
  mycolors <- colorRampPalette(mycolors)(length(unique(melted_data$celltype)))
}

# 绘制堆积比例图
pdf(file="GSE102349_immune_cell_proportions.pdf", width = 12, height = 8)
ggplot(melted_data, aes(x = Samples, y = proportion, fill = celltype)) +
  geom_bar(stat = "identity", position = "fill") +
  scale_fill_manual(values = mycolors) +
  labs(title = "GSE102349 - Immune Cell Composition",
       x = "Samples",
       y = "Proportion",
       fill = "Cell Type") +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6),
    axis.text.y = element_text(size = 10),
    axis.title = element_text(size = 12, face = "bold"),
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    legend.title = element_text(size = 10, face = "bold"),
    legend.text = element_text(size = 8),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(colour = "gray", fill = NA, size = 0.5)
  ) +
  guides(fill = guide_legend(ncol = 2))  # 分两列显示图例
dev.off()

# 可选：添加样本分组信息（如果需要）
# 示例代码（需提供分组文件）
# group_info <- read.csv("sample_groups.csv")
# melted_data <- merge(melted_data, group_info, by = "Samples")
# 然后在ggplot中使用facet_wrap(~Group)进行分面

