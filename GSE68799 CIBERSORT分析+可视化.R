library(ggplot2)
library(pheatmap)
library(tidyverse)
library(limma)
library(CIBERSORT)
library(reshape2)

# 设置工作目录
setwd("D:/临时文件/cibersort")
rm(list=ls(all=TRUE))

# 1. 数据加载与预处理
expr_data <- read.table("GSE68799_NPC_FPKM.txt", 
                        header = TRUE, 
                        sep = "\t", 
                        row.names = 1,
                        stringsAsFactors = FALSE)

# 提取基因符号（去掉染色体信息）
geneNames <- gsub("_.*", "", rownames(expr_data))
uniqueGENESYMBOL <- make.unique(geneNames)
rownames(expr_data) <- uniqueGENESYMBOL

# 2. 数据转换与标准化
qx <- quantile(as.matrix(expr_data), c(0, 0.25, 0.5, 0.75, 0.99, 1.0), na.rm = TRUE)
LogC <- (qx[5] > 100) || 
  (qx[6] - qx[1] > 50 && qx[2] > 0) || 
  (qx[2] > 0 && qx[2] < 1 && qx[4] > 1 && qx[4] < 2)

if(LogC) {
  expr_data[expr_data <= 0] <- 0.001
  expr_data <- log2(expr_data + 1)
  print("log2 transform finished")
} else {
  print("log2 transform not required")
}

expr_normalized <- normalizeBetweenArrays(as.matrix(expr_data))
boxplot(expr_normalized, outline = FALSE, notch = FALSE, las = 2, main = "Normalized Expression")

# 3. CIBERSORT分析
data(LM22)
cibersort_results <- cibersort(
  sig_matrix = LM22,
  mixture_file = expr_normalized,
  perm = 100,
  QN = FALSE
)

# 4. 结果处理与保存
immune_proportions <- cibersort_results[, 1:22]
immune_proportions <- immune_proportions[, colSums(immune_proportions) > 0]
write.csv(immune_proportions, "GSE68799_CIBERSORT_Results.csv")

# 5. 热图可视化
pheatmap(immune_proportions,
         color = colorRampPalette(c(rep("skyblue",3.5),"#FEFCFB",rep("#ED5467",3.5)))(50),,
         border_color = "skyblue",
         show_colnames = TRUE, 
         show_rownames = TRUE,
         cluster_rows = TRUE,
         cluster_cols = TRUE,
         scale = "row",
         main = "GSE68799 - Immune Cell Proportions Heatmap",
         fontsize_row = 8,
         fontsize_col = 6,
         angle_col = 45)

# 6. 免疫细胞比例堆积图
result_data <- as.data.frame(immune_proportions)
result_data$Samples <- rownames(result_data)
melted_data <- melt(result_data, 
                    id.vars = "Samples",
                    variable.name = "celltype",
                    value.name = "proportion")

# 定义22种免疫细胞类型的颜色
mycolors <- c('#D4E2A7','#88D7A4','#A136A1','#BAE8BC','#C757AF',
              '#DF9FCE','#D5E1F1','#305691','#B6C2E7','#E8EFF7',
              '#9FDFDF','#EEE0F5','#267336','#98CEDD','#CDE2EE',
              '#DAD490','#372E8A','#4C862D','#81D5B0','#BAE8C9',
              '#A7DCE2','#AFDE9C')

# 绘制堆积比例图
ggplot(melted_data, aes(x = Samples, y = proportion, fill = celltype)) +
  geom_bar(stat = "identity", position = "fill") +
  scale_fill_manual(values = mycolors) +
  labs(title = "GSE68799 - Immune Cell Composition",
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
    panel.grid.minor = element_blank()
  ) +
  guides(fill = guide_legend(ncol = 2))

# 保存为PDF
ggsave("GSE68799_immune_cell_proportions.pdf", width = 12, height = 8)

# 7. 添加含显著性P值的分组箱式图 -------------------------------------------------
# 准备分组信息
# 创建分组向量
# 使用 immune_proportions 的行名作为样本名
sample_names <- rownames(immune_proportions)

# 确认正常样本名正确输入
normal_samples <- c("X742T", "X727T", "X721T", "X703T")  # 修正了空格错误

# 创建分组信息向量
group_info <- ifelse(sample_names %in% normal_samples, "Normal", "Tumor")

# 构建分组数据框
group_df <- data.frame(Samples = sample_names, Group = group_info)

# 合并免疫结果和分组信息
result_with_group <- cbind(immune_proportions, group_df)

# 转换为长格式
melted_group_data <- melt(result_with_group, 
                          id.vars = c("Samples", "Group"),
                          variable.name = "CellType",
                          value.name = "Proportion")


library(ggpubr)

# 定义颜色
group_colors <- c(Normal = "#6BAED6", Tumor = "#FD8D3C")

# 自动计算y轴最大值以避免p值标签溢出
y_max <- max(melted_group_data$Proportion, na.rm = TRUE)

# 调整图像尺寸：每5个细胞类型约给1单位宽度
cell_num <- length(unique(melted_group_data$CellType))
plot_width <- max(12, cell_num * 0.7)

# 输出PDF图像
pdf(file = "GSE68799_immune_cell_comparison_optimized.pdf", width = plot_width, height = 8)

ggboxplot(
  data = melted_group_data,
  x = "CellType",
  y = "Proportion",
  color = "Group",
  palette = group_colors,
  add = "jitter",
  shape = "Group",
  outlier.shape = NA,       # 不显示离群值
  ylab = "Proportion",
  xlab = "",
  legend = "right"
) +
  stat_compare_means(
    aes(group = Group),
    method = "t.test",
    label = "p.signif",
    hide.ns = TRUE,
    size = 4,
    label.y = y_max * 1.1   # 自动调整 p 值标签高度
  ) +
  theme_classic(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 11),
    axis.text.y = element_text(size = 12),
    axis.title = element_text(size = 14, face = "bold"),
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
    legend.title = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 10)
  ) +
  labs(
    title = "Immune Cell Composition in Nasopharyngeal Carcinoma",
    fill = "Group"
  )

dev.off()

