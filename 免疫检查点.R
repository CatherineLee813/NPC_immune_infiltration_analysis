library(tidyverse)
library(data.table)
library(pheatmap)
library(GSVA)
library(GSEABase)

setwd("D:/临时文件/cibersort")
expr <- fread("GSE102349_NPC_mRNA_processed.txt", header = TRUE)

# 第一列为基因符号
expr <- as.data.frame(expr)
rownames(expr) <- expr$`Gene Symbol`
expr$`Gene Symbol` <- NULL

# 检查前几行
head(expr[,1:5])
icp_genes <- c(
  "PDCD1","CD274","PDCD1LG2","CTLA4",
  "CD80","CD86","LAG3","HAVCR2","TIGIT",
  "CD276","VTCN1","VSIR","BTLA",
  "ICOS","TNFRSF9","TNFRSF18",
  "IDO1","IDO2","PVR","PVRL2",
  "CEACAM1","ADORA2A","SIGLEC15","CD47"
)

# 检查哪些基因在数据中
#icp_in_data <- intersect(icp_genes, rownames(expr))
#missing_icp <- setdiff(icp_genes, rownames(expr))

#cat("找到了这些免疫检查点基因：\n")
#print(icp_in_data)

#cat("\n以下基因未在表达矩阵中找到（可能为未测到或注释差异）：\n")
#print(missing_icp)
#找到了23个，有1个没有，可以继续分析
icp_expr <- expr[icp_in_data, ]

# 查看前几行
head(icp_expr)

#绘制免疫检查点基因表达热图
# 归一化（Z-score by gene）以使热图更直观
icp_expr_z <- t(scale(t(icp_expr)))

pheatmap(icp_expr_z,
         cluster_rows = TRUE,
         cluster_cols = TRUE,
         fontsize = 10,
         main = "Immune Checkpoint Expression (Z-score)")

#免疫检查点基因间相关性分析
cor_mat <- cor(t(icp_expr), method = "spearman")

pheatmap(cor_mat,
         cluster_rows = TRUE,
         cluster_cols = TRUE,
         main = "Correlation between Immune Checkpoint Genes")

#计算 ssGSEA 免疫检查点活性评分（GSVA）
icp_list <- list(Immune_Checkpoints = icp_in_data)

gsvaPar <- gsvaParam(exprData = as.matrix(expr),
                     geneSets = icp_list,
                     kcdf = "Gaussian")
#gsvaPar
gsva.es <- gsva(gsvaPar, verbose = F)

# 查看每个样本的得分
head(gsva.es)

# 若需要绘制得分分布
boxplot(gsva.es[1,], main="Immune Checkpoint ssGSEA Score")

# 免疫检查点基因的 Consensus Clustering（一致性聚类）
library(ConsensusClusterPlus)
# 免疫检查点基因列表
icg <- c(
  "PDCD1","CD274","PDCD1LG2","CTLA4","LAG3","TIGIT","HAVCR2","BTLA","TNFRSF9",
  "ICOS","CD80","CD86","CD47","CD276","VTCN1","PVR","PVRL2","CEACAM1"
)

# 提取表达矩阵
mat <- expr[intersect(icg, rownames(expr)), ]

# 一致性聚类（k=2 到 6）
results <- ConsensusClusterPlus(
  as.matrix(mat),
  maxK = 6,
  reps = 1000,
  pItem = 0.8,
  pFeature = 1,
  title = "ICG_ConsensusCluster",
  clusterAlg = "hc",
  distance = "pearson",
  seed = 1234
)
#由图可知最佳聚类数为5
# 得到最佳聚类数
cluster_assign <- results[[5]]$consensusClass  # 例如选择 K=2


# T cell Dysfunction signature
dys_genes <- c("PDCD1","CTLA4","LAG3","HAVCR2","TIGIT","EOMES","TOX")

# Exclusion signature (myeloid + CAF)
exc_genes <- c("COL1A1","FAP","PDGFRB","CD163","MRC1","VCAN","S100A8","S100A9")

dys_score <- colMeans(expr[dys_genes, ], na.rm = TRUE)
exc_score <- colMeans(expr[exc_genes, ], na.rm = TRUE)

tide_like <- data.frame(
  sample = colnames(expr),
  Dysfunction = scale(dys_score),
  Exclusion = scale(exc_score),
  Combined = scale(dys_score - exc_score)
)

head(tide_like)
#Combined 越高 → 越可能响应 PD-1
#Exclusion 高 → 免疫排除、对 PD-1 不敏感
#可视化
library(reshape2)
df <- reshape2::melt(tide_like, id.vars = "sample")

ggplot(df, aes(variable, value, fill = variable)) +
  geom_boxplot() +
  theme_bw() +
  labs(
    title = "TIDE-like Dysfunction & Exclusion Scores",
    x = "",
    y = "Z-score"
  ) +
  scale_fill_brewer(palette = "Set2")

ggplot(tide_like, aes(Dysfunction, Exclusion)) +
  geom_point(size = 3, alpha = 0.7) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_hline(yintercept = 0, linetype = "dashed") +
  theme_bw() +
  labs(
    title = "TIDE-like TME Immune Landscape",
    x = "T cell Dysfunction (Z-score)",
    y = "T cell Exclusion (Z-score)"
  )

ggplot(tide_like, aes(Combined)) +
  geom_histogram(bins = 30, alpha = 0.7) +
  theme_bw() +
  labs(
    title = "Distribution of TIDE-like Combined Score",
    x = "Combined Score (Dys - Exc)",
    y = "Count"
  )
ggplot(tide_like, aes(Combined)) +
  geom_density(fill = "skyblue", alpha = 0.5) +
  theme_bw() +
  labs(
    title = "TIDE-like Combined Score Density",
    x = "Combined Score",
    y = "Density"
  )
#responder分类+可视化
tide_like$Responder <- ifelse(tide_like$Combined > 0, "Responder", "Non-responder")

ggplot(tide_like, aes(Responder, Combined, fill = Responder)) +
  geom_boxplot() +
  theme_bw() +
  labs(
    title = "Predicted ICB Response (TIDE-like)",
    y = "Combined Score",
    x = ""
  ) +
  scale_fill_brewer(palette = "Set1")

#大图
library(ggplot2)

pca <- prcomp(t(expr), scale = TRUE)
pca_df <- data.frame(
  PC1 = pca$x[,1],
  PC2 = pca$x[,2],
  Exhaustion = scale(dys_score),
  Cluster = factor(cluster_assign)
)

ggplot(pca_df, aes(PC1, PC2, color = Exhaustion, shape = Cluster)) +
  geom_point(size = 3) +
  scale_color_gradient(low = "blue", high = "red") +
  theme_minimal()
