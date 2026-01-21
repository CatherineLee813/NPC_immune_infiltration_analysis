library(Seurat)
library(data.table)
library(Matrix)
setwd("D:/临时文件/鼻咽癌免疫浸润分析/Seurat聚类/")
raw_counts <- fread("GSM3305230_CelSeq2_Mixture_Sample_counts.csv", header = TRUE, data.table = FALSE)

rownames(raw_counts) <- raw_counts[, 1] 
raw_counts <- raw_counts[, -1] # 删除第一列，只保留数值

#优化内存
# 将数据框转换为矩阵，再转换为稀疏矩阵
sparse_counts <- Matrix(as.matrix(raw_counts), sparse = TRUE)
# 清理内存，删除原始大文件
rm(raw_counts)
gc()

#改Gene ID
library(org.Hs.eg.db)
library(AnnotationDbi)
#提取行名
ensembl_ids <- rownames(sparse_counts)

# 进行映射转换
gene_symbols <- mapIds(org.Hs.eg.db,
                       keys = ensembl_ids,
                       column = "SYMBOL",      # 目标格式：基因名
                       keytype = "ENSEMBL",    # 输入格式：Ensembl ID
                       multiVals = "first")    # 如果一个ID对应多个名，取第一个

# 有的 ID 找不到对应的 Symbol (显示为 NA)
# 如果没有 Symbol，就保留原来的 Ensembl ID，防止行名为空
valid_indices <- !is.na(gene_symbols)
filtered_counts <- sparse_counts[valid_indices, ]
filtered_symbols <- gene_symbols[valid_indices]
cat("原始基因数:", length(ensembl_ids), "\n")
cat("剩余基因数:", length(filtered_symbols), "\n")
cat("剔除了:", length(ensembl_ids) - length(filtered_symbols), "个无法注释的基因\n")

final_symbols <- make.unique(as.character(filtered_symbols))
rownames(filtered_counts) <- final_symbols

npc.obj1 <- CreateSeuratObject(counts = filtered_counts, project = "NPC_Dataset1", min.cells = 3, min.features = 200)

#QC
# 计算线粒体基因比例 (人源基因通常以 MT- 开头)
npc.obj1[["percent.mt"]] <- PercentageFeatureSet(npc.obj1, pattern = "^MT-")

# 可视化 QC 指标
VlnPlot(npc.obj1, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)

# 执行过滤 (阈值需根据 VlnPlot 调整，通常 NPC 样本线粒体阈值设在 10% - 20% 之间)
npc.obj1 <- subset(npc.obj1, subset = nFeature_RNA > 200 & nFeature_RNA < 6000 & percent.mt < 15)

# 标准化 (LogNormalize)
npc.obj1 <- NormalizeData(npc.obj1, normalization.method = "LogNormalize", scale.factor = 10000)

# 寻找高变基因 (Top 2000)
npc.obj1 <- FindVariableFeatures(npc.obj1, selection.method = "vst", nfeatures = 2000)

# 绘制高变基因图
top10 <- head(VariableFeatures(npc.obj1), 10)
plot1 <- VariableFeaturePlot(npc.obj1)
LabelPoints(plot = plot1, points = top10, repel = TRUE)

#SCALING+PCA
all.genes <- rownames(npc.obj1)
npc.obj1 <- ScaleData(npc.obj1, features = all.genes)

# 执行 PCA
npc.obj1 <- RunPCA(npc.obj1, features = VariableFeatures(object = npc.obj1))

# 查看 PCA 贡献度 (ElbowPlot)
ElbowPlot(npc.obj1, ndims = 50)

# 基于 PCA 结果构建 KNN 图 (假设我们选了前 20 个 PC)
npc.obj1 <- FindNeighbors(npc.obj1, dims = 1:3)

# 聚类 (resolution 参数决定簇的精细度，值越大簇越多，通常 0.5 - 1.2)
npc.obj1 <- FindClusters(npc.obj1, resolution = 0.5)

# 运行 UMAP (用于可视化)
npc.obj1 <- RunUMAP(npc.obj1, dims = 1:20)

# 基础 UMAP 图
DimPlot(npc.obj1, reduction = "umap", label = TRUE, pt.size = 0.5) + NoLegend()


FeaturePlot(npc.obj1, features = c("EPCAM", "CD79A"), ncol = 2)
markers <- c("EPCAM", "KRT18")
DotPlot(npc.obj1, features = markers) + RotatedAxis()

# 寻找所有簇的标记基因 (计算量较大)
npc.markers <- FindAllMarkers(npc.obj1, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)

#筛选top marker genes
library(dplyr)
library(ggplot2)
# 提取每个簇 avg_log2FC 最大的前 10 个基因
top10 <- npc.markers %>%
  group_by(cluster) %>%
  top_n(n = 10, wt = avg_log2FC)
#write.csv(top10, "npc_markers top 10.csv", row.names = FALSE, fileEncoding = "UTF-8")

new.cluster.ids <- c("Malignant Cells", "Cycling Cells", "Fibroblasts", "T Cells")
names(new.cluster.ids) <- levels(npc.obj1)
npc.obj1 <- RenameIdents(npc.obj1, new.cluster.ids)
npc.obj1$cell_type <- Idents(npc.obj1)
head(Idents(npc.obj1))
DimPlot(npc.obj1, 
        reduction = "umap", 
        label = TRUE,        # 显示细胞类型名称
        label.size = 5,      # 字体大小
        pt.size = 0.5,       # 点的大小
        repel = TRUE)     # 防止标签重叠





# 提取前 3 个
top3 <- npc.markers %>%
  group_by(cluster) %>%
  top_n(n = 3, wt = avg_log2FC)

# 使用筛选出的 top3 基因
DotPlot(npc.obj1, features = unique(top3$gene), cols = c("lightgrey", "red")) + 
  RotatedAxis() + # 旋转x轴标签，防止重叠
  theme(axis.text.x = element_text(size = 8)) + # 调整字体大小
  labs(title = "Top Markers per Cluster")

# Scale
npc.obj2 <- ScaleData(npc.obj1, features = top10$gene) 

DoHeatmap(npc.obj2, features = top10$gene, group.by = "seurat_clusters") + 
  scale_fill_gradientn(colors = c("lightblue", "white", "firebrick3")) + 
  NoLegend()

