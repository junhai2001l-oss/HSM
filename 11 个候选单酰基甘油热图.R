rm(list = ls())
library(pheatmap)
library(RColorBrewer)

df <- read.csv(
  "D:\\Desktop\\代谢组\\文章用图\\11 个候选单酰基甘油\\heatmap.csv",
  header = TRUE,
  row.names = 1,
  check.names = FALSE
)
# 3. 转换为数值矩阵
mat <- as.matrix(df)
storage.mode(mat) <- "numeric"
# 4. log2转换
mat_log2 <- log2(mat)
mat_log2_t <- t(mat_log2)
# 5. 添加样本分组信息
group <- ifelse(
  grepl("^HSM", rownames(mat)),
  "HSM",
  ifelse(
    grepl("^LSMC", rownames(mat)),
    "LSMC",
    "LSM"
  )
)
annotation_col <- data.frame(
  Group = factor(
    group,
    levels = c("HSM", "LSM", "LSMC")
  )
)
# 注意：现在注释对应的是列名
rownames(annotation_col) <- rownames(mat)
annotation_colors <- list(
  Group = c(
    HSM  = "#ADD8E6",
    LSM  = "#E64B35",
    LSMC = "#87CEEB"
  ))
# 6. 设置分组颜色
limit <- max(abs(mat_log2_t), na.rm = TRUE)
my_breaks <- seq(
  -limit,
  limit,
  length.out = 101
)
my_colors <- colorRampPalette(
  c("#2166AC", "#F7F7F7", "#B2182B")
)(100)
# 7. 绘制热图
pheatmap(
  mat_log2_t,# 行：代谢物进行聚类
  cluster_rows = TRUE,# 列：样本保持原始顺序
  cluster_cols = FALSE,# 聚类参数
  clustering_distance_rows = "euclidean",
  clustering_method = "complete", # 颜色
  color = my_colors,
  breaks = my_breaks,# 样本分组注释
  annotation_col = annotation_col,
  annotation_colors = annotation_colors,# HSM、LSM、LSMC之间留空
  gaps_col = c(6, 12), # 字体大小
  fontsize = 10,
  fontsize_row = 9,
  fontsize_col = 10,# 格子大小
  cellwidth = 25,
  cellheight = 25,# 横坐标样本名旋转
  angle_col = 45,# 边框
  border_color = "white",# 标题
  main = "Monoradylglycerols",# 图例
  legend = TRUE)

