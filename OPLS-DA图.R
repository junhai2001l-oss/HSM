rm(list = ls())
library(ggplot2)
library(ggrepel)
library(dplyr)
library(scales)
# ============================================================
# 1. 读取OPLS-DA得分数据
# ============================================================
score <- read.csv(
  "D:\\Desktop\\代谢组\\LSMvsHSM FC1.5\\03.Groups_Statistical_Analysis\\LSM_vs_HSM\\oplsda_score.csv",
  header = TRUE,
  check.names = FALSE
)
# 你的文件前三列分别是：
# 样本名称、Score (t1)、OrthoScore (to1)
colnames(score)[1:3] <- c(
  "Sample",
  "t1",
  "to1"
)
# ============================================================
# 2. 根据样本名称生成分组
# 注意：必须先判断LSMC，再判断LSM
# ============================================================
score <- score %>%
  mutate(
    Group = case_when(
      grepl("^HSM", Sample)  ~ "HSM",
      grepl("^LSMC", Sample) ~ "LSMC",
      grepl("^LSM", Sample)  ~ "LSM",
      TRUE                   ~ NA_character_
    )
  ) %>%
  filter(!is.na(Group))

score$Group <- factor(
  score$Group,
  levels = c("HSM", "LSM", "LSMC")
)
print(score)
# ============================================================
# 3. 设置与参考图相近的颜色
# ============================================================
group_colors <- c(
  HSM  = "#D32F2F",  # 橙红色
  LSM  = "#29B6F6",  # 蓝色
  LSMC = "#66C2A5"   # 青绿色
)
# ============================================================
# 4. 自动计算对称坐标范围
# ============================================================
x_limit <- ceiling(
  max(abs(score$t1), na.rm = TRUE) * 1.20 / 5
) * 10
y_limit <- ceiling(
  max(abs(score$to1), na.rm = TRUE) * 1.20 / 5
) * 10
# ============================================================
# 5. 绘制OPLS-DA得分图
# ============================================================
p <- ggplot(
  score,
  aes(
    x = t1,
    y = to1,
    color = Group,
    fill = Group
  )
) +# 半透明95%置信椭圆
stat_ellipse(
  aes(group = Group),
  geom = "polygon",
  type = "norm",
  level = 0.95,
  alpha = 0.22,
  linewidth = 0,
  show.legend = FALSE
) +# 椭圆轮廓线
  stat_ellipse(
    aes(group = Group),
    type = "norm",
    level = 0.95,
    linewidth = 0.8,
    show.legend = FALSE
  ) +# 横纵坐标零点虚线
# ----------------------------------------------------------
geom_hline(
  yintercept = 0,
  linetype = "dotted",
  linewidth = 0.55,
  color = "grey45"
) +
  geom_vline(
    xintercept = 0,
    linetype = "dotted",
    linewidth = 0.55,
    color = "grey45"
  ) +# 样本点
geom_point(
  shape = 21,
  size = 1.6,
  stroke = 0.7,
  alpha = 0.95
) +
# 样本标签
geom_label_repel(
  aes(
    label = Sample,
    color = Group
  ),
  fill = alpha("white", 0.10),
  size = 2.6,
  fontface = "plain",
  label.size = 0.18,
  label.r = grid::unit(0.08, "lines"),
  box.padding = 0.20,
  point.padding = 0.15,
  min.segment.length = 0,
  segment.color = "grey55",
  segment.linewidth = 0.25,
  max.overlaps = Inf,
  seed = 123,
  show.legend = FALSE
) +
# 分组颜色
scale_color_manual(
  values = group_colors,
  name = "Group"
) +
  scale_fill_manual(
    values = group_colors,
    name = "Group"
  ) +
# 坐标刻度
# ----------------------------------------------------------
scale_x_continuous(
  breaks = pretty_breaks(n = 5),
  expand = expansion(mult = 0)
) +
  
  scale_y_continuous(
    breaks = pretty_breaks(n = 5),
    expand = expansion(mult = 0)
  ) +
  
  # 保证横纵坐标单位长度一致
  coord_fixed(
    ratio = 1,
    xlim = c(-x_limit, x_limit),
    ylim = c(-y_limit, y_limit),
    clip = "off"
  ) +
  
  # ----------------------------------------------------------
# 标题和坐标名称
# ----------------------------------------------------------
labs(
  title = "Scores Plot",
  x = expression(
    t[1] ~ "(predictive component)"
  ),
  y = expression(
    to[1] ~ "(orthogonal component)"
  )
) +
  
  # ----------------------------------------------------------
# 主题设置
# ----------------------------------------------------------
theme_bw(
  base_size = 10,
  base_family = "serif"
) +
  theme(
    # 删除默认网格线
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    # 绘图区完整边框
    panel.border = element_rect(
      color = "grey30",
      fill = NA,
      linewidth = 0.6
    ),
    # 标题
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 16,
      margin = margin(b = 8)
    ),
    # 坐标轴标题
    axis.title.x = element_text(
      size = 15,
      margin = margin(t = 7)
    ),
    axis.title.y = element_text(
      size = 15,
      margin = margin(r = 7)
    ),
    # 坐标刻度文字
    axis.text = element_text(
      size = 14,
      color = "black"
    ),
    axis.ticks = element_line(
      color = "black",
      linewidth = 0.4
    ),
    # 图例放右侧
    legend.position = "right",
    legend.title = element_text(
      face = "bold",
      size = 12
    ),
    legend.text = element_text(
      size = 10
    ),
    # 图例外框
    legend.background = element_rect(
      fill = "white",
      color = "grey30",
      linewidth = 0.6
    ),
    legend.key = element_blank(),
    legend.margin = margin(
      t = 4,
      r = 5,
      b = 4,
      l = 5
    ),
    plot.margin = margin(
      t = 8,
      r = 8,
      b = 8,
      l = 8
    )
  ) +
  # 图例只显示圆形点
  guides(
    fill = guide_legend(
      override.aes = list(
        shape = 21,
        size = 4,
        alpha = 1,
        color = "grey35"
      )
    ),
    color = "none"
  );p


ggsave("LSMvsHSM.pdf",p,width = 6,height = 6)

###################第二张图###################################################

rm(list = ls())
# ============================================================
# 1. 读取OPLS-DA得分数据
# ============================================================
score2 <- read.csv(
  "D:\\Desktop\\代谢组\\LSMC VS LSM FC1.5\\03.Groups_Statistical_Analysis\\LSMC_vs_LSM\\oplsda_score.csv",
  header = TRUE,
  check.names = FALSE
)
# 你的文件前三列分别是：
# 样本名称、Score (t1)、OrthoScore (to1)
colnames(score2)[1:3] <- c(
  "Sample",
  "t1",
  "to1"
)
# ============================================================
# 2. 根据样本名称生成分组
# 注意：必须先判断LSMC，再判断LSM
# ============================================================
score2 <- score2 %>%
  mutate(
    Group = case_when(
      grepl("^HSM", Sample)  ~ "HSM",
      grepl("^LSMC", Sample) ~ "LSMC",
      grepl("^LSM", Sample)  ~ "LSM",
      TRUE                   ~ NA_character_
    )
  ) %>%
  filter(!is.na(Group))

score2$Group <- factor(
  score2$Group,
  levels = c("HSM", "LSM", "LSMC")
)
print(score2)
# ============================================================
# 3. 设置与参考图相近的颜色
# ============================================================
group_colors <- c(
  HSM  = "#D32F2F",  # 橙红色
  LSM  = "#29B6F6",  # 蓝色
  LSMC = "#66C2A5"   # 青绿色
)
# ============================================================
# 4. 自动计算对称坐标范围
# ============================================================
x_limit <- ceiling(
  max(abs(score2$t1), na.rm = TRUE) * 1.20 / 5
) * 12
y_limit <- ceiling(
  max(abs(score2$to1), na.rm = TRUE) * 1.20 / 5
) * 12
# ============================================================
# 5. 绘制OPLS-DA得分图
# ============================================================
q <- ggplot(
  score2,
  aes(
    x = t1,
    y = to1,
    color = Group,
    fill = Group
  )
) +# 半透明95%置信椭圆
  stat_ellipse(
    aes(group = Group),
    geom = "polygon",
    type = "norm",
    level = 0.95,
    alpha = 0.22,
    linewidth = 0,
    show.legend = FALSE
  ) +# 椭圆轮廓线
  stat_ellipse(
    aes(group = Group),
    type = "norm",
    level = 0.95,
    linewidth = 0.8,
    show.legend = FALSE
  ) +# 横纵坐标零点虚线
  # ----------------------------------------------------------
geom_hline(
  yintercept = 0,
  linetype = "dotted",
  linewidth = 0.55,
  color = "grey45"
) +
  geom_vline(
    xintercept = 0,
    linetype = "dotted",
    linewidth = 0.55,
    color = "grey45"
  ) +# 样本点
  geom_point(
    shape = 21,
    size = 1.6,
    stroke = 0.7,
    alpha = 0.95
  ) +
  # 样本标签
  geom_label_repel(
    aes(
      label = Sample,
      color = Group
    ),
    fill = alpha("white", 0.10),
    size = 2.6,
    fontface = "plain",
    label.size = 0.18,
    label.r = grid::unit(0.08, "lines"),
    box.padding = 0.20,
    point.padding = 0.15,
    min.segment.length = 0,
    segment.color = "grey55",
    segment.linewidth = 0.25,
    max.overlaps = Inf,
    seed = 123,
    show.legend = FALSE
  ) +
  # 分组颜色
  scale_color_manual(
    values = group_colors,
    name = "Group"
  ) +
  scale_fill_manual(
    values = group_colors,
    name = "Group"
  ) +
  # 坐标刻度
  # ----------------------------------------------------------
scale_x_continuous(
  breaks = pretty_breaks(n = 5),
  expand = expansion(mult = 0)
) +
  
  scale_y_continuous(
    breaks = pretty_breaks(n = 5),
    expand = expansion(mult = 0)
  ) +
  
  # 保证横纵坐标单位长度一致
  coord_fixed(
    ratio = 1,
    xlim = c(-x_limit, x_limit),
    ylim = c(-y_limit, y_limit),
    clip = "off"
  ) +
  
  # ----------------------------------------------------------
# 标题和坐标名称
# ----------------------------------------------------------
labs(
  title = "Scores Plot",
  x = expression(
    t[1] ~ "(predictive component)"
  ),
  y = expression(
    to[1] ~ "(orthogonal component)"
  )
) +
  
  # ----------------------------------------------------------
# 主题设置
# ----------------------------------------------------------
theme_bw(
  base_size = 10,
  base_family = "serif"
) +
  theme(
    # 删除默认网格线
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    # 绘图区完整边框
    panel.border = element_rect(
      color = "grey30",
      fill = NA,
      linewidth = 0.6
    ),
    # 标题
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 16,
      margin = margin(b = 8)
    ),
    # 坐标轴标题
    axis.title.x = element_text(
      size = 15,
      margin = margin(t = 7)
    ),
    axis.title.y = element_text(
      size = 15,
      margin = margin(r = 7)
    ),
    # 坐标刻度文字
    axis.text = element_text(
      size = 14,
      color = "black"
    ),
    axis.ticks = element_line(
      color = "black",
      linewidth = 0.4
    ),
    # 图例放右侧
    legend.position = "right",
    legend.title = element_text(
      face = "bold",
      size = 12
    ),
    legend.text = element_text(
      size = 10
    ),
    # 图例外框
    legend.background = element_rect(
      fill = "white",
      color = "grey30",
      linewidth = 0.6
    ),
    legend.key = element_blank(),
    legend.margin = margin(
      t = 4,
      r = 5,
      b = 4,
      l = 5
    ),
    plot.margin = margin(
      t = 8,
      r = 8,
      b = 8,
      l = 8
    )
  ) +
  # 图例只显示圆形点
  guides(
    fill = guide_legend(
      override.aes = list(
        shape = 21,
        size = 4,
        alpha = 1,
        color = "grey35"
      )
    ),
    color = "none"
  );q

ggsave("LSMCvsLSM.pdf",q,width = 6,height = 6)
