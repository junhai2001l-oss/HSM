rm(list = ls())

library(readxl)
library(dplyr)
library(ggplot2)
library(ggrepel)
library(stringr)

# ============================================================
# 1. 阈值
# ============================================================
fc_cut  <- 1.2
p_cut   <- 0.05
vip_cut <- 1
log2_cut <- log2(fc_cut)
# ============================================================
# 2. 读取两张完整代谢物表
# ============================================================
cmp1 <- read_excel(
  "D:/Desktop/代谢组/LSMvsHSM FC1.5/04.DiffMetaboAnalysis/LSM_vs_HSM.all.xlsx"
) %>%
  transmute(
    Compound_ID,
    Name,
    ChineseName,
    Level,
    ClassI,
    ClassII,
    ClassIII,
    log2_LSM_HSM = `log2(LSM/HSM)`,
    P1   = Pvalue,
    FDR1 = FDR,
    VIP1 = VIP)

cmp2 <- read_excel(
  "D:/Desktop/代谢组/LSMC VS LSM FC1.5/04.DiffMetaboAnalysis/LSMC_vs_LSM.all.xlsx"
) %>%
  transmute(
    Compound_ID,
    log2_LSMC_LSM = `log2(LSMC/LSM)`,
    P2   = Pvalue,
    FDR2 = FDR,
    VIP2 = VIP)
# ============================================================
# 3. 根据Compound_ID合并两次比较
# ============================================================
dat_q <- inner_join(
  cmp1,
  cmp2,
  by = "Compound_ID"
) %>%
  mutate(# LSM vs HSM是否达到差异筛选标准
    Sig1 =
      VIP1 > vip_cut &
      P1 < p_cut &
      abs(log2_LSM_HSM) >= log2_cut,
    # LSMC vs LSM是否达到差异筛选标准
    Sig2 =
      VIP2 > vip_cut &
      P2 < p_cut &
      abs(log2_LSMC_LSM) >= log2_cut,
    # 两次比较均达到差异标准
    BothSig = Sig1 & Sig2,
    # 两次变化方向相反
    Opposite =
      BothSig &
      log2_LSM_HSM * log2_LSMC_LSM < 0,
    # LSMC相对HSM的最终变化
    # log2(LSMC/HSM) =
    # log2(LSM/HSM) + log2(LSMC/LSM)
    log2_LSMC_HSM =
      log2_LSM_HSM + log2_LSMC_LSM,
    # 严格意义上向HSM靠近
    TowardHSM =
      Opposite &
      abs(log2_LSMC_HSM) < abs(log2_LSM_HSM),
    # 回调指数
    RecoveryIndex = if_else(
      Opposite,
      -log2_LSMC_LSM / log2_LSM_HSM,
      NA_real_),
    # MG识别
    IsMG =
      str_detect(Name, "^MG\\(") |
      ClassIII == "Monoradylglycerols",
    # 图中点的分类
    PlotGroup = case_when(
      Opposite & IsMG ~
        "Opposite MG",
      Opposite ~
        "Other opposite metabolite",
      BothSig ~
        "Same-direction metabolite",
      TRUE ~
        "Other metabolite"))

dat_q$PlotGroup <- factor(
  dat_q$PlotGroup,
  levels = c(
    "Other metabolite",
    "Same-direction metabolite",
    "Other opposite metabolite",
    "Opposite MG"))

label_map <- c(
  "MG(0:0/18:1(11Z)/0:0)" ="MG(18:1)",
  "MG(0:0/18:0/0:0)" ="MG(18:0)",
  "MG(16:1(9Z)/0:0/0:0)" ="MG(16:1)",
  "MG(0:0/20:3(5Z,8Z,11Z)/0:0)" ="MG(20:3)",
  "DG(18:3(9,11,15)-OH(13)/i-20:0/0:0)" ="DG(18:3-OH/i-20:0)",
  "cis-11-Eicosenoic acid" ="C20:1",
  "cis-11,14-Eicosadienoic acid" ="C20:2",
  "cis-4,7,10,13,16-Docosapentaenoic acid" ="C22:5",
  "LysoPC(18:1(9Z)/0:0)" ="LysoPC(18:1)",
  "LysoPE(0:0/20:4(8Z,11Z,14Z,17Z))" ="LysoPE(20:4)",
  "1-Hexadecyl Lysophosphatidic Acid" ="Hexadecyl-LPA",
  "3-Oxo-4,6-choladien-24-oic acid" ="3-Oxo bile acid",
  "2-Methoxyoctadecanoic acid" ="2-Methoxy-C18:0",
  "2-hydroxystearate" ="2-OH-C18:0",
  "Tetranor-PGD1" ="Tetranor-PGD1",
  "Brassicasterol",
  "2-hydroxypentadecanoic acid",
  "Methyl tridecanoate",
  "Pentadecanal",
  "Glycidyl stearate")

dat_q <- dat_q %>%
  mutate(
    ShortLabel = coalesce(
      unname(label_map[Name]),
      str_trunc(Name, width = 28)))

# 回调型MG
label_mg <- dat_q %>%
  filter(
    Opposite,
    IsMG)

# 其余回调型脂质
label_lipid <- dat_q %>%
  filter(
    Opposite,
    ClassI == "Lipids and lipid-like molecules",
    !IsMG)
axis_lim <- 4
p_quad <- ggplot(
  dat_q,
  aes(
    x = log2_LSM_HSM,
    y = log2_LSMC_LSM)) +
  # 所有代谢物
  geom_point(
    aes(
      colour = PlotGroup,
      shape = PlotGroup),
    alpha = 0.70,
    size = 2.6) +
  # 横纵坐标零线：划分四象限
  geom_vline(
    xintercept = 0,
    linewidth = 0.6) +
  geom_hline(
    yintercept = 0,
    linewidth = 0.6) +
  # FC=1.2阈值线
  geom_vline(
    xintercept = c(
      -log2_cut,
      log2_cut),
    linetype = 2,
    linewidth = 0.5) +
  geom_hline(
    yintercept = c(
      -log2_cut,
      log2_cut),
    linetype = 2,
    linewidth = 0.5) +
  # y=-x表示LSMC完全回到HSM水平
  geom_abline(
    slope = -1,
    intercept = 0,
    linetype = 3,
    linewidth = 0.7) +
  # 标注MG，字体更大、更粗
  geom_text_repel(
    data = label_mg,
    aes(label = ShortLabel),
    size = 4.2,
    fontface = "bold",
    max.overlaps = Inf,
    max.time = 30,
    max.iter = 200000,
    force = 2.5,
    force_pull = 0.2,
    box.padding = 0.55,
    point.padding = 0.35,
    min.segment.length = 0,
    segment.size = 0.35,
    seed = 123) +
  # 标注其他方向相反的脂质
  geom_text_repel(
    data = label_lipid,
    aes(label = ShortLabel),
    size = 3.2,
    max.overlaps = Inf,
    max.time = 30,
    max.iter = 200000,
    force = 2,
    force_pull = 0.15,
    box.padding = 0.45,
    point.padding = 0.3,
    min.segment.length = 0,
    segment.size = 0.25,
    seed = 123) +
  scale_colour_manual(
    values = c(
      "Other metabolite" = "grey80",
      "Same-direction metabolite" = "#E69F00",
      "Other opposite metabolite" = "#30DFF3",
      "Opposite MG" = "#FF2121")) +
  scale_shape_manual(
    values = c(
      "Other metabolite" = 16,
      "Same-direction metabolite" = 17,
      "Other opposite metabolite" = 16,
      "Opposite MG" = 15)) +
  labs(
    title = "Dual-comparison log2FC quadrant plot",
    x = expression(
      log[2](LSM/HSM)),
    y = expression(
      log[2](LSMC/LSM)),
    colour = NULL,
    shape = NULL) +
  # 横纵坐标采用相同比例
  # 这样y=-x才是真正的45度线
  coord_fixed(
    ratio = 1,
    xlim = c(-axis_lim, axis_lim),
    ylim = c(-axis_lim, axis_lim),
    clip = "off") +
  theme_classic(
    base_size = 13) +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 18),
    axis.title.x = element_text(
      size = 17,
      face = "bold"),
    axis.title.y = element_text(
      size = 17,
      face = "bold"),
    axis.text.x = element_text(
      size = 13),
    axis.text.y = element_text(
      size = 13),
    legend.position = "inside",
    legend.position.inside = c(0.98, 0.98),
    legend.justification = c(1, 1),
    legend.background = element_blank(),
    legend.key = element_blank(),
    plot.margin = margin(
      t = 10,
      r = 70,
      b = 10,
      l = 20));p_quad

#ggsave("四象限图.pdf", p_quad, width = 8, height = 8)
