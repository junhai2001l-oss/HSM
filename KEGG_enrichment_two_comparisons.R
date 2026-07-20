rm(list = ls())

library(readxl)
library(dplyr)
library(tidyr)
library(purrr)
library(stringr)
library(ggplot2)
library(patchwork)
library(scales)

# ============================================================
# 1. Parameters
# ============================================================

fc_cut  <- 1.2
p_cut   <- 0.05
vip_cut <- 1
log2_cut <- log2(fc_cut)

top_n <- 20
min_hit <- 2   # Main-text figure: exclude pathways supported by only one metabolite

# ============================================================
# 2. Read KEGG pathway names
# The official KEGG REST list is downloaded automatically.
# A local file can also be used:
# pathway_table <- read.delim("kegg_pathway_list.tsv")
# ============================================================

pathway_table <- read.delim(
  "https://rest.kegg.jp/list/pathway",
  header = FALSE,
  sep = "\t",
  quote = "",
  stringsAsFactors = FALSE
) %>%
  transmute(
    MapID = str_remove(V1, "^path:"),
    Pathway = str_remove(V2, "\\s+-\\s+.*$")
  )

# ============================================================
# 3. Read and standardize the two comparisons
# ============================================================

prepare_comparison <- function(file, log2_col) {

  read_excel(file) %>%
    transmute(
      Compound_ID,
      Name,
      KEGG_ID,
      KEGG_MapID,
      log2FC = .data[[log2_col]],
      Pvalue_metabolite = Pvalue,
      VIP
    ) %>%
    mutate(
      Significant =
        VIP > vip_cut &
        Pvalue_metabolite < p_cut &
        abs(log2FC) >= log2_cut,

      KEGG_ID = na_if(KEGG_ID, "_"),
      KEGG_MapID = na_if(KEGG_MapID, "_")
    )
}

cmp1 <- prepare_comparison(
  "D:/Desktop/代谢组/LSMvsHSM FC1.5/04.DiffMetaboAnalysis/LSM_vs_HSM.all.xlsx",
  "log2(LSM/HSM)"
)

cmp2 <- prepare_comparison(
  "D:/Desktop/代谢组/LSMC VS LSM FC1.5/04.DiffMetaboAnalysis/LSMC_vs_LSM.all.xlsx",
  "log2(LSMC/LSM)"
)

# ============================================================
# 4. Fisher KEGG over-representation analysis
#
# Important:
# - Unit of analysis: unique KEGG compound ID.
# - Background: all detected compounds successfully mapped to KEGG pathways.
# - Foreground: candidate differential compounds successfully mapped to KEGG.
# ============================================================

kegg_enrichment <- function(data) {

  mapped <- data %>%
    filter(
      !is.na(KEGG_ID),
      !is.na(KEGG_MapID),
      KEGG_MapID != ""
    ) %>%
    separate_rows(
      KEGG_MapID,
      sep = ";"
    ) %>%
    mutate(
      KEGG_MapID = str_trim(KEGG_MapID)
    ) %>%
    distinct(
      KEGG_ID,
      KEGG_MapID,
      .keep_all = TRUE
    )

  background_ids <- unique(mapped$KEGG_ID)

  foreground_ids <- mapped %>%
    filter(Significant) %>%
    pull(KEGG_ID) %>%
    unique()

  N <- length(background_ids)
  n <- length(foreground_ids)

  pathway_background <- mapped %>%
    distinct(KEGG_MapID, KEGG_ID) %>%
    count(
      KEGG_MapID,
      name = "PathwayCount"
    )

  pathway_foreground <- mapped %>%
    filter(KEGG_ID %in% foreground_ids) %>%
    group_by(KEGG_MapID) %>%
    summarise(
      Number = n_distinct(KEGG_ID),

      UpCount = n_distinct(
        KEGG_ID[log2FC > 0]
      ),

      DownCount = n_distinct(
        KEGG_ID[log2FC < 0]
      ),

      HitKEGG_IDs = paste(
        sort(unique(KEGG_ID)),
        collapse = ";"
      ),

      .groups = "drop"
    )

  pathway_foreground %>%
    left_join(
      pathway_background,
      by = "KEGG_MapID"
    ) %>%
    rowwise() %>%
    mutate(
      b = n - Number,
      c = PathwayCount - Number,
      d = N - Number - b - c,

      Pvalue = fisher.test(
        matrix(
          c(Number, b, c, d),
          nrow = 2,
          byrow = TRUE
        ),
        alternative = "greater"
      )$p.value,

      OddsRatio = fisher.test(
        matrix(
          c(Number, b, c, d),
          nrow = 2,
          byrow = TRUE
        ),
        alternative = "greater"
      )$estimate[[1]],

      RichFactor = Number / PathwayCount,

      ForegroundTotal = n,
      BackgroundTotal = N
    ) %>%
    ungroup() %>%
    mutate(
      FDR = p.adjust(
        Pvalue,
        method = "BH"
      ),

      minusLog10P =
        -log10(
          pmax(Pvalue, 1e-300)
        )
    ) %>%
    left_join(
      pathway_table,
      by = c(
        "KEGG_MapID" = "MapID"
      )
    ) %>%
    rename(
      MapID = KEGG_MapID
    ) %>%
    arrange(
      Pvalue,
      desc(RichFactor)
    )
}

enrich_lsm <- kegg_enrichment(cmp1)
enrich_lsmc <- kegg_enrichment(cmp2)

# write.csv(
#   enrich_lsm,
#   "KEGG_enrichment_LSM_vs_HSM_results.csv",
#   row.names = FALSE
# )

# write.csv(
#   enrich_lsmc,
#   "KEGG_enrichment_LSMC_vs_LSM_results.csv",
#   row.names = FALSE
# )

# ============================================================
# 5. Bubble plot function
# ============================================================
plot_kegg <- function(
    result,
    comparison_title,
    top_n = 20,
    min_hit = 1,
    exclude_pathways = NULL
  ) {
    
    plot_data <- result %>%
      filter(
        Number >= min_hit,
        !is.na(Pathway),
        !Pathway %in% exclude_pathways
      ) %>%
      arrange(
        Pvalue,
        desc(RichFactor)
      ) %>%
      slice_head(
        n = top_n
      ) %>%
      mutate(
        Pathway = factor(
          Pathway,
          levels = rev(Pathway)
        ))
  mapped_fg <- unique(
    plot_data$ForegroundTotal)
  mapped_bg <- unique(
    plot_data$BackgroundTotal)
  ggplot(
    plot_data,
    aes(
      x = RichFactor,
      y = Pathway)) +
    # 气泡：
    # 大小代表命中代谢物数量
    # 颜色直接代表原始P值
    geom_point(
      aes(
        size = Number,
        colour = Pvalue),
      alpha = 0.95) +
    # 点大小
    scale_size_continuous(
      name = "Number",
      range = c(2.5, 9),
      breaks = pretty_breaks(n = 5)) +
    # P值越小越红，越大越蓝
    scale_colour_gradientn(
      name = "Pvalue",
      colours = c(
        "#FF0000",   # 小P值：红色
        "#FFA500",   # 橙色
        "#FFD700",   # 黄色
        "#2CA02C",   # 绿色
        "#5679C8"    # 大P值：蓝色
        ),
      values = scales::rescale(
        c(
          0,
          0.25,
          0.50,
          0.75,
          1)),
      limits = c(0, 1),
      breaks = c(
        0.25,
        0.50,
        0.75),
      labels = c(
        "0.25",
        "0.50",
        "0.75"),
      oob = scales::squish
    ) +
      # Rich factor固定显示到0.5
    scale_x_continuous(
      breaks = seq(
        0.1,
        0.5,
        0.1),
      expand = expansion(
        mult = c(0.02, 0.02)
      )) +
    coord_cartesian(
      xlim = c(0, 0.5),
      clip = "off"
    ) +
    labs(
      title = comparison_title,
      subtitle = paste0(
        "KEGG-mapped foreground/background: ",
        mapped_fg,
        "/",
        mapped_bg,
        "; pathways shown require ≥",
        min_hit,
        " hit"),
      x = "Rich factor",
      y = "Term"
    ) +
    theme_bw(
      base_size = 11
    ) +
    theme(
      # 标题
      plot.title = element_text(
        hjust = 0.5,
        face = "bold",
        size = 20,
        family = "serif",
        margin = margin(
          b = 6)),
      # 不显示副标题时可改成 element_blank()
      plot.subtitle = element_text(
        hjust = 0.5,
        size = 9,
        margin = margin(
          b = 8
        )),
      # 坐标轴标题
      axis.title.x = element_text(
        face = "bold",
        size = 16,
        family = "serif",
        margin = margin(
          t = 8
        )),
      axis.title.y = element_text(
        face = "bold",
        size = 16,
        family = "serif",
        margin = margin(
          r = 8)),
      # 坐标刻度文字
      axis.text.x = element_text(
        colour = "black",
        size = 14,
        face = "bold"),
      axis.text.y = element_text(
        colour = "black",
        size = 9),
      # 横向和纵向主网格线
      panel.grid.major = element_line(
        colour = "#D9D9D9",
        linewidth = 0.55,
        linetype = "dashed"),
      # 不显示细小次网格线
      panel.grid.minor = element_blank(),
      # 外边框，接近示例中的深蓝色
      panel.border = element_rect(
        colour = "#173B78",
        fill = NA,
        linewidth = 0.8),
      # 图例
      legend.position = "right",
      legend.title = element_text(
        face = "bold",
        size = 14,
        family = "serif"),
      legend.text = element_text(
        size = 9),
      legend.key = element_blank(),
      # 边距
      plot.margin = margin(
        t = 10,
        r = 12,
        b = 10,
        l = 10))
    }

p1 <- plot_kegg(
  enrich_lsm,
  "LSM vs HSM KEGG enrichment",
  top_n,
  min_hit
);p1

p2 <- plot_kegg(
  enrich_lsmc,
  "LSMC vs LSM KEGG enrichment",
  top_n = 20,
  min_hit = 2,
  exclude_pathways = "Insect hormone biosynthesis"
);p2


ggsave(
  "LSM vs HSM KEGG enrichment.pdf",
  p1,
  width = 8,
  height = 6,
  units = "in",
  bg = "white"
)
ggsave(
  "LSMC vs LSM KEGG enrichment.pdf",
  p2,
  width = 8,
  height = 6,
  units = "in",
  bg = "white"
)

