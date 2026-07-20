rm(list = ls())
library(tidyverse)
setwd("D:\\Desktop\\16s\\25年低蛋白项目\\16s\\\第三次-用这个")
## 1. 读入 OTU 表
otu <- read_tsv("otu.txt")

## 2. 提取属名（g__ 字段）
get_genus <- function(tax){
  g_sub <- str_extract(tax, "g__[^;]+")
  if(is.na(g_sub)) return("Unclassified")
  str_remove(g_sub, "g__")
}
otu$genus <- map_chr(otu$taxonomy, get_genus)

## 3. 去掉 taxonomy 列，按 genus 汇总
otu_counts <- otu %>% 
  select(-taxonomy) %>% 
  group_by(genus) %>% 
  summarise(across(where(is.numeric), sum), .groups = "drop")
#write.csv(otu_counts, "genus.csv")
## 4. 总丰度前 10 的属
top10 <- otu_counts %>% 
  mutate(total = rowSums(select(., -genus))) %>% 
  arrange(desc(total)) %>% 
  head(10) %>% 
  pull(genus)

## 5. 只保留前 10 属，其余合并为 "Others"
plot_df <- otu_counts %>% 
  mutate(genus = if_else(genus %in% top10, genus, "Others")) %>% 
  group_by(genus) %>% 
  summarise(across(everything(), sum), .groups = "drop")

## 6. 长格式 + 相对丰度
plot_long <- plot_df %>% 
  pivot_longer(-genus, names_to = "sample", values_to = "count") %>% 
  group_by(sample) %>% 
  mutate(rel = count / sum(count) * 100)
#write.csv(plot_long, "relative_abundance_long.csv", row.names = FALSE)

## 7. 堆积柱状图
ggplot(plot_long, aes(x = factor(sample, levels = unique(sample)),
                      y = rel,
                      fill = genus)) +
  geom_col(width = 0.7, color = "white", size = 0.2) +
  labs(x = NULL,
       y = "Relative abundance (%)",
       title = "Top 10 genera (stacked bar)") +
  scale_fill_brewer(palette = "Paired") +
  theme_minimal(base_size = 14) +
  theme(legend.text = element_text(size = 10),
        axis.text.x = element_text(angle = 45, hjust = 1))

ggsave("top10_genus_stack.pdf", width = 8, height = 5, dpi = 300)

###############各自的Top10##################################
library(tidyverse)
rm(list = ls())
## 0. 读入 + 提属（NA/空 → "Others"）
otu <- read_tsv("otu.txt")
otu$genus <- map_chr(otu$taxonomy, ~
                       str_remove(str_extract(ifelse(is.na(.x) || .x == "", "Others", .x), "g__[^;]+") %||% "Others", "g__"))

## 1. 样本列分组
C_cols  <- c("C1","C2","C3","C4","C5","C6","C7","C8")
LP_cols <- c("LP1","LP2","LP3","LP4","LP5","LP6","LP7","LP8")
LPU_cols <- c("LPU1","LPU2","LPU3","LPU4","LPU5","LPU6","LPU7","LPU8")

## 2. 合并全部样本 → 总 Top10 属
total_df <- otu %>% group_by(genus) %>% summarise(count = sum(across(c(all_of(C_cols), all_of(LP_cols),all_of(LPU_cols)))), .groups = "drop")
top10    <- total_df %>% filter(genus != "Others") %>% arrange(desc(count)) %>% head(10) %>% pull(genus)

## 3. 函数：对任意样本列返回 "Top10 + Others" 长表
make_df <- function(cols, grp){
  otu %>% group_by(genus) %>%
    summarise(count = sum(across(all_of(cols))), .groups = "drop") %>%
    mutate(genus = if_else(genus %in% top10, genus, "Others")) %>%
    group_by(genus) %>% summarise(count = sum(count), .groups = "drop") %>%
    mutate(rel = count / sum(count) * 100,
           group = grp)
}

## 4. 分别算 I / IW 相对丰度
plot_df <- bind_rows(make_df(C_cols, "C"), make_df(LP_cols, "LP"),make_df(LPU_cols, "LPU"))
## 把 Others 放最后（底层）
plot_df$genus <- factor(plot_df$genus,
                        levels = c(setdiff(unique(plot_df$genus), "Others"), "Others"))
## 5. 一张图，两根并排堆积柱
my_cols <- c("#87CEEB","#ffdb00","#FF1493","#e95f5c","#FF7F00","#4DAF4A","#984EA3","#548B54","#5cc3e8","#e95f5c","#8B814C")
p <- ggplot(plot_df,
            aes(x = group, y = rel, fill = genus)) +
  geom_col(width = 0.6, color = "white", size = 0.2) +
  scale_y_continuous(expand = c(0, 0)) +
  scale_fill_manual(values = my_cols) +
  labs(title = "Top 10 genus level",
       x = NULL, y = "Relative abundance (%)") +
  theme_minimal(base_size = 18) +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(color = "grey80", size = 0.2),
    panel.border       = element_blank(),
    axis.line          = element_line(color = "black", size = 0.5),
    axis.ticks.length  = unit(0, "pt"),
    axis.text.y        = element_text(margin = margin(r = 0.2, unit = "cm"), face = "bold"),  # Y轴数字加粗
    axis.text.x        = element_text(face = "bold"),                                       # X轴数字加粗
    axis.title.y       = element_text(face = "bold")                                        # Y轴标题加粗
  );p
ggsave("I_vs_IW_genus.pdf",p, width = 6, height = 6, dpi = 300)

###############门水平各自的Top10##################################
library(tidyverse)
rm(list = ls())
## 0. 读入 + 提门（NA/空 → "Others"）
otu <- read_tsv("otu.txt")
otu$phylum <- map_chr(otu$taxonomy, ~
                        str_remove(str_extract(ifelse(is.na(.x) || .x == "", "Others", .x), "p__[^;]+") %||% "Others", "p__"))

## 1. 样本列分组
C_cols  <- c("C1","C2","C3","C4","C5","C6","C7","C8")
LP_cols <- c("LP1","LP2","LP3","LP4","LP5","LP6","LP7","LP8")
LPU_cols <- c("LPU1","LPU2","LPU3","LPU4","LPU5","LPU6","LPU7","LPU8")

## 2. 合并全部样本 → 总 Top10 门
total_df <- otu %>% group_by(phylum) %>% summarise(count = sum(across(c(all_of(C_cols), all_of(LP_cols),all_of(LPU_cols)))), .groups = "drop")
top10    <- total_df %>% filter(phylum != "Others") %>% arrange(desc(count)) %>% head(10) %>% pull(phylum)

## 3. 函数：返回 "Top10 + Others" 长表
make_df <- function(cols, grp){
  otu %>% group_by(phylum) %>%
    summarise(count = sum(across(all_of(cols))), .groups = "drop") %>%
    mutate(phylum = if_else(phylum %in% top10, phylum, "Others")) %>%
    group_by(phylum) %>% summarise(count = sum(count), .groups = "drop") %>%
    mutate(rel = count / sum(count) * 100,
           group = grp)
}

## 4. 分别算 I / IW 相对丰度
plot_df <- bind_rows(make_df(C_cols, "C"), make_df(LP_cols, "LP"),make_df(LPU_cols, "LPU"))

# 转换为宽格式，方便查看每个组中各门的相对丰度
rel_abundance_wide <- plot_df %>%
  select(phylum, group, rel) %>%
  pivot_wider(names_from = group, values_from = rel)


## 5. Others 放最底层 + 因子收紧
plot_df$phylum <- factor(plot_df$phylum,
                         levels = c(setdiff(unique(plot_df$phylum), "Others"), "Others"))

## 6. 柔和自选色（循环用）
my_cols <- c("#7FFFD4","#ffdb00","#FF1493","#e95f5c",
             "#FF7F00","#4DAF4A","#984EA3","#548B54","#5cc3e8",
             "#00868B","#8B814C")

## 7. 画图（无网格，坐标轴加粗）
p_phy <- ggplot(plot_df,
                aes(x = group, y = rel, fill = phylum)) +
  geom_col(width = 0.6, color = "white", size = 0.2) +
  scale_y_continuous(expand = c(0, 0)) +
  scale_fill_manual(values = my_cols) +
  labs(title = "Top 10 phylum level ",
       x = NULL, y = "Relative abundance (%)") +
  theme_minimal(base_size = 18) +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(color = "grey80", size = 0.2),
    panel.border       = element_blank(),
    axis.line          = element_line(color = "black", size = 0.5),
    axis.ticks.length  = unit(0, "pt"),
    axis.text.y        = element_text(margin = margin(r = 0.2, unit = "cm"), face = "bold"),
    axis.text.x        = element_text(face = "bold"),
    axis.title.y       = element_text(face = "bold")
  );p_phy
ggsave("I_vs_IW_phylum.pdf", width = 6, height = 6, dpi = 300)

#剔除掉Bacillota_A这个门，再画top10
library(tidyverse)
rm(list = ls())
## 0. 读入 + 提门（NA/空 → "Others"）
otu <- read_tsv("otu.txt")
otu$phylum <- map_chr(otu$taxonomy, ~
                        str_remove(str_extract(ifelse(is.na(.x) || .x == "", "Others", .x), "p__[^;]+") %||% "Others", "p__"))

## 0.5 直接剔除 Bacillota_A
otu <- otu %>% filter(phylum != "Bacillota_A")

## 1. 样本列分组
C_cols  <- c("C1","C2","C3","C4","C5","C6","C7","C8")
LP_cols <- c("LP1","LP2","LP3","LP4","LP5","LP6","LP7","LP8")
LPU_cols <- c("LPU1","LPU2","LPU3","LPU4","LPU5","LPU6","LPU7","LPU8")

## 2. 合并全部样本 → 剔除后的 Top10 门
total_df <- otu %>% group_by(phylum) %>% summarise(count = sum(across(c(all_of(C_cols), all_of(LP_cols),all_of(LPU_cols)))), .groups = "drop")
top10    <- total_df %>% filter(phylum != "Others") %>% arrange(desc(count)) %>% head(10) %>% pull(phylum)

## 3. 函数：返回 "Top10 + Others" 长表
make_df <- function(cols, grp){
  otu %>% group_by(phylum) %>%
    summarise(count = sum(across(all_of(cols))), .groups = "drop") %>%
    mutate(phylum = if_else(phylum %in% top10, phylum, "Others")) %>%
    group_by(phylum) %>% summarise(count = sum(count), .groups = "drop") %>%
    mutate(rel = count / sum(count) * 100,
           group = grp)
}

## 4. 分别算 I / IW 相对丰度
plot_df <- bind_rows(make_df(C_cols, "C"), make_df(LP_cols, "LP"),make_df(LPU_cols, "LPU"))

## 5. Others 放最底层 + 因子收紧
plot_df$phylum <- factor(plot_df$phylum,
                         levels = c(setdiff(unique(plot_df$phylum), "Others"), "Others"))

## 6. 柔和自选色（循环用）
my_cols <- c("#7FFFD4","#ffdb00","#FF1493","#e95f5c",
             "#FF7F00","#4DAF4A","#984EA3","#548B54","#5cc3e8",
             "#00868B","#8B814C")
## 7. 画图（无网格，坐标轴加粗）
p_phy <- ggplot(plot_df,
                aes(x = group, y = rel, fill = phylum)) +
  geom_col(width = 0.6, color = "white", size = 0.2) +
  scale_y_continuous(expand = c(0, 0)) +
  scale_fill_manual(values = my_cols) +
  labs(title = "Top 10 phyla comparison between I and IW groups (Bacillota_A excluded)",
       x = NULL, y = "Relative abundance (%)") +
  theme_minimal(base_size = 15) +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(color = "grey80", size = 0.2),
    panel.border       = element_blank(),
    axis.line          = element_line(color = "black", size = 0.5),
    axis.ticks.length  = unit(0, "pt"),
    axis.text.y        = element_text(margin = margin(r = 0.2, unit = "cm"), face = "bold"),
    axis.text.x        = element_text(face = "bold"),
    axis.title.y       = element_text(face = "bold")
  );p_phy
ggsave("I_vs_IW_phylum-2.pdf", width = 6, height = 6, dpi = 300)




## 1. 读入 OTU 表
otu <- read_tsv("otu.txt")

## 2. 提取属名（g__ 字段）
get_phyum <- function(tax){
  p_sub <- str_extract(tax, "p__[^;]+")
  if(is.na(p_sub)) return("Unclassified")
  str_remove(p_sub, "p__")
}
otu$phyum <- map_chr(otu$taxonomy, get_phyum)

## 3. 去掉 taxonomy 列，按 genus 汇总
otu_counts <- otu %>% 
  select(-taxonomy) %>% 
  group_by(phyum) %>% 
  summarise(across(where(is.numeric), sum), .groups = "drop")
#write.csv(otu_counts, "genus.csv")
## 4. 总丰度前 10 的属
top10 <- otu_counts %>% 
  mutate(total = rowSums(select(., -phyum))) %>% 
  arrange(desc(total)) %>% 
  head(10) %>% 
  pull(phyum)

## 5. 只保留前 10 属，其余合并为 "Others"
plot_df <- otu_counts %>% 
  mutate(phyum = if_else(phyum %in% top10, phyum, "Others")) %>% 
  group_by(phyum) %>% 
  summarise(across(everything(), sum), .groups = "drop")

## 6. 长格式 + 相对丰度
plot_long <- plot_df %>% 
  pivot_longer(-phyum, names_to = "sample", values_to = "count") %>% 
  group_by(sample) %>% 
  mutate(rel = count / sum(count) * 100)
#write.csv(plot_long, "relative_abundance_phyum_long.csv", row.names = FALSE)

## 7. 堆积柱状图
ggplot(plot_long, aes(x = factor(sample, levels = unique(sample)),
                      y = rel,
                      fill = phyum)) +
  geom_col(width = 0.7, color = "white", size = 0.2) +
  labs(x = NULL,
       y = "Relative abundance (%)",
       title = "Top 10 phyum (stacked bar)") +
  scale_fill_brewer(palette = "Paired") +
  theme_minimal(base_size = 14) +
  theme(legend.text = element_text(size = 10),
        axis.text.x = element_text(angle = 45, hjust = 1))

ggsave("top10_phyum_stack.pdf", width = 8, height = 5, dpi = 300)








