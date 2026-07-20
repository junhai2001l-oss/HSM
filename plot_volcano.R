rm(list = ls())
library(readxl)
library(dplyr)
library(ggplot2)
library(ggrepel)
library(stringr)

fc_cut  <- 1.2
p_cut   <- 0.05
vip_cut <- 1

dat <- read_excel("D:\\Desktop\\代谢组\\LSMvsHSM FC1.5\\04.DiffMetaboAnalysis\\LSM_vs_HSM.all.xlsx") %>%
  mutate(
    FC = 2^`log2(LSM/HSM)`,
    negLog10P = -log10(Pvalue),
    Status = case_when(
      VIP > vip_cut & Pvalue < p_cut &
        `log2(LSM/HSM)` >= log2(fc_cut) ~ "LSM higher",
      VIP > vip_cut & Pvalue < p_cut &
        `log2(LSM/HSM)` <= -log2(fc_cut) ~ "LSM lower",
      TRUE ~ "Not significant"
    ),
    Label = if_else(FDR < 0.05, Name, NA_character_)
  )

dat$Status <- factor(
  dat$Status,
  levels = c("Not significant", "LSM higher", "LSM lower")
)

key_metabolites <- c(
  
  # 单酰基甘油
  "MG(0:0/18:1(11Z)/0:0)",
  "MG(0:0/18:0/0:0)",
  "MG(16:1(9Z)/0:0/0:0)",
  "MG(0:0/20:3(5Z,8Z,11Z)/0:0)",
  
  # 其他单酰基甘油
  "MG(0:0/14:1(9Z)/0:0)",
  "MG(0:0/18:3(6Z,9Z,12Z)/0:0)",
  
  # 二酰基甘油
  "DG(18:3(9,11,15)-OH(13)/i-20:0/0:0)",
  
  # 长链不饱和脂肪酸
  "cis-11-Eicosenoic acid",
  "cis-11,14-Eicosadienoic acid",
  "cis-4,7,10,13,16-Docosapentaenoic acid",
  "cis-5,8,11,14,17-Eicosapentaenoic acid",
  "Linoleic acid",
  
  # 溶血磷脂和膜脂
  "LysoPC(18:1(9Z)/0:0)",
  "LysoPE(0:0/20:4(8Z,11Z,14Z,17Z))",
  "1-Hexadecyl Lysophosphatidic Acid",
  "PE(18:0/20:4(8Z,11Z,14Z,17Z))",
  
  # 鞘脂
  "N,N-Dimethylsphingosine",
  "(2-Amino-3-hydroxyoctadecyl) dihydrogen phosphate",
  "C18-Sphingosine 1-phosphate; D-erythro-Sphingosine-1-phosphate",
  
  # 胆汁酸及其他回调脂质
  "3-Oxo-4,6-choladien-24-oic acid",
  "Brassicasterol",
  "Glycidyl stearate",
  "2-Methoxyoctadecanoic acid",
  "2-hydroxypentadecanoic acid",
  "2-hydroxystearate",
  "Methyl tridecanoate",
  "Pentadecanal",
  "Tetranor-PGD1"
)

label_map <- c(
  
  "MG(0:0/18:1(11Z)/0:0)" =
    "MG(18:1)",
  
  "MG(0:0/18:0/0:0)" =
    "MG(18:0)",
  
  "MG(16:1(9Z)/0:0/0:0)" =
    "MG(16:1)",
  
  "MG(0:0/20:3(5Z,8Z,11Z)/0:0)" =
    "MG(20:3)",
  
  "MG(0:0/14:1(9Z)/0:0)" =
    "MG(14:1)",
  
  "MG(0:0/18:3(6Z,9Z,12Z)/0:0)" =
    "MG(18:3)",
  
  "DG(18:3(9,11,15)-OH(13)/i-20:0/0:0)" =
    "DG(18:3-OH/i-20:0)",
  
  "cis-11-Eicosenoic acid" =
    "C20:1",
  
  "cis-11,14-Eicosadienoic acid" =
    "C20:2",
  
  "cis-4,7,10,13,16-Docosapentaenoic acid" =
    "C22:5",
  
  "cis-5,8,11,14,17-Eicosapentaenoic acid" =
    "EPA",
  
  "Linoleic acid" =
    "Linoleic acid",
  
  "LysoPC(18:1(9Z)/0:0)" =
    "LysoPC(18:1)",
  
  "LysoPE(0:0/20:4(8Z,11Z,14Z,17Z))" =
    "LysoPE(20:4)",
  
  "1-Hexadecyl Lysophosphatidic Acid" =
    "Hexadecyl-LPA",
  
  "PE(18:0/20:4(8Z,11Z,14Z,17Z))" =
    "PE(18:0/20:4)",
  
  "N,N-Dimethylsphingosine" =
    "Dimethylsphingosine",
  
  "(2-Amino-3-hydroxyoctadecyl) dihydrogen phosphate" =
    "Sphingoid-P",
  
  "C18-Sphingosine 1-phosphate; D-erythro-Sphingosine-1-phosphate" =
    "S1P",
  
  "3-Oxo-4,6-choladien-24-oic acid" =
    "3-Oxo bile acid",
  
  "2-Methoxyoctadecanoic acid" =
    "2-Methoxy-C18:0",
  
  "2-hydroxypentadecanoic acid" =
    "2-OH-C15:0",
  
  "2-hydroxystearate" =
    "2-OH-C18:0",
  
  "Methyl tridecanoate" =
    "Methyl-C13:0",
  
  "Tetranor-PGD1" =
    "Tetranor-PGD1"
)

dat <- dat %>%
  mutate(
    ShortLabel = case_when(
      Name %in% names(label_map) ~
        unname(label_map[Name]),
      TRUE ~
        str_trunc(Name, width = 25)),
    Label = if_else(
      Name %in% key_metabolites &
        Status != "Not significant",
      ShortLabel,
      NA_character_))

p <- ggplot(dat,aes(x = `log2(LSM/HSM)`,y = negLog10P)) +
  geom_point(aes(colour = Status,shape = Status),alpha = 0.75,size = 2) +
  geom_vline(xintercept = c(-log2(fc_cut),log2(fc_cut)),linetype = 2) +
  geom_hline(yintercept = -log10(p_cut),linetype = 2) +
  geom_text_repel(aes(label = Label),na.rm = TRUE,size = 5,max.overlaps = Inf,
    box.padding = 0.4,point.padding = 0.25,min.segment.length = 0) +
  labs(
    title = "LSM vs HSM",
    x = expression(log[2](FC)),
    y = expression(-log[10](P~value)),
    colour = NULL,
    shape = NULL) +
  theme_classic(base_size = 13) +
  theme(plot.title = element_text(hjust = 0.5,face = "bold",size = 18),
    axis.title.x = element_text(
      size = 24,
      face = "bold"),
    axis.title.y = element_text(
      size = 24,
      face = "bold"),
    axis.text.x = element_text(
      size = 18),
    axis.text.y = element_text(
      size = 18),
    legend.position = c(0.26, 0.98),
    legend.justification = c(1, 1),
    legend.text = element_text(
      size = 16),
    legend.background = element_blank(),
    legend.key = element_blank()) +
  coord_cartesian(
    xlim = c(-4, 4),
    clip = "off");p

#ggsave("LSM_vs_HSM_volcano.png", p, width = 9, height = 7, dpi = 300)
ggsave("LSM_vs_HSM_volcano.pdf", p, width = 8, height = 8)

################LSMCvsLSM#################################
dat <- read_excel("D:\\Desktop\\代谢组\\LSMC VS LSM FC1.5\\04.DiffMetaboAnalysis\\LSMC_vs_LSM.all.xlsx") %>%
  mutate(
    FC = 2^`log2(LSMC/LSM)`,
    negLog10P = -log10(Pvalue),
    Status = case_when(
      VIP > vip_cut & Pvalue < p_cut &
        `log2(LSMC/LSM)` >= log2(fc_cut) ~ "LSMC higher",
      VIP > vip_cut & Pvalue < p_cut &
        `log2(LSMC/LSM)` <= -log2(fc_cut) ~ "LSMC lower",
      TRUE ~ "Not significant"
    ),
    Label = if_else(FDR < 0.05, Name, NA_character_)
  )

dat$Status <- factor(
  dat$Status,
  levels = c("Not significant", "LSMC higher", "LSMC lower")
)

key_metabolites <- c(
  
  # 单酰基甘油
  "MG(0:0/18:1(11Z)/0:0)",
  "MG(0:0/18:0/0:0)",
  "MG(16:1(9Z)/0:0/0:0)",
  "MG(0:0/20:3(5Z,8Z,11Z)/0:0)",
  
  # 其他单酰基甘油
  "MG(0:0/14:1(9Z)/0:0)",
  "MG(0:0/18:3(6Z,9Z,12Z)/0:0)",
  
  # 二酰基甘油
  "DG(18:3(9,11,15)-OH(13)/i-20:0/0:0)",
  
  # 长链不饱和脂肪酸
  "cis-11-Eicosenoic acid",
  "cis-11,14-Eicosadienoic acid",
  "cis-4,7,10,13,16-Docosapentaenoic acid",
  "cis-5,8,11,14,17-Eicosapentaenoic acid",
  "Linoleic acid",
  
  # 溶血磷脂和膜脂
  "LysoPC(18:1(9Z)/0:0)",
  "LysoPE(0:0/20:4(8Z,11Z,14Z,17Z))",
  "1-Hexadecyl Lysophosphatidic Acid",
  "PE(18:0/20:4(8Z,11Z,14Z,17Z))",
  
  # 鞘脂
  "N,N-Dimethylsphingosine",
  "(2-Amino-3-hydroxyoctadecyl) dihydrogen phosphate",
  "C18-Sphingosine 1-phosphate; D-erythro-Sphingosine-1-phosphate",
  
  # 胆汁酸及其他回调脂质
  "3-Oxo-4,6-choladien-24-oic acid",
  "Brassicasterol",
  "Glycidyl stearate",
  "2-Methoxyoctadecanoic acid",
  "2-hydroxypentadecanoic acid",
  "2-hydroxystearate",
  "Methyl tridecanoate",
  "Pentadecanal",
  "Tetranor-PGD1"
)

label_map <- c(
  
  "MG(0:0/18:1(11Z)/0:0)" =
    "MG(18:1)",
  
  "MG(0:0/18:0/0:0)" =
    "MG(18:0)",
  
  "MG(16:1(9Z)/0:0/0:0)" =
    "MG(16:1)",
  
  "MG(0:0/20:3(5Z,8Z,11Z)/0:0)" =
    "MG(20:3)",
  
  "MG(0:0/14:1(9Z)/0:0)" =
    "MG(14:1)",
  
  "MG(0:0/18:3(6Z,9Z,12Z)/0:0)" =
    "MG(18:3)",
  
  "DG(18:3(9,11,15)-OH(13)/i-20:0/0:0)" =
    "DG(18:3-OH/i-20:0)",
  
  "cis-11-Eicosenoic acid" =
    "C20:1",
  
  "cis-11,14-Eicosadienoic acid" =
    "C20:2",
  
  "cis-4,7,10,13,16-Docosapentaenoic acid" =
    "C22:5",
  
  "cis-5,8,11,14,17-Eicosapentaenoic acid" =
    "EPA",
  
  "Linoleic acid" =
    "Linoleic acid",
  
  "LysoPC(18:1(9Z)/0:0)" =
    "LysoPC(18:1)",
  
  "LysoPE(0:0/20:4(8Z,11Z,14Z,17Z))" =
    "LysoPE(20:4)",
  
  "1-Hexadecyl Lysophosphatidic Acid" =
    "Hexadecyl-LPA",
  
  "PE(18:0/20:4(8Z,11Z,14Z,17Z))" =
    "PE(18:0/20:4)",
  
  "N,N-Dimethylsphingosine" =
    "Dimethylsphingosine",
  
  "(2-Amino-3-hydroxyoctadecyl) dihydrogen phosphate" =
    "Sphingoid-P",
  
  "C18-Sphingosine 1-phosphate; D-erythro-Sphingosine-1-phosphate" =
    "S1P",
  
  "3-Oxo-4,6-choladien-24-oic acid" =
    "3-Oxo bile acid",
  
  "2-Methoxyoctadecanoic acid" =
    "2-Methoxy-C18:0",
  
  "2-hydroxypentadecanoic acid" =
    "2-OH-C15:0",
  
  "2-hydroxystearate" =
    "2-OH-C18:0",
  
  "Methyl tridecanoate" =
    "Methyl-C13:0",
  
  "Tetranor-PGD1" =
    "Tetranor-PGD1"
)


dat <- dat %>%
  mutate(
     ShortLabel = case_when(
      Name %in% names(label_map) ~
        unname(label_map[Name]),
       TRUE ~
        str_trunc(Name, width = 25)
    ),
    Label = if_else(
      Name %in% key_metabolites,
      ShortLabel,
      NA_character_))

p <- ggplot(dat,aes(x = `log2(LSMC/LSM)`,y = negLog10P)) +
  geom_point(aes(colour = Status,shape = Status),alpha = 0.75,size = 2) +
  geom_vline(xintercept = c(-log2(fc_cut),log2(fc_cut)),linetype = 2) +
  geom_hline(yintercept = -log10(p_cut),linetype = 2) +
  geom_text_repel(aes(label = Label),na.rm = TRUE,size = 5,max.overlaps = Inf,
                  box.padding = 0.4,point.padding = 0.25,min.segment.length = 0) +
  labs(
    title = "LSMC vs LSM",
    x = expression(log[2](FC)),
    y = expression(-log[10](P~value)),
    colour = NULL,
    shape = NULL) +
  theme_classic(base_size = 13) +
  theme(plot.title = element_text(hjust = 0.5,face = "bold",size = 18),
        axis.title.x = element_text(
          size = 24,
          face = "bold"),
        axis.title.y = element_text(
          size = 24,
          face = "bold"),
        axis.text.x = element_text(
          size = 18),
        axis.text.y = element_text(
          size = 18),
        legend.position = c(0.26, 0.98),
        legend.justification = c(1, 1),
        legend.text = element_text(
          size = 16),
        legend.background = element_blank(),
        legend.key = element_blank()) +
  coord_cartesian(
    xlim = c(-4, 4),
    clip = "off");p

ggsave("LSMC_vs_LSM_volcano.pdf", p, width = 8, height = 8)
