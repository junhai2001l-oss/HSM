rm(list = ls())
# 加载必要的包
library(microeco)
library(ggplot2)
library(magrittr)
setwd("D:\\Desktop\\16s\\25年低蛋白项目\\16s\\第三次-用这个\\LEfse")
tax <- read.table("tax.txt",header = T,row.names = 1,sep = "\t", ) #提取文件
asv <- read.table("OTU1.txt",header = T, row.names = 1, sep = "\t",)
group <- read.table("group.txt",header = T,row.names = 1)
group$samples_name <- rownames(group)
tax %<>% tidy_taxonomy #清理信息
Table <- microtable$new(otu_table = asv, #进行数据计算，获得数据表
                        tax_table = tax,
                        sample_table = group,
                        auto_tidy = F)
# 计算特征个数    colnames(Table$sample_table)    #查看group是哪一组
########################################################################
lefse <- trans_diff$new(
  dataset = Table,
  method = "lefse",
  group = "Group",
  p_adjust_method = "none",
  alpha = 0.05)  #如果提示p value adjust后特征数为0，则要停用adjust
write.csv(lefse$res_diff, "lefse.csv")
##########################################################################
lefse$res_diff$LDA <- abs(lefse$res_diff$LDA)
lefse$res_diff$LDA <- lefse$res_diff$LDA
library(dplyr) 
dat <- subset(lefse$res_diff, abs(LDA) >= 2.5) %>% 
  mutate(LDA_abs = abs(LDA),
         # 只保留最低层级
         short_name = sub(".*\\|", "", Taxa),
         short_name = factor(short_name, levels = (unique(short_name[order(abs(LDA))]))))

# 筛选前10个数据
dat_top10 <- dat %>%
  arrange(desc(LDA_abs)) %>%  # 按LDA_abs降序排列
  slice_head(n = 20)          # 取前10行

# 绘图
p <- ggplot(dat_top10, aes(x = LDA_abs, y = short_name, fill = Group)) +
  geom_col(width = 0.8, color = "grey30") +
  scale_fill_manual(values = c("Con" = "#FFA500",
                               "LP" = "#F44336",
                               "LPU" = "#42A5F5")) +
  labs(x = "LDA score (absolute)", y = NULL) +
  theme_minimal(base_size = 16);p

p <- ggplot(dat, aes(x = LDA_abs, y = short_name, fill = Group)) +
  geom_col(width = 0.8, color = "grey30") +
  scale_fill_manual(values = c("Con" = "#FFA500",
                               "LP" = "#F44336",
                               "LPU" = "#42A5F5")) +
  labs(x = "LDA score (absolute)", y = NULL) +
  theme_minimal(base_size = 16);p

ggsave("lefse_LDA.pdf",plot = p,width = 8, height = 6,dpi = 300)  

q <- lefse$plot_diff_cladogram(use_taxa_num = 300, #使用前150丰度分类
                               use_feature_num = 300, #使用前50个特征分类
                               clade_label_level = 6, #注释分类级别，6是纲，5是目，以此类推
                               group_order = c("Con","LP","LPU"), #分组顺序
                               select_show_labels = NULL, #直接挑选需要显示的类群
                               only_select_show = F,
                               color=c("#2fb4af","#f84914","#59187e"), #颜色
                               sep = "|", #分离符号
                               branch_size = 0.8, #分支大小
                               alpha = 0.20, #颜色透明度
                               clade_label_size = 3)+ #标签大小+
  theme(legend.position = "right");q 
#图例位置，可选left和bottom
# legend.text = element_text(size = 4), #图例字体大小
# legend.key.size = unit(0.5,"lines")) #图例图片大小

ggsave("lefse.pdf",plot = q,width = 14,height = 6,dpi = 300)  

n <- lefse$plot_diff_abund(use_number = 1:17, group_order = c("Con", "LP","LPU"),
                      col = c("#2fb4af","#f84914","#59187e"),  # 自定义分组颜色
                      las = 2,               # 将x轴标签旋转90度
                      main = "Differential Abundance Analysis",  # 添加图形标题
                      xlab = "Groups",       # 自定义x轴标签
                      ylab = "LDA Score");n    # 自定义y轴标签
ggsave("lefse_abundance.pdf",plot = n,width = 8,height = 6,dpi = 300) 
