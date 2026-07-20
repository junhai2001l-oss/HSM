"#E41A1C","#377EB8","#4DAF4A","#984EA3","#FF7F00","#5cc3e8","#e95f5c","#ffdb00","#79ceb8"
rm(list=ls())
otu <- read.delim("otu1.txt", row.names = 1, check.names = FALSE)
pa <- 1 * (otu > 0)          # 1 = 存在，0 = 缺失
group <- read.table("group.txt",header = T)
# 格式：样本ID<Tab>组名
colnames(group) <- c("sample","group")

group_vec <- group$group[match(colnames(pa), group$sample)]

pa_group <- sapply(unique(group_vec),
                   function(g) rowSums(pa[, group_vec == g, drop = F] > 0))

pa_group <- 1 * (pa_group > 0)   # 只要该组任一样本出现就记为1

venn_list <- apply(pa_group, 2, function(x) rownames(pa_group)[x == 1])

library(VennDiagram)
grid.draw(venn.diagram(venn_list,
                       fill = c("#D55E00","#dc3023",'#177cb0'),
                       alpha = 0.5,
                       cex = 1.2, cat.cex = 1.2,
                       margin = 0.2,
                       filename = NULL))   # 关键：NULL → 不落地文件，只返回 grob
#最后手动保存一下