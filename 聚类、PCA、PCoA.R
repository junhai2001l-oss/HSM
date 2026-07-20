rm(list=ls())
library(ape)
library(vegan)
library(permute)
library(lattice)
#### 聚类   ####
b <- read.delim("D:\\Desktop\\16s\\25年低蛋白项目\\16s\\第三次-用这个\\otu1.txt",
                header = TRUE, row.names = 1)   # 关键在这行
#计算距离矩阵
b.list <- vegdist(t(b))
#进行层次聚类
hc <- hclust(b.list,method = "average")
#绘图
plot(hc)
plot(hc,hang=-1) #hang=-1表示将观测值标签挂在0下面
#聚类结果格式化
tree <- as.dendrogram(hc)
#绘图
pdf("hcluster.tree.pdf")
plot(tree,type="rectangle",horiz = T)
dev.off()
#添加分组
pdf("hcluster.tree.group.pdf")
hp <- as.phylo(hc)
co <- def(hp$tip.label,"^C"="#D55E00","^LP"="#dc3023","^LPU"="#177cb0",regexp = T)
plot.phylo(hp,tip.color = co,direction="rightwards")
legend("topleft",legend = c("HSM","LSM","LSMC") ,box.lty = 0,fill=c("#D55E00","#dc3023","#177cb0"),cex = 1.2)# 添加了cex参数
dev.off()

####  排序分析  ####

### PCA
### 读取数据
otu_raw <- read.delim("D:\\Desktop\\16s\\25年低蛋白项目\\16s\\第三次-用这个\\otu1.txt",
                header = TRUE, row.names = 1)
### 对数据进行转置
otu <- t(otu_raw)
# 去掉全零列
otu <- otu[, colSums(otu) != 0]
# 去掉常数列（标准差为0的列）
otu <- otu[, apply(otu, 2, sd) != 0]
### pca分析
pca <- prcomp(otu,scal= TRUE)
### 获取pca结果概览
pca_sum <- summary(pca)
### 提取出第一主成分以及第二主成分上的投影坐标，
### Kaiser主张(1960)将特征值平均值小于1的成分放弃，只保留特征值大于1的成分
pc12 <- pca$x[,1:2]
### 计算每个主成分的解释度
pc <- pca_sum$importance[2,]*100
### 绘图
### 加载作图所需要的R包
library(ggplot2)
### pc12原来是matrix,转化为data.frame
pc12 <- as.data.frame(pc12)
### 给pc12添加samples变量
pc12$samples <- row.names(pc12)
head(pc12)
### 绘图
p <- ggplot(pc12,aes(x=PC1,y=PC2)) + #指定数据、X轴、Y轴
  geom_point(size=2) +    #绘制点图并设定大小
  theme_bw()         +    #使用黑白主题
  geom_text(aes(label=samples,y=PC2),size=4,vjust=1.5)  #添加数据点的标签
p
### 读入分组文件
group <- read.table("group.txt",header = T)
### 修改列名
colnames(group) <- c("samples","group")
head(group)
### 将绘图数据和分组合并
df <- merge(pc12,group,by="samples")
p <- ggplot(df,aes(x=PC1,y=PC2,colour=group)) +  #指定数据,X轴与Y轴，颜色的
  geom_point(size=3)                  +          #绘制点图并设定大小
  geom_text(aes(label=samples,y=PC2+0.1),size=4,vjust=0)
p
p <- p + theme_bw() + #使用黑白主题
  theme(axis.title.x=element_text(size=15,family="sans"),           #修改x轴标题文本
        axis.title.y= element_text(size=15,family="sans",angle=90), #修改y轴标题文本 
        axis.text.y=element_text(size=12,family="sans"),            #修改x轴刻度标签文本
        axis.text.x=element_text(size=12,family="sans"),            #修改y轴刻度标签文本
        panel.grid = element_blank()                                #隐藏网格线
  )
p
p <- p+xlab(paste0("PC1 (",pc[1],"%)"))+ylab(paste0("PC2 (",pc[2],"%)"))
p
###保存图片
ggsave("PCA.pdf",p,width=5,height=5)



#### PCOA   ####
### 读取数据
otu_raw <- read.delim(file="D:\\Desktop\\16s\\25年低蛋白项目\\16s\\第三次-用这个\\otu1.txt",
                sep="\t",
                header=T, 
                check.names=FALSE)
otu <- t(otu_raw)
### 加载计算距离时所需R包
library(vegan)
b <-read.delim("D:\\Desktop\\16s\\25年低蛋白项目\\16s\\第三次-用这个\\otu1.txt",
               header = T,row.names= 1)
#计算距离矩阵
otu.dist <- vegdist(t(b))
### pcoa分析
pcoa <- cmdscale(otu.dist,eig=TRUE)
pc12 <- pcoa$points[,1:2]
pc_importance <- round(pcoa$eig/sum(pcoa$eig)*100,digits = 2)
###加载作图所需要R包
library(ggplot2)
### pc12原来是matrix,转化为data.frame
pc12 <- as.data.frame(pc12)
### 给pc12添加samples变量
pc12$samples <- row.names(pc12)
head(pc12)
### 绘图
p <- ggplot(pc12,aes(x=V1,y=V2)) +
  geom_point(size=3)
p
### 读入分组文件
group <- read.table("D:\\Desktop\\16s\\25年低蛋白项目\\16s\\第三次-用这个\\group.txt",header = T)
### 修改列名
colnames(group) <- c("samples","group")
### 将绘图数据和分组合并
### 绘图
df <- merge(pc12,group,by="samples")
head(df)
p <- ggplot(df, aes(x = V1, y = V2, colour = group)) + # 指定数据，X轴与Y轴，颜色
  stat_ellipse(aes(fill = group),level = 0.95,geom = "polygon", size = 0.6)+
  geom_point(size = 5) +                                # 绘制点图并设定大小
  geom_text(aes(label = samples, y = V2 + 0.1), size = 5, vjust = 0) +
  theme_bw() +                                          # 使用黑白主题
  theme(
    axis.title.x = element_text(size = 20, family = "sans"),  # 修改x轴标题文本，字体更大更粗
    axis.title.y = element_text(size = 20, family = "sans", angle = 90),  # 修改y轴标题文本，字体更大更粗
    axis.text.y = element_text(size = 20, family = "sans"),  # 修改y轴刻度标签文本，字体更大更粗
    axis.text.x = element_text(size = 20, family = "sans"),  # 修改x轴刻度标签文本，字体更大更粗
    panel.grid = element_blank(),  # 隐藏网格线
    panel.border = element_rect(color = "black", size = 0.6, fill = NA)  # 设置坐标轴框线为黑色，更粗
  ) +
  xlab(paste0("PCo1 (", pc[1], "%)")) +  # 添加x轴标签
  ylab(paste0("PCo2 (", pc[2], "%)")) +  # 添加y轴标签
  scale_color_manual(values = c("HSM" = "#E41A1C", "LSM" = "#377EB8", "LSMC" = "#4DAF4A"))+
  scale_fill_manual(values = c("HSM" = "#b25d25", "LSM" = "#377EB8", "LSMC" = "#4DAF4A"));p

###保存图片
ggsave("PCoA.pdf",p,width=6,height=5)


# 请确保已加载 ggplot2 包
library(ggplot2)

# 假设你的数据框名为 df，包含列：samples, group, V1(PC1), V2(PC2)
# 其中 group 为 HSM, LSM, LSMC

p <- ggplot(df, aes(x = V1, y = V2, colour = group, shape = group)) +  # 颜色和形状区分组别
  geom_point(size = 4) +                                
  # geom_text(aes(label = samples), nudge_y = 0.02, size = 4, show.legend = FALSE) +  # 如需样本标签去掉注释
  theme_bw() +                                          
  theme(
    axis.title.x = element_text(size = 14, face = "bold"),
    axis.title.y = element_text(size = 14, face = "bold"),
    axis.text = element_text(size = 12, color = "black"),
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", size = 0.8, fill = NA),
    legend.title = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 11),
    legend.position = "right"
  ) +
  xlab(paste0("PC1 (", pc[1], "%)")) +  # pc[1] 为PC1解释百分比，需提前定义
  ylab(paste0("PC2 (", pc[2], "%)")) +  # pc[2] 为PC2解释百分比
  stat_ellipse(aes(group = group), level = 0.95, size = 0.8, linetype = 1) +  # 添加95%置信椭圆
  scale_color_manual(values = c("HSM" = "#E41A1C", "LSM" = "#377EB8", "LSMC" = "#4DAF4A")) +  # 自定义颜色，也可不写让ggplot自动配色
  guides(color = guide_legend(override.aes = list(size = 3)))  # 调整图例点大小

p




