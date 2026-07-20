rm(list=ls())     #清空环境
library(vegan)
library(picante)
library(ggpubr)
library(RColorBrewer)
library(dplyr)
library(base)
library(ggplot2)

b <- read.delim("D:\\Desktop\\16s\\25年低蛋白项目\\16s\\第三次-用这个\\otu1.txt",
                header = TRUE, row.names = 1)   # 关键在这行
Shannon <- diversity(b,index = "shannon",MARGIN = 2,base=exp(1))
Simpson <- diversity(b,index = "simpson",MARGIN = 2,base=exp(1))
Richness <- specnumber(b,MARGIN = 2)
index<-as.data.frame(cbind(Shannon,Simpson,Richness))  
tdf <- t(b)          #转置
tdf <- ceiling(as.data.frame(t(b)))
obs_chao_ace<-t(estimateR(tdf))
obs_chao_ace<-obs_chao_ace[rownames(index),]
index$Chao <- obs_chao_ace[,2]
index$Ace <- obs_chao_ace[,4]
index$Sobs <- obs_chao_ace[,1]

index$Pielou <- Shannon / log(Richness, 2)
index$Goods_coverage <-  1 - colSums(b == 1)/colSums(b)
write.table(cbind(sample=c(rownames(index)),index),'diversity.index.txt',row.names = F,sep = '\t',quote = F)


index<-read.delim('diversity.index.txt',header = T,row.names = 1)
##figure: take shannon for example

groups <- read.table("D:\\Desktop\\16s\\25年低蛋白项目\\16s\\第三次-用这个\\group.txt",header = T)
colnames(groups)[1:2] <-c ('samples','group')
index$samples <- rownames(index)   # 1. 行名→新列
b2 <- merge(index,groups,by = 'samples')
####  Shannon的绘制 ####
# 绘图
mycol <- c('#E41A1C','#4DAF4A',"#0072B2","#D55E00",)
mycol <- c("#89AFD8","#A8D8B9")
mycol <- c("#0072B2","#D55E00",'#E41A1C')
mycol <- c("#0072B2",'#4DAF4A')
mycol <- c("#2fb4af","#f84914",'#59187e')

mycol <- c("#D55E00","#dc3023",'#177cb0')
A <- ggboxplot(b2,x= "group",y= "Shannon", color = "group",palette = mycol,   #需要改箱线图里面的颜色，和上面一个一样的代码就行
               legend="none" ,
               add='jitter',add.params=list(size=3,jitter=0.1,alpha=0.7),
               outlier.shape = NA) +
  stat_compare_means(method = "kruskal.test",
                     label.y = 7,label.x = 0.6,
                     label = 'p.format')+
  stat_compare_means(comparisons = list(c('A','B'),
                                        c('B','C'),
                                        c('A','C')),
                     method = 'wilcox.test',label = "p.signif")  + #想要具体 p 值用 "p.format"
  theme(panel.grid = element_line(color = NA),
        panel.grid.minor = element_line(color = NA),
        panel.border = element_rect(fill = NA,color = NA),
        axis.text.x = element_text(size=18, colour="black", face = "bold" ,hjust = 0.5),
        axis.title.x = element_blank(),
        axis.text.y = element_text(size=18, colour="black", face = "bold" ,hjust = 0.5),
        axis.title.y = element_text(vjust=2, size = 18,face = "bold"),
        axis.line = element_line(color = "black", size = 0.5)
  );A
ggsave("Shannon.pdf", A, width = 90, height = 120, units = "mm", dpi = 300)


####  Simpson的绘制 ####
# b
# 绘图
B <- ggboxplot(b2,x= "group",y= "Simpson", color = "group",palette = mycol,   #需要改箱线图里面的颜色，和上面一个一样的代码就行
          legend="none" ,
          add='jitter',add.params=list(size=3,jitter=0.1,alpha=0.7),
          outlier.shape = NA) +
  stat_compare_means(method = "kruskal.test",
                     label.y = 1,label.x = 0.6,
                     label = 'p.format')+
  stat_compare_means(comparisons = list(c('A','B'),
                                        c('B','C'),
                                        c('A','C')),
                     method = 'wilcox',label = "p.signif") +
  theme(panel.grid = element_line(color = NA),
        panel.grid.minor = element_line(color = NA),
        panel.border = element_rect(fill = NA,color = NA),
        axis.text.x = element_text(size=18, colour="black", face = "bold" ,hjust = 0.5),
        axis.title.x = element_blank(),
        axis.text.y = element_text(size=18, colour="black", face = "bold" ,hjust = 0.5),
        axis.title.y = element_text(vjust=2, size = 18,face = "bold"),
        axis.line = element_line(color = "black", size = 0.5)
  );B
ggsave("Simpaon.pdf", B, width = 90, height = 120, units = "mm", dpi = 300)


C <- ggboxplot(b2,x= "group",y= "Richness", color = "group",palette = mycol,   #需要改箱线图里面的颜色，和上面一个一样的代码就行
               legend="none" ,
               add='jitter',add.params=list(size=3,jitter=0.1,alpha=0.7),
               outlier.shape = NA) +
  stat_compare_means(method = "kruskal.test",
                     label.y = 800,label.x = 0.6,
                     label = 'p.format')+
  stat_compare_means(comparisons = list(c('A','B'),
                                        c('B','C'),
                                        c('A','C')),
                     method = 'wilcox',label = "p.signif") +
  #method = 'wilcox',label = "p.label")  +
  #scale_y_continuous(limits = c(0,3),expand = c(0,0))+
  theme(panel.grid = element_line(color = NA),
        panel.grid.minor = element_line(color = NA),
        panel.border = element_rect(fill = NA,color = NA),
        axis.text.x = element_text(size=18, colour="black", face = "bold" ,hjust = 0.5),
        axis.title.x = element_blank(),
        axis.text.y = element_text(size=18, colour="black", face = "bold" ,hjust = 0.5),
        axis.title.y = element_text(vjust=2, size = 18,face = "bold"),
        axis.line = element_line(color = "black", size = 0.5)
  );C
ggsave("Richness.pdf", C, width = 90, height = 120, units = "mm", dpi = 300) 

#### 小提琴图Chao ####
# 绘图
d <- ggviolin( b2,x = "group" , y = "Chao" ,fill = "group", palette = mycol,
                legend="none" , alpha = 0.8,
                add="boxplot" , outlaier.shape = NA ) +
              #  add.params = list(color='black' ,size=0.8)+
  #stat_summary(fun=mean,aes(ymin=..y..,ymax=..y..), colour= 'black', geom= 'errorbar',size=1.25,width=0.2)+
  stat_compare_means(method = "anova",
                     label.y = 600 , label.x = 0.6,
                     label = 'p.format' ) +
  stat_compare_means(comparisons = list(c('A','B'),
                                        c('B','C'),
                                        c('A','C')),
                     method = 'wilcox',label = "p.signif")+
  theme(panel.grid = element_line(color = NA),
        panel.grid.minor = element_line(color = NA),
        panel.border = element_rect(fill = NA,color = NA),
        axis.text.x = element_text(size=18, colour="black", face = "bold" ,hjust = 0.5),
        axis.title.x = element_blank(),
        axis.text.y = element_text(size=18, colour="black", face = "bold" ,hjust = 0.5),
        axis.title.y = element_text(vjust=0.5, size = 18,face = "bold"),
        axis.line = element_line(color = "black", size = 0.5)
  );d
ggsave("Chao.pdf", d, width = 100, height = 120, units = "mm", dpi = 300)   

#### 小提琴图Chao ####
D <- ggboxplot(b2,x= "group",y= "Chao", color = "group",palette = mycol,   #需要改箱线图里面的颜色，和上面一个一样的代码就行
               legend="none" ,
               add='jitter',add.params=list(size=3,jitter=0.1,alpha=0.7),
               outlier.shape = NA) +
  stat_compare_means(method = "kruskal.test",
                     label.y = 1000,label.x = 0.6,
                     label = 'p.format')+
  stat_compare_means(comparisons = list(c('A','B'),
                                        c('B','C'),
                                        c('A','C')),
                     method = 'wilcox',label = "p.signif") +
  theme(panel.grid = element_line(color = NA),
        panel.grid.minor = element_line(color = NA),
        panel.border = element_rect(fill = NA,color = NA),
        axis.text.x = element_text(size=18, colour="black", face = "bold" ,hjust = 0.5),
        axis.title.x = element_blank(),
        axis.text.y = element_text(size=18, colour="black", face = "bold" ,hjust = 0.5),
        axis.title.y = element_text(vjust=2, size = 18,face = "bold"),
        axis.line = element_line(color = "black", size = 0.5)
  );D
ggsave("Chao.pdf", D, width = 100, height = 120, units = "mm", dpi = 300)
