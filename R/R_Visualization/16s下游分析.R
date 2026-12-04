
rm(list = ls())  #清空环境变量
#install.packages("ggpubr")
#install.packages("venn")
#install.packages("fossil")
library(vegan)
library(picante)
library(ggpubr)
library(RColorBrewer)
library(dplyr)
library(fossil)
library(car)
library(multcomp)
library(venn)
library(pheatmap)
library(reshape2)
library(biomformat)

#PD_whole_tree
#读取进化树文件
#方法：.biom和.nwk
tree <- read.tree('tree.nwk')
tree



# 读取 BIOM 文件
biom_file <- "feature-table.biom"
biom_data <- read_biom(biom_file)

# 转为矩阵
otu_matrix <- as.matrix(biom_data %>% biom_data())  # 或使用 as.matrix(biom_data) 
otu_df <- as.data.frame(otu_matrix)
df_tree <- as.data.frame(t(otu_df))

df_tree <- df_tree[!grepl("blank", rownames(df_tree), ignore.case = TRUE), ]

pd_whole_tree <- pd(df_tree, tree, include.root = FALSE)
faith_pd <- pd_whole_tree$PD

# 合并样本信息（假设有 metadata 文件）
meta <- read.delim("FC_meta.csv", header = T, stringsAsFactors = F, sep = ",")

meta$SampleID <- trimws(meta$SampleID)
df_tree_names <- trimws(rownames(df_tree))
# 根据 df_tree 行名匹配 metadata
meta_matched <- meta[match(df_tree_names, meta$SampleID), ]

# 将 PD 值加入 metadata
meta_matched$Faith_PD <- faith_pd

mycol <- c("#C3E2EC", "#CECCE5")

c <- ggboxplot(meta_matched, x="Group", y="Faith_PD",fill="Group", palette=mycol,
               legend="none", add="jitter", add.params=list(size=1, jitter=0.1, alpha=0.5), outlier.shape=NA  )+ #legend="none"不显示图例
  stat_compare_means(comparisons=list(c('FC', 'CK')),method="wilcox",label="p.signif")+
  theme(panel.grid=element_line(color=NA),
        panel.grid.minor=element_line(color=NA),
        axis.text.x=element_text(size=10,color="black", hjust=0.5),
        axis.title.x=element_blank(),
        axis.text.y=element_text(size=10,color="black",  hjust=0.5 ),
        axis.title.y=element_text(vjust=0.2, size=12),
        text = element_text(size = 7))

c
ggsave("alpha_PD_whole_tree.jpg", p, width=17, dpi=300, units = "cm" )
ggsave("alpha_PD_whole_tree.pdf", p, width = 17, dpi = 300, device = "pdf", units = "cm")
####
###方法二
#qimme2生成PD_whole_tree文件

pd_whole_tree <- read.delim("PD_alpha-diversity.tsv", header = T, stringsAsFactors = F, row.names = 1,sep = "\t")

meta <- read.delim("BC_meta.csv", header = T, stringsAsFactors = F, sep = ",")

rownames(pd_whole_tree) <- trimws(rownames(pd_whole_tree))
meta$SampleID <- trimws(meta$SampleID)

# 创建一个新的列 Faith_PD，把 PD_whole_tree 的值插入
meta$Faith_PD <- pd_whole_tree$faith_pd[match(meta$SampleID, rownames(pd_whole_tree))]

mycol <- c("#C3E2EC", "#CECCE5")

d <- ggboxplot(meta, x="Group", y="Faith_PD",fill="Group", palette=mycol,
               legend="none", add="jitter", add.params=list(size=2, jitter=0.1, alpha=0.4,color = "gray50"), outlier.shape=NA)+ #legend="none"不显示图例
  stat_compare_means(comparisons=list(c('BC', 'HC')),method="wilcox",label="p.signif")+
  theme(panel.grid.major = element_blank(),   # ← 修正
        panel.grid.minor = element_blank(),   # ← 保留
        axis.text.x=element_text(size=12,face = "bold",color="black", hjust=0.5),
        axis.title.x=element_blank(),
        axis.text.y=element_text(size=12,face = "bold",color="black",  hjust=0.5 ),
        axis.title.y=element_text(vjust=0.2, size=12, face = "bold"),
        text = element_text(size = 12,face = "bold"))


d
ggsave("alpha_PD_whole_tree.jpg", d, width=17, dpi=300, units = "cm" )
ggsave("alpha_PD_whole_tree.pdf", d, width = 17, dpi = 300, device = "pdf", units = "cm")






#读取文件，要处理的数据行为OTU，列为sample(otu_table.csv行是样本，列是OTU)

df <- read.csv("BC_otu.csv",header=T,sep=",",row.names=1, check.names = F)
#check.names检查是否是合法且唯一的变量名
df <- as.data.frame(t(df)) #转置之后是矩阵，所以要修改数据格式为DataFrame


#计算多样性，Shannon用丰度表和相对丰度表都是可以的，但是Chao1指数只能用丰度表，因为他要求数值必须是整数

Shannon <- diversity(df, index = "shannon", MARGIN = 2, base=exp(1))
#MARGIN=1是按行计算，MARGIN=2是按列计算
Simpson <- diversity(df, index = "simpson", MARGIN = 2, base=exp(1))
Richness <- specnumber(df, MARGIN = 2)

index <- as.data.frame(cbind(Shannon, Simpson, Richness))

tdf <- ceiling(as.data.frame(t(df))) #因为chao1指数是按行进行计算，所以要对数据进行转置
obs_chao_ace <- t(estimateR(tdf))
obs_chao_ace <- obs_chao_ace[rownames(index),]

index$Chao <- obs_chao_ace[,2]
index$Ace <- obs_chao_ace[,4]
index$Sobs <- obs_chao_ace[,1]

index$Pielou <- Shannon / log(Richness, 2)
index$Goods_coverage <- 1 - colSums(df == 1) / colSums(df)
write.csv(index, "diversity.csv", quote = F)





#分组文件只有两列，第一列是sample，第二列是sample的分组

index <- read.delim("diversity.csv", header = T, row.names = 1, sep = ",")
index$samples <- rownames(index) #样本名生成新的一列，用于接下来的合并操作
groups <- read.delim("BC_meta.csv", header = T, stringsAsFactors = F, sep = ",")
colnames(groups)[1:2] <- c("samples", "group") #给分组表重命名列名
df2 <- left_join(index, groups, by = "samples")




#查看数据是否符合正态分布

#只有符合正态分布才可以使用t.test检验和anova检验，如果不符合正态分布只能使用wilcox和kruskal.test检验，anova，kruskal.test适用于多组进行差异检验
# p>0.05才认为符合正态分布
shapiro.test(df2$Shannon)
#df2 %>% select(group,Chao) %>% group_by(group) %>% summarise_all(.funs=funs(statistic=shapiro.test(.)$statistic, p.value=shapiro.test(.)$p.value))




#绘图

#display.brewer.all()
#mycol <- brewer.pal(n=2, name = "Pastel1")
#mycol <- c("#4E6691", "#B8474D")
#mycol <- c("#67ccce", "#ed8b83")
mycol <- c("#C3E2EC", "#CECCE5")
a <- ggboxplot(df2, x="group", y="Shannon",fill="group", palette=mycol,
               legend="none", add="jitter", add.params=list(size=2, jitter=0.1, alpha=0.4,color = "gray50"), outlier.shape=NA  )+ #legend="none"不显示图例
  stat_compare_means(comparisons=list(c('BC', 'HC')),method="wilcox",label="p.signif")+
  theme(panel.grid.major = element_blank(),   # ← 修正
        panel.grid.minor = element_blank(),   # ← 保留
        axis.text.x=element_text(size=12,face = "bold",color="black", hjust=0.5),
        axis.title.x=element_blank(),
        axis.text.y=element_text(size=12,face = "bold",color="black",  hjust=0.5 ),
        axis.title.y=element_text(vjust=0.2, size=12,face = "bold"),
        text = element_text(size = 12,face = "bold"))
a
b <- ggboxplot(df2, x="group", y="Chao",fill="group", palette=mycol,
               legend="none", add="jitter", add.params=list(size=2, jitter=0.1, alpha=0.5, color = "gray50"), outlier.shape=NA  )+ #legend="none"不显示图例
  stat_compare_means(comparisons=list(c('BC', 'HC')),method="wilcox",label="p.signif")+
  theme(panel.grid.major = element_blank(),   # ← 修正
        panel.grid.minor = element_blank(),   # ← 保留
        axis.text.x=element_text(size=12,face = "bold",color="black", hjust=0.5),
        axis.title.x=element_blank(),
        axis.text.y=element_text(size=12,face = "bold",color="black",  hjust=0.5 ),
        axis.title.y=element_text(vjust=0.2, size=12,face = "bold"),
        text = element_text(size = 12,face = "bold"))

b

# 
# b <- ggviolin(df2, x="group", y="Richness",fill="group", palette=mycol,
#                legend="none", alpha=0.6, add="boxplot", outlier.shape=NA, ylim=c( -50, 200))+ 
#   stat_compare_means(method="t.test", mu= 2.72, label.y=300, label.x=2.2, label="p.format")+
#   stat_compare_means(comparisons=list(c('SZ', 'Healthy')),method="wilcox",label.y=190, label="p.signif")+
#   theme(panel.grid=element_line(color=NA),
#         panel.grid.minor=element_line(color=NA),
#         axis.text.x=element_text(size=10,color="black", hjust=0.5 ),
#         axis.title.x=element_blank(),
#         axis.text.y=element_text(size=10,color="black",  hjust=0.5 ),
#         axis.title.y=element_text(vjust=0.2, size=12))
# 
# c <- ggbarplot(df2, x="group", y="Ace",fill="group", palette=mycol,
#                legend="none", add="mean_se", outlier.shape=NA,ylim=c( 0, 90))+ 
#   scale_y_continuous(expand=c(0,0))+
#   #stat_compare_means(method="t.test", label.y=300, label.x=2.2, label="p.format")+
#   stat_compare_means(comparisons=list(c('SZ', 'Healthy')),method="wilcox", label="p.signif", label.y=80)+
#   theme(panel.grid=element_line(color=NA),
#         panel.grid.minor=element_line(color=NA),
#         axis.text.x=element_text(size=10,color="black", hjust=0.5 ),
#         axis.title.x=element_blank(),
#         axis.text.y=element_text(size=10,color="black",  hjust=0.5 ),
#         axis.title.y=element_text(vjust=0.2, size=12))

library("gridExtra")
library("cowplot")
plot_grid(a,b, d,labels=c("A","B","C"), ncol=3, nrow=1 )

ggsave("alpha_diversity.jpg",width=17, dpi=300, units = "cm" )
ggsave("alpha_diversity.pdf", plot = last_plot(), width = 17, dpi = 300, device = "pdf", units = "cm")
# 计算 Wilcoxon 检验并输出 p 值
wilcox_test_shannon <- wilcox.test(Shannon ~ group, data = df2)
wilcox_test_chao <- wilcox.test(Chao ~ group, data = df2)
# 输出检验统计量到控制台
cat("Wilcoxon test statistic for Shannon:", wilcox_test_shannon$statistic, "\n")
cat("Wilcoxon test statistic for Chao:", wilcox_test_chao$statistic, "\n")
# 输出 p 值到控制台
cat("Wilcoxon test p-value for Shannon:", wilcox_test_shannon$p.value, "\n")
cat("Wilcoxon test p-value for Chao:", wilcox_test_chao$p.value, "\n")

# 计算并输出每组的 Shannon 和 Chao 的均值
mean_values <- df2 %>%
  group_by(group) %>%
  summarise(Shannon_mean = mean(Shannon, na.rm = TRUE),
            Chao_mean = mean(Chao, na.rm = TRUE))

print(mean_values)



#β多样性分析 OTU在列，样本在行
# PCoA

# "#67ccce", "#ed8b83"
otu <- read.csv("BC_otu_rel.csv",header=T,sep=",",row.names=1, check.names = F)
# 移除常数列或全为零的列
otu <- otu[, apply(otu, 2, var) != 0]
otu.dist <- vegdist(otu, method = "bray")
#pcoa分析
pcoa <- cmdscale(otu.dist, eig=TRUE)
pc12 <- pcoa$points[, 1:2]
pc_importance <- round(pcoa$eig/sum(pcoa$eig)*100,digits=2)
pc12 <- as.data.frame(pc12)
pc12$samples <- row.names(pc12)
df3 <- left_join(pc12, groups, by = "samples")

# 进行 PERMANOVA 分析
permanova <- adonis2(otu.dist ~ group, data = df3)
permanova_p_value <- permanova$`Pr(>F)`[1]  # 获取 p 值

p <- ggplot(df3, aes(x=V1, y=V2, color=group))+
  geom_point(size=2,alpha=1)+
  scale_color_manual(values = c("#C3E2EC", "#CECCE5"))+
  theme_bw()+
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        #panel.border = element_rect(color = "black", fill = NA, linewidth = 1.2),
        axis.title = element_text(size = 12, face = "bold"),
        axis.text  = element_text(size = 12, face = "bold"),
        legend.text  = element_text(size = 12, face = "bold"),
        legend.position = c(0.98, 0.99),  # 调整图例位置为右上角
        legend.justification = c(1, 1),legend.title = element_blank(), text = element_text(size = 14, face = "bold"))+
  xlab(paste0("PC1(", pc_importance[1],"%)")) + ylab(paste0("PC2(", pc_importance[2],"%)"))+
  stat_ellipse(level=0.95,aes(fill=group),show.legend=FALSE,geom="polygon",alpha=0.1, color=NA)+
  scale_fill_manual(values = c("#92B9D1", "#A9A4D1"))+
  annotate("text", x = Inf, y = Inf, label = paste0("PERMANOVA p = ", format(permanova_p_value, digits = 4)), 
           hjust = 1.2, vjust = 38, size = 3, color = "black",fontface = "bold")  # 添加 PERMANOVA p 值

p <- p + coord_cartesian(clip = "off") +
  theme(plot.margin = margin(20, 30, 20, 20))

p
ggsave("beta_diversity.jpg", p, width=17, dpi=300, units = "cm" )
ggsave("beta_diversity.pdf", p, width = 17, dpi = 300, device = "pdf", units = "cm")





#物种组成图--属水平

# rm(list=ls())
# library(tidyverse)
# library(ggprism)
# library(vegan)
# otu <- read.csv("otu_table.csv",header=T,sep=",",row.names=1)
# otu <- as.data.frame(t(otu))
# tax <- read.csv("column_mapping.csv",header=T,sep=",",row.names=1)
# metadata<- read.csv("label.csv",header=T,sep=",")
# dat <- merge(x=otu,y=tax,by='row.names')
# 
# dat =dplyr::rename(dat,OTUID = Row.names) #修改行标题为OTUID
# write_csv(dat, "species.csv")
# ##按Genus水平分组汇总(根据自己需求更改要展示的物种水平)
# aa<-aggregate(dat[,2:ncol(otu)],by=list(dat$Genus),FUN=sum)
# row.names(aa)=aa$Group.1
# aa<-dplyr::select(aa,-Group.1)
# #根据行求和结果对数据排序
# order<-sort(rowSums(aa[,2:ncol(aa)]),index.return=TRUE,decreasing=T)
# #根据列求和结果对表格排序
# cc<-aa[order$ix,]
# ##只展示排名前十的物种，之后的算作Others(根据需求改要展示的物种数)
# dd <- rbind(colSums(cc[14:as.numeric(length(rownames(cc))),]),cc[14:1,])
# rownames(dd)[1]<-"Others"
# ##再与metadata合并
# bb<-merge(t(dd),dplyr::select(metadata,index,label),
#           by.x = "row.names",by.y ="index")
# ##宽数据变长数据
# kk<-tidyr::gather(bb,Genus,Abundance,-c(label,Row.names))
# #将未注释到的__也改为Others
# #kk$Genus<-ifelse(kk$Genus=='__','Others',kk$Genus)
# #根据Group,Genus分组运算
# hh <- kk %>%
#   group_by(label,Genus) %>%
#   dplyr :: summarise(Abundance=sum(Abundance))
# 
# # Calculate total abundance per label
# total_abundance <- hh %>%
#   group_by(label) %>%
#   summarize(total_abundance = sum(Abundance))
# 
# # Join the total abundance back to the original data
# data_with_total <- hh %>%
#   left_join(total_abundance, by = "label")
# 
# # Calculate the proportion of each genus within each label
# data_proportion <- data_with_total %>%
#   mutate(proportion = Abundance / total_abundance * 100)
# data_proportion$Genus = factor(data_proportion$Genus,order = T,levels = row.names(dd))
# mycol <- c("#C0E2FD","#FEC0C1","#CDC6FF",
#                    "#FDC0F7","#F3D8F1","#D6EBBF","#E1CAF7","#BFDCE2","#F8F0BE",
#                    "#BEEFBF","#F8C9C8","#C0E2D2",
#                    "#E9BFC0","#E3E3E3","#BFBFBF")
# 
# p1 <- ggplot(data_proportion,aes(x = label,y = proportion,fill = Genus, stratum = Genus, alluvium = Genus)) +
#   geom_stratum(width = 0.5, color='white')+
#   geom_alluvium(alpha = 0.5,
#                 width = 0.5,
#                 curve_type = "linear")+
#   geom_bar(position="fill",stat = "identity",width = 0.5) +
#   scale_fill_manual(values = mycol) +
#   labs(x='Group',y='Abundance(%)')+
#   scale_x_discrete(limits = c("Healthy","SZ"), labels = element_text(size = 7)) +
#   scale_y_continuous(labels = element_text(size = 7)) +
#   guides(fill=guide_legend(reverse = FALSE), title = element_text(size = 7)) +
#   ggprism::theme_prism()+
#   scale_y_continuous(expand = c(0,0))
# 
# # 保存组合图
# ggsave("species_diversity_Genus.jpg", width=17, dpi=300, units = "cm" )
# ggsave("species_diversity_Genus.pdf", width = 17, dpi = 300, device = "pdf", units = "cm")

rm(list=ls()) 

library(tidyverse)
library(ggprism)
library(vegan)
library(ggalluvial)

otu <- read.csv("BC_otu.csv", header = TRUE, sep = ",", row.names = 1)
otu <- as.data.frame(t(otu))
tax <- read.csv("BC_taxatable.csv", header = TRUE, sep = ",", row.names = 1)
metadata <- read.csv("BC_meta.csv", header = TRUE, sep = ",")
colnames(metadata)[1:2] <- c("index", "label")
dat <- merge(x = otu, y = tax, by = 'row.names')

dat <- dplyr::rename(dat, OTUID = Row.names) # 修改行标题为 OTUID
write_csv(dat, "species.csv")

## 按 Genus 水平分组汇总 (根据自己需求更改要展示的物种水平)
aa <- aggregate(dat[, 2:ncol(otu)], by = list(dat$Genus), FUN = sum)
row.names(aa) <- aa$Group.1
aa <- dplyr::select(aa, -Group.1)

# 根据行求和结果对数据排序
order <- sort(rowSums(aa[, 2:ncol(aa)]), index.return = TRUE, decreasing = TRUE)
# 根据列求和结果对表格排序
cc <- aa[order$ix,]

# 跳过以 "__" 结尾的物种，只选择前 10 名
top_genera <- rownames(cc)[!grepl("__$", rownames(cc))][1:10]

# 将其他物种归为 "Others"
others <- colSums(cc[!rownames(cc) %in% top_genera, ])

# 创建新的数据框，只包含前 10 名和 "Others"
dd <- rbind(cc[top_genera, ], Others = others)



# 再与 metadata 合并
bb <- merge(t(dd), dplyr::select(metadata, index, label),
            by.x = "row.names", by.y = "index")

## 宽数据变长数据
kk <- tidyr::gather(bb, Genus, Abundance, -c(label, Row.names))

# 根据 Group 和 Genus 分组运算
hh <- kk %>%
  group_by(label, Genus) %>%
  dplyr::summarise(Abundance = sum(Abundance))

# 重新计算每个标签的总丰度
total_abundance <- hh %>%
  group_by(label) %>%
  summarize(total_abundance = sum(Abundance))

# 将总丰度与原始数据合并
data_with_total <- hh %>%
  left_join(total_abundance, by = "label")

# 计算每个 Genus 在每个标签内的比例
data_proportion <- data_with_total %>%
  mutate(proportion = Abundance / total_abundance * 100)

# 设置 Genus 的因子顺序，以确保绘图时顺序正确
data_proportion$Genus <- factor(data_proportion$Genus, levels = c(top_genera, "Others"))

# 配色方案
#mycol <- c("#C0E2FD", "#FEC0C1", "#CDC6FF", "#FDC0F7", "#F3D8F1", "#D6EBBF",
#           "#E1CAF7", "#BFDCE2", "#F8F0BE", "#BEEFBF", "#BFBFBF")
mycol <- c("#C3E2EC", "#CECCE5", "#F2B5B5", "#8FC4C1", "#E8CB9F", 
           "#8CB0D9", "#DDA0DD", "#A3D2B2", "#E5A6C2", "#9CCBDA", 
           "#D0D0D0")
# 绘图
p1 <- ggplot(data_proportion, 
             aes(x = label, y = proportion, 
                 stratum = Genus, alluvium = Genus, fill = Genus)) +
  geom_flow(stat = "alluvium", lode.guidance = "rightleft", 
            color = "white", alpha = 0.5, width = 0.4) +
  geom_stratum(width = 0.4, color = "white") +
  scale_fill_manual(values = mycol, name = NULL) +
  labs(x = "Group", y = "Relative Abundance (%)",
       title = "Genus-level Stacked Plot") +
  theme_minimal() +
  theme(
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12,face = "bold"),
    legend.title = element_text(size = 12,face = "bold"),
    legend.text = element_text(size = 12,face = "bold"),
    axis.text = element_text(size = 12,face = "bold"),
    axis.title = element_text(size = 12,face = "bold"),
    plot.title = element_text(hjust = 0.4, size = 13, face = "bold")
  ) +
  scale_y_continuous(expand = c(0, 0))

p1

# 保存组合图
ggsave("species_diversity_Genus.jpg", p1, width = 17, dpi = 300, units = "cm")
ggsave("species_diversity_Genus.pdf", p1, width = 17, dpi = 300, device = "pdf", units = "cm")


#物种组成图--门水平

#rm(list=ls()) 
library(tidyverse)
library(ggprism)
library(vegan)
library(ggalluvial)
library(patchwork)
otu <- read.csv("BC_otu.csv",header=T,sep=",",row.names=1)
otu <- as.data.frame(t(otu))
tax <- read.csv("BC_taxatable.csv",header=T,sep=",",row.names=1)
metadata<- read.csv("BC_meta.csv",header=T,sep=",")
colnames(metadata)[1:2] <- c("index", "label")
dat <- merge(x=otu,y=tax,by='row.names')

dat =dplyr::rename(dat,OTUID = Row.names) #修改行标题为OTUID
write_csv(dat, "Phylum.csv")
##按Phylum水平分组汇总(根据自己需求更改要展示的物种水平)
aa<-aggregate(dat[,2:ncol(otu)],by=list(dat$Phylum),FUN=sum)

row.names(aa)=aa$Group.1
aa<-dplyr::select(aa,-Group.1)
#根据行求和结果对数据排序
order<-sort(rowSums(aa[,2:ncol(aa)]),index.return=TRUE,decreasing=T)
#根据列求和结果对表格排序
cc<-aa[order$ix,]
# 跳过以 "__" 结尾的物种，只选择前 10 名
top_genera <- rownames(cc)[!grepl("__$", rownames(cc))][1:10]

# 将其他物种归为 "Others"
others <- colSums(cc[!rownames(cc) %in% top_genera, ])

# 创建新的数据框，只包含前 10 名和 "Others"
dd <- rbind(cc[top_genera, ], Others = others)
##再与metadata合并
bb<-merge(t(dd),dplyr::select(metadata,index,label),
          by.x = "row.names",by.y ="index")
##宽数据变长数据
kk<-tidyr::gather(bb,Phylum,Abundance,-c(label,Row.names))
#将未注释到的__也改为Others
#kk$Phylum<-ifelse(kk$Phylum=='__','Others',kk$Phylum)
#根据Group,Genus分组运算
hh <- kk %>%
  group_by(label,Phylum) %>%
  dplyr :: summarise(Abundance=sum(Abundance))

 # Calculate total abundance per label
total_abundance <- hh %>%
  group_by(label) %>%
  summarize(total_abundance = sum(Abundance))

# Join the total abundance back to the original data
data_with_total <- hh %>%
  left_join(total_abundance, by = "label")

# Calculate the proportion of each genus within each label
data_proportion <- data_with_total %>%
  mutate(proportion = Abundance / total_abundance * 100)

data_proportion$Phylum = factor(data_proportion$Phylum,order = T,levels = c(top_genera, "Others"))



#mycol <- c("#C0E2FD","#FEC0C1","#CDC6FF",
#           "#FDC0F7","#F3D8F1","#D6EBBF","#E1CAF7","#BFDCE2","#F8F0BE",
#           "#BEEFBF","#F8C9C8","#C0E2D2",
#           "#F1B543","#E3E3E3","#BFBFBF")
mycol <- c("#C3E2EC", "#CECCE5", "#F2B5B5", "#8FC4C1", "#E8CB9F", 
           "#8CB0D9", "#DDA0DD", "#A3D2B2", "#E5A6C2", "#9CCBDA", 
           "#D0D0D0")
p2 <- ggplot(data_proportion, 
             aes(x = label, y = proportion, 
                 stratum = Phylum, alluvium = Phylum, fill = Phylum)) +
  geom_flow(stat = "alluvium", lode.guidance = "rightleft", 
            color = "white", alpha = 0.5, width = 0.4) +
  geom_stratum(width = 0.4, color = "white") +
  scale_fill_manual(values = mycol, name = NULL) +
  labs(x = "Group", y = "Relative Abundance (%)",
       title = "Phylum_level Stacked Plot") +
  theme_minimal() +
  theme(
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12,face = "bold"),
    legend.title = element_text(size = 12,face = "bold"),
    legend.text = element_text(size = 12,face = "bold"),
    axis.text = element_text(size = 12,face = "bold"),
    axis.title = element_text(size = 12,face = "bold"),
    plot.title = element_text(hjust = 0.4, size = 13, face = "bold")
  ) +
  scale_y_continuous(expand = c(0, 0))

p2

# 保存组合图

ggsave("species_diversity_Phylum.jpg", width=17, dpi=300, units = "cm" )
ggsave("species_diversity_Phylum.pdf", width = 17, dpi = 300, device = "pdf", units = "cm")




#进化分析和差异分析

rm(list=ls())
install.packages("pacman")
pacman::p_load(tidyverse,microeco,magrittr) #加载包

feature_table <- read.csv('BC_otu.csv', row.names = 1)
feature_table <- as.data.frame(t(feature_table))
sample_table <- read.csv('BC_meta.csv', row.names = 1)
tax_table <- read.csv('BC_taxatable.csv', row.names = 1)
# 创建microtable对象
dataset <- microtable$new(sample_table = sample_table,
                          otu_table = feature_table, 
                          tax_table = tax_table)
# 执行lefse分析
lefse <- trans_diff$new(dataset = dataset, 
                        method = "lefse", 
                        group = "Group", 
                        alpha = 0.05)
# 将 lefse$res_diff 保存为 CSV 文件
write.csv(lefse$res_diff, file = "lefse_results2.csv", row.names = FALSE)
# 需要调用ggtree包
library("ggtree")
# 绘制进化树图
a <- lefse$plot_diff_cladogram(
  use_taxa_num = 40,          # 使用的物种数量
  use_feature_num = 40,       # 使用的特征数量
  clade_label_level = 6,       # 显示的分类层级
  group_order = c("BC", "HC"), # 组的顺序
  color = c("#C3E2EC", "#CECCE5")
)
a1 <- a +
  theme(
    text = element_text(size = 15,face = "bold")
  )

ggsave("jinhuashu2.jpg", a1, width=30, height = 15, 
dpi=300, units = "cm" )
ggsave("jinhuashu2.pdf", a1, width = 25, height = 15, 
dpi = 300, device = "pdf", units = "cm")


rm(list=ls())
pacman::p_load(tidyverse,microeco,magrittr) #加载包



feature_table <- read.csv('BC_otu.csv', row.names = 1)
feature_table <- as.data.frame(t(feature_table))
sample_table <- read.csv('BC_meta.csv', row.names = 1)
tax_table <- read.csv('BC_taxatable.csv', row.names = 1)
# 创建microtable对象
dataset <- microtable$new(sample_table = sample_table,
                          otu_table = feature_table, 
                          tax_table = tax_table)
# 执行lefse分析
lefse <- trans_diff$new(dataset = dataset, 
                        method = "lefse", 
                        group = "Group", 
                        taxa_level = "Genus",
                        alpha = 0.05)

# 将 lefse$res_diff 保存为 CSV 文件
write.csv(lefse$res_diff, file = "lefse_results2.csv", row.names = FALSE)



library(dplyr)

# # 1. 读取 lefse 结果
# lefse <- read.csv("lefse_results2.csv", stringsAsFactors = FALSE)
# taxa_list <- lefse$Taxa
# 
# # 2. 读取丰度表
# abundance <- read.csv("BC_abundance.csv", check.names = FALSE)
# colnames(abundance)
# colnames(abundance) <- gsub("\\;", "|", colnames(abundance))
# colnames(abundance)
# # 第一列一般是 SampleID
# sample_col <- colnames(abundance)[1]
# 
# # 找到同时存在于丰度表中的 TAXA
# common_taxa <- intersect(taxa_list, colnames(abundance))
# 
# # 保留第一列 + TAXA列
# abundance_filtered <- abundance[, c(sample_col, common_taxa), drop = FALSE]
# 
# # 3. 读取 meta 数据
# meta <- read.csv("BC_meta.csv", stringsAsFactors = FALSE)
# 
# # 只保留 SampleID 和 Group
# meta_subset <- meta[, c(colnames(meta)[1], "Group")]
# colnames(abundance_filtered)
# colnames(meta_subset)
# # 4. 按样本ID合并
# merged <- merge(abundance_filtered, meta_subset,
#                 by = "SampleID",
#                 all.x = TRUE)
# # 5. 输出结果
# write.csv(merged, "BC_merged.csv", row.names = FALSE)
# 
# cat("BC_merged.csv 已生成\n")

# 需要调用ggtree包
library("ggtree")

# 绘制前30个具有最高LDA（log10）的分类单元的差异特征柱状图
p <- lefse$plot_diff_abund(use_number = 1:30, add_sig = T, coord_flip = F)+
  theme(panel.grid = element_blank())+
  scale_fill_manual(values = c("#C3E2EC", "#CECCE5"))+
  scale_color_manual(values = c("#C3E2EC", "#CECCE5"))

p

ggsave("zhifangtu2.jpg", p, width=45,height = 15, dpi=300, units = "cm", limitsize = FALSE )
ggsave("zhifangtu2.pdf", p, width =45, height = 15,dpi = 300, device = "pdf", units = "cm", limitsize = FALSE)

rm(list=ls())
pacman::p_load(tidyverse,microeco,magrittr) #加载包


feature_table <- read.csv('BC_otu.csv', row.names = 1)
feature_table <- as.data.frame(t(feature_table))
sample_table <- read.csv('BC_meta.csv', row.names = 1)
tax_table <- read.csv('BC_taxatable.csv', row.names = 1)
# 创建microtable对象
dataset <- microtable$new(sample_table = sample_table,
                          otu_table = feature_table, 
                          tax_table = tax_table)
# 执行lefse分析
lefse <- trans_diff$new(dataset = dataset, 
                        method = "lefse", 
                        group = "Group", 
                        taxa_level = "Genus",
                        alpha = 0.05)

# 将 lefse$res_diff 保存为 CSV 文件
write.csv(lefse$res_diff, file = "lefse_results.csv", row.names = FALSE)
# 需要调用ggtree包
library("ggtree")


# 绘制前30个具有最高LDA（log10）的分类单元的差异特征柱状图
p <- lefse$plot_diff_bar(use_number = 1:30, add_sig = T, coord_flip = F)+ theme(panel.grid = element_blank())+scale_fill_manual(values = c("#C3E2EC", "#CECCE5"))+
  scale_color_manual(values = c("#C3E2EC", "#CECCE5")) + 
  theme(legend.position = "none",
        plot.margin = margin(40, 40, 40, 40)
        ) # 去掉图例
 
p <- p + theme(text = element_text(size = 12,face = "bold"),
               axis.text.x = element_text(size = 14,face = "bold"))

p
ggsave("bar2.jpg", p, width=35, height=15, dpi=300, units = "cm" )
ggsave("bar2.pdf", p, width =35, height=15, dpi = 300, device = "pdf", units = "cm")
 
