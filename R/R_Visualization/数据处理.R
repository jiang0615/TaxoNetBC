
rm(list = ls())  #清空环境变量

library(tidyr)
library(readxl)
library(dplyr)
library(tidyverse)  
library(readxl)

data <- read.csv("BC_level-6.csv", header = TRUE,row.names = 1,stringsAsFactors = FALSE,check.names = FALSE)

#删除blank（10个）
#data <- data[!grepl("blank", rownames(data), ignore.case = TRUE), ]

# 删除测序深度不够的样本（总菌数 < 1000）
sample_sums <- rowSums(data)
data <- data[sample_sums >= 1000, ]

#转化为相对丰度
rel_abun <- sweep(data, 1, rowSums(data), FUN = "/")

#过滤低丰度菌（全体样本平均相对丰度 < 0.01% 即 0.0001）
mean_abun <- colMeans(rel_abun)
rel_abun <- rel_abun[, mean_abun >= 0.0001, drop = FALSE]

#删除流行率（prevalence）低于10%的菌
#    流行率 = 在多少比例的样本中相对丰度 > 0
prevalence <- colSums(rel_abun > 0) / nrow(rel_abun)
rel_abun <- rel_abun[, prevalence >= 0.10, drop = FALSE]

#筛选绝对丰度表,使与相对丰度表列相同
data_matched <- data[, colnames(data) %in% colnames(rel_abun)]

 #保存过滤后的相对丰度表和绝对丰度表
write.csv(rel_abun,
          file = "BC_rel_abundance.csv",
          row.names = TRUE)
write.csv(data_matched,
          file = "BC_abundance.csv",
          row.names = TRUE)


#菌转化为OTU
#获得OTU与taxon对应表
column_names <- colnames(rel_abun)
# 创建新的数据框OTUtable，包含一列名为taxon
OTUtable <- data.frame(taxon = column_names)
OTUtable <- cbind(OTU = paste0("OTU", 1:nrow(OTUtable)), OTUtable)

write.csv(OTUtable,
          file = "BC_otu_id.csv",
          row.names = FALSE)


# 创建一个映射表，将taxon映射到OTU
mapping <- setNames(OTUtable$OTU, OTUtable$taxon)

otu_rel_table <- rel_abun
# 使用映射表修改data的列名
colnames(otu_rel_table) <- mapping[colnames(otu_rel_table)]
colnames(data_matched) <- mapping[colnames(data_matched)]
#转置
otu_rel_table <- as.data.frame(otu_rel_table)
data_matched <- as.data.frame(data_matched)

write.csv(otu_rel_table,
          file = "BC_otu_rel.csv",
          row.names = TRUE)

write.csv(data_matched,
          file = "BC_otu.csv",
          row.names = TRUE)

#拆分
taxatable <- OTUtable

# 拆分 taxon 列
taxatable <- OTUtable %>%
  separate(taxon,
           into = c("Domain", "Phylum", "Class", "Order", "Family", "Genus"),
           sep = ";",
           fill = "right",  # 如果有缺失值用 NA 填补
           remove = TRUE)
write.csv(taxatable,
          file = "BC_taxatable.csv",
          row.names = FALSE)


metadata <- read_excel("BC_metadata.xlsx", sheet = 1, col_names = TRUE)
metadata <- metadata[, 1:2]

metadata <- metadata %>%
  rename(SampleID = names(.)[1], Group = names(.)[2]) #%>%  # 重命名第一列和第二列
  select(SampleID, Group)  # 仅保留重命名后的两列


#metadata <- metadata %>%
#  filter(!grepl("blank", Group, ignore.case = TRUE))
metadata <- metadata %>%
  filter(SampleID %in% rownames(data_matched))

colnames(metadata)[1] <- "SampleID"

write.csv(metadata,
          file = "BC_meta.csv",
          row.names = FALSE)
