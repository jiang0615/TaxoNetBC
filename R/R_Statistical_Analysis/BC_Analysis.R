library(dplyr)
library(readr)
library(stringr)
library(KEGGREST)
library(ggplot2)
library(patchwork)
library(ggalluvial)

 #读取文件
df <- read.csv("Mic_Mety.csv",stringsAsFactors = FALSE)
features <- read.csv("features.csv",stringsAsFactors = FALSE)
colnames(df)[2] <- "Genus"
colnames(df)[1] <- "Sample_id"

#代谢物的数量
length(unique(df$Metabolite))

#菌数量
length(unique(df$Genus))


genus_count <- df %>%
  distinct(Genus, Metabolite) %>%      # 去除重复的菌-代谢物组合
  group_by(Genus) %>%
  summarise(
    Metabolite_Number = n(),
    .groups = "drop"
  )

lefse <- unique(na.omit(features[[1]]))
pfi <- unique(na.omit(features[[2]]))

genus_count$Group <- ifelse(
  genus_count$Genus %in% lefse &
    genus_count$Genus %in% pfi,
  "Both",
  ifelse(
    genus_count$Genus %in% lefse,
    "LEfSe",
    "PFI"
  )
)

###补充GROUP列
genus_group <- genus_count %>%
  select(Genus, Group)

df_features <- df %>%
  left_join(genus_group, by = "Genus")

top10 <- genus_count %>%
  arrange(desc(Metabolite_Number)) %>%
  slice_head(n = 10)

p1 <- ggplot(top10,aes(x = Genus,y = Metabolite_Number,fill = Group)) +
  geom_col(width = 0.7) +
  scale_fill_manual(values = c(
    "PFI" = "#C3E2EC",      
    "LEfSe" = "#CECCE5",       
    "Both" = "#C9E4C5"      
  )) +
  labs(x = "",y = "Number of unique metabolites",fill = "") +
  theme_classic(base_size = 10) +
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.15))
  )+
  theme(axis.text.x = element_text(angle = 45,hjust = 1,vjust = 1,size = 14,face = "bold",color = "black"),
        axis.text.y = element_text(size = 14,face = "bold",color = "black"),
        axis.title.x = element_text(size = 14,face = "bold",color = "black"),
        axis.title.y = element_text(size = 14,face = "bold",color = "black"),
        legend.text = element_text(size = 12,color = "black"),
        legend.title = element_text(size = 14,face = "bold",color = "black"),
        legend.position = c(0.98, 0.98),
        legend.justification = c(1, 1)
  )
p1
ggsave("Top10_Genus.jpg", p1, width=17, height = 12, dpi=300, units = "cm" )
ggsave("Top10_Genus.pdf", p1, width = 17, height = 12, dpi = 300, device = "pdf", units = "cm")


#统计代谢物关联的菌数量
metabolite_count <- df %>%
  distinct(Genus, Metabolite) %>%      # 去除重复的“菌-代谢物”关系
  group_by(Metabolite) %>%            #按照代谢物进行分组
  summarise(
    Frequency = n(),                   # 关联菌的数量
    .groups = "drop"
  )

 #获得LEfSe和PFI筛选得到的菌
lefse <- unique(features[[1]])
pfi   <- unique(features[[2]])

#给每一个菌打上标签
df$Group <- ifelse(
  df$Genus %in% lefse & df$Genus %in% pfi,
  "Both",
  ifelse(
    df$Genus %in% lefse,
    "LEfSe",
    "PFI"
  )
)

#给代谢物确定分组
metabolite_group <- df %>%
  distinct(Genus, Metabolite, Group) %>%
  group_by(Metabolite) %>%
  summarise(
    Group = case_when(
      all(Group == "Both") ~ "Both",
      any(Group == "Both") ~ "Both",
      any(Group == "LEfSe") & any(Group == "PFI") ~ "Both",
      any(Group == "LEfSe") ~ "LEfSe",
      any(Group == "PFI") ~ "PFI"
    ),
    .groups = "drop"
  )

metabolite_count <- left_join(
  metabolite_count,
  metabolite_group,
  by = "Metabolite"
)%>%
  arrange(desc(Frequency))

top10_meta <- metabolite_count %>%
  arrange(desc(Frequency)) %>%
  slice_head(n = 10)

top10_meta$Metabolite <- factor(
  top10_meta$Metabolite,
  levels = c(
    top10_meta$Metabolite[-1],
    top10_meta$Metabolite[1]
  )
)


p2 <- ggplot(top10_meta,aes(x = Metabolite,y = Frequency)) +
  geom_col(width = 0.7,fill = "#C9E4C5") +
  labs(x = "",y = "Number of unique metabolites",fill = NULL) +
  scale_x_discrete(
    labels = function(x) str_wrap(x, width = 15)
  ) +
  theme_classic(base_size = 10) +
  scale_y_continuous(
    breaks = seq(0, max(top10_meta$Frequency), by = 2),
    expand = expansion(mult = c(0, 0.15))
  )+
  theme(axis.text.x = element_text(angle = 45,hjust = 1,vjust = 1,size = 14,face = "bold",color = "black"),
        axis.text.y = element_text(size = 14,face = "bold",color = "black"),
        axis.title.x = element_text(size = 14,face = "bold",color = "black"),
        axis.title.y = element_text(size = 14,face = "bold",color = "black"),
        legend.text = element_text(size = 12,color = "black"),
        legend.title = element_text(size = 14,face = "bold",color = "black"),
        legend.position = c(0.98, 0.98),
        legend.justification = c(1, 1)
  )
p2

ggsave("Top10_metabolite.jpg", p2, width=17,height = 12, dpi=300, units = "cm" )
ggsave("Top10_metabolite.pdf", p2, width = 17,height = 12, dpi = 300, device = "pdf", units = "cm")

##菌-代谢 桑基图
df_top <- df_features %>%
  filter(
    Genus %in% top10$Genus &
      Metabolite %in% top10_meta$Metabolite
  ) %>%
  select(Genus, Metabolite, Group)

corLodes <- to_lodes_form(df_top,axes = 1:2, id ="Cohort")

corLodes$x <- ifelse(corLodes$x == "Genus", 1, 4)

p3 <- ggplot(corLodes, aes(x = x, stratum = stratum, alluvium = Cohort)) +
  geom_flow(aes(fill = Group), width = 1, alpha = 0.7, color = "white") +
  geom_stratum(width = 1, color = "white", fill = "grey95") +
  geom_text(stat = "stratum",aes(label = stringr::str_wrap(after_stat(stratum), width = 12)),size = 3,lineheight = 0.9) +
  scale_fill_manual(values = c("LEfSe" = "#CECCE5", "PFI" = "#C3E2EC","Both" ="#C9E4C5" )) +
  scale_x_continuous(breaks = c(1, 4),labels = c("Genus", "Metabolite"),expand = expansion(mult = c(0.05, 0.05))) +
  theme_classic(base_size = 10) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 10, face = "bold"),
    legend.position = "top",
    legend.direction = "horizontal",
    legend.justification = "center",
    legend.key.width = unit(0.35, "cm"),
    legend.key.height = unit(0.35, "cm"),
    legend.spacing.y = unit(0.05, "cm"),
    legend.box.spacing = unit(0.05, "cm"),   # 图例与图之间的距离
    legend.margin = margin(0, 0, 0, -5),
    legend.box.margin = margin(0, 0, 0, 0),
    plot.margin = margin(5, 5, 5, 5),
    axis.title = element_blank(),
    axis.text.x = element_text(size = 10,face = "bold",color = "black"),
    legend.text = element_text(size = 10,color = "black"),
    legend.title = element_text(size = 10,face = "bold",color = "black"),
    axis.ticks = element_blank(),
    axis.line = element_blank(),
    axis.text.y = element_blank(),
    panel.grid = element_blank()
    
  ) +
  labs(fill = "Selection Method", title = "Layered Sankey Diagram of Genus–Metabolite Associations")

p3

ggsave("Microbe–Metabolite.jpg", p3, width = 17, height = 7, dpi = 300, units = "cm")
ggsave("Microbe–Metabolite.pdf", p3, width = 17, height = 7, dpi = 300, device = "pdf", units = "cm")


##菌—宿主基因

rm(list=ls())
library(dplyr)
library(readr)
library(stringr)
library(KEGGREST)
library(ggplot2)
library(patchwork)
library(ggalluvial)

#读取文件
df_Gene <- read.csv("Mic_Gen.csv",stringsAsFactors = FALSE)
features <- read.csv("features.csv",stringsAsFactors = FALSE)
colnames(df_Gene)[2] <- "Genus"
colnames(df_Gene)[1] <- "Sample_id"

#宿主基因的数量
length(unique(df_Gene$Gene))

#菌数量
length(unique(df_Gene$Genus))


genus_count <- df_Gene %>%
  distinct(Genus, Gene) %>%      # 去除重复的菌-宿主基因组合
  group_by(Genus) %>%
  summarise(
    Gene_Number = n(),
    .groups = "drop"
  )

lefse <- unique(na.omit(features[[1]]))
pfi <- unique(na.omit(features[[2]]))

genus_count$Group <- ifelse(
  genus_count$Genus %in% lefse &
    genus_count$Genus %in% pfi,
  "Both",
  ifelse(
    genus_count$Genus %in% lefse,
    "LEfSe",
    "PFI"
  )
)

###补充GROUP列
genus_group <- genus_count %>%
  select(Genus, Group)

df_features <- df_Gene %>%
  left_join(genus_group, by = "Genus")

top10 <- genus_count %>%
  arrange(desc(Gene_Number)) %>%
  slice_head(n = 10)

p1 <- ggplot(top10,aes(x = Genus,y = Gene_Number,fill = Group)) +
  geom_col(width = 0.7) +
  scale_fill_manual(values = c(
    "PFI" = "#C3E2EC",      
    "LEfSe" = "#CECCE5",       
    "Both" = "#C9E4C5"      
  )) +
  labs(x = "",y = "Number of unique Genes",fill = "") +
  theme_classic(base_size = 10) +
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.15))
  )+
  theme(axis.text.x = element_text(angle = 45,hjust = 1,vjust = 1,size = 14,face = "bold",color = "black"),
        axis.text.y = element_text(size = 14,face = "bold",color = "black"),
        axis.title.x = element_text(size = 14,face = "bold",color = "black"),
        axis.title.y = element_text(size = 14,face = "bold",color = "black"),
        legend.text = element_text(size = 12,color = "black"),
        legend.title = element_text(size = 14,face = "bold",color = "black"),
        legend.position = c(0.98, 0.98),
        legend.justification = c(1, 1)
  )
p1
ggsave("Top10_Genus_Genes.jpg", p1, width=17,height = 12, dpi=300, units = "cm" )
ggsave("Top10_Genus_Genes.pdf", p1, width = 17,height = 12, dpi = 300, device = "pdf", units = "cm")


#统计代谢物关联的菌数量
Gene_count <- df_Gene %>%
  distinct(Genus, Gene) %>%      # 去除重复的“菌-宿主基因”关系
  group_by(Gene) %>%            #按照宿主基因进行分组
  summarise(
    Frequency = n(),                   # 关联菌的数量
    .groups = "drop"
  )

#获得LEfSe和PFI筛选得到的菌
lefse <- unique(features[[1]])
pfi   <- unique(features[[2]])

#给每一个菌打上标签
df_Gene$Group <- ifelse(
  df_Gene$Genus %in% lefse & df_Gene$Genus %in% pfi,
  "Both",
  ifelse(
    df_Gene$Genus %in% lefse,
    "LEfSe",
    "PFI"
  )
)

#给宿主基因确定分组
Gene_group <- df_Gene %>%
  distinct(Genus, Gene, Group) %>%
  group_by(Gene) %>%
  summarise(
    Group = case_when(
      all(Group == "Both") ~ "Both",
      any(Group == "Both") ~ "Both",
      any(Group == "LEfSe") & any(Group == "PFI") ~ "Both",
      any(Group == "LEfSe") ~ "LEfSe",
      any(Group == "PFI") ~ "PFI"
    ),
    .groups = "drop"
  )

Gene_count <- left_join(
  Gene_count,
  Gene_group,
  by = "Gene"
)%>%
  arrange(desc(Frequency))

top10_meta <- Gene_count %>%
  arrange(desc(Frequency)) %>%
  slice_head(n = 10)


p2 <- ggplot(top10_meta,aes(x = Gene,y = Frequency)) +
  geom_col(width = 0.7,fill = "#C9E4C5") +
  labs(x = "",y = "Number of unique Genus",fill = NULL) +
  theme_classic(base_size = 10) +
  scale_y_continuous(
    breaks = seq(0, max(top10_meta$Frequency), by = 2),
    expand = expansion(mult = c(0, 0.15))
  )+
  theme(axis.text.x = element_text(angle = 45,hjust = 1,vjust = 1,size = 14,face = "bold",color = "black"),
        axis.text.y = element_text(size = 14,face = "bold",color = "black"),
        axis.title.x = element_text(size = 14,face = "bold",color = "black"),
        axis.title.y = element_text(size = 14,face = "bold",color = "black"),
        legend.text = element_text(size = 12,color = "black"),
        legend.title = element_text(size = 14,face = "bold",color = "black"),
        legend.position = c(0.98, 0.98),
        legend.justification = c(1, 1)
  )
p2

ggsave("Top10_Gene.jpg", p2, width=17,height = 12, dpi=300, units = "cm" )
ggsave("Top10_Gene.pdf", p2, width = 17, height = 12,dpi = 300, device = "pdf", units = "cm")

##菌-宿主基因 桑基图
df_top <- df_features %>%
  filter(
    Genus %in% top10$Genus &
      Gene %in% top10_meta$Gene
  ) %>%
  select(Genus, Gene,Alteration, Group)
corLodes <- to_lodes_form(df_top, axes = 1:3, id = "Cohort")

corLodes$x <- dplyr::case_when(corLodes$x == "Genus" ~ 1,
  corLodes$x == "Gene" ~ 3,
  corLodes$x == "Alteration" ~ 5)


p3 <- ggplot(corLodes, aes(x = x, stratum = stratum, alluvium = Cohort)) +
  geom_flow(aes(fill = Group), width = 0.7, alpha = 0.7, color = "white") +
  geom_stratum(width = 0.7, color = "white", fill = "grey95") +
  geom_text(stat = "stratum",aes(label = stringr::str_wrap(after_stat(stratum), width = 12)),size = 3,lineheight = 0.9) +
  scale_fill_manual(values = c("LEfSe" = "#CECCE5", "PFI" = "#C3E2EC","Both" ="#C9E4C5" )) +
  scale_x_continuous(breaks = c(1, 3, 5),labels = c("Genus", "Gene", "Alteration"),expand = expansion(mult = c(0.08, 0.08))) +
  theme_classic(base_size = 10) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 10, face = "bold"),
    legend.position = "top",
    legend.direction = "horizontal",
    legend.justification = "center",
    legend.key.width = unit(0.35, "cm"),
    legend.key.height = unit(0.35, "cm"),
    legend.spacing.y = unit(0.05, "cm"),
    legend.box.spacing = unit(0.05, "cm"),   # 图例与图之间的距离
    legend.margin = margin(0, 0, 0, -5),
    legend.box.margin = margin(0, 0, 0, 0),
    plot.margin = margin(5, 5, 5, 5),
    axis.title = element_blank(),
    axis.text.x = element_text(size = 10,face = "bold",color = "black"),
    legend.text = element_text(size = 10,color = "black"),
    legend.title = element_text(size = 10,face = "bold",color = "black"),
    axis.ticks = element_blank(),
    axis.line = element_blank(),
    axis.text.y = element_blank(),
    panel.grid = element_blank()
    
  ) +
  labs(fill = "Selection Method", title = "Layered Sankey Diagram of Genus–Gene Associations")

p3


ggsave("Genus–Gene.jpg", p3, width = 17, height = 7, dpi = 300, units = "cm")
ggsave("Genus–Gene.pdf", p3, width = 17, height = 7, dpi = 300, device = "pdf", units = "cm")
