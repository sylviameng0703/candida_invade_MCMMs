##############################α多样性1111######################
#设置工作目录
setwd("D:/microbiome/毕设/data/α多样性")

####需要加载vegan包和picante包，没有安装需要先安装
#install.packages("picante")
library(vegan)
library(picante)
library(ggplot2)
library(ggpubr)

#导入群落数据
# 导入群落数据
otu <- read.csv("D:/microbiome/毕设/data/α多样性/merged_reads_species sample_filtered.csv", header = T, row.names = 1, sep = ",", check.names = FALSE, fill = TRUE)
#otu=read.table("D:/SRHV/groupmerge1.csv" ,header=T,row.names = 1,sep = ",",check.names = FALSE)





#将otu数据转置
otu <-data.frame(t(otu),check.names = FALSE)

#alpha_res$Observed <- rowSums(otu > 0)
##计算 Chao 1指数
# alpha_res$Chao1 <- estimateR(otu)[2, ]
# # 计算Shannon 指数,通常使用e作为底数
# alpha_res$Shannon <- diversity(otu, index = 'shannon', base = exp(1))
# # Simpson指数分为经典 Simpson 指数和Gini-Simpson 指数，不过平时常用的 Simpson 指数即为 Gini-Simpson 指数
# # Gini-Simpson 指数代码
# alpha_res$Simpson <- diversity(otu, index = 'simpson')
# alpha_res$alpha_index <- alpha_res[,alpha_index]
# alpha_res <- na.omit(alpha_res)
#加载进化树文件
#tree <- read.tree('otu_tree.tre')

#计算方法一：
observed_species <- rowSums(otu > 0)
observed_species
# 计算 Chao 1指数
Chao1  <- estimateR(otu)[2, ]
Chao1

ACE  <- estimateR(otu)[4, ]

ACE

#Shannon 指数,通常使用2、e作为底数
#以e作为底数表示方法
Shannon <- diversity(otu, index = 'shannon', base = exp(1))
Shannon

#Simpson指数分为经典 Simpson 指数和Gini-Simpson 指数，不过平时常用的 Simpson 指数即为 Gini-Simpson 指数
#Gini-Simpson 指数代码
Gini_simpson  <- diversity(otu, index = 'simpson')
#经常使用
Gini_simpson
# #经典 Simpson 指数
# simpson_index <- 1 - Gini_simpson

goods_coverage <- 1 - rowSums(otu == 1) / rowSums(otu)
goods_coverage


result <- data.frame(observed_species, ACE, Chao1, Shannon, Gini_simpson, goods_coverage)

#将结果输出，保存在本地
write.csv(result, 'D:/microbiome/毕设/data/α多样性/alpha_diversity1.csv', quote = FALSE)

#将各样本进行分组，并进行画图，操作如下:

#group <- read.table("D:/VVC/bacteria/宏基因组物种比对/column_names_0.csv",sep = ",",header = T)
group <- read.table("D:/microbiome/毕设/data/α多样性/TTgroup.txt", sep = "\t", header = TRUE)




######################## 数据整理 ########################

library(ggplot2)
library(reshape2)
library(ggpubr)
library(dplyr)

# 1. 读取 alpha 多样性数据
alpha_res <- read.csv(
  "D:/microbiome/毕设/data/α多样性/alpha_diversity1.csv",
  check.names = FALSE
)

# 2. 读取分组信息
group <- read.table(
  "D:/microbiome/毕设/data/α多样性/TTgroup.txt",
  sep = "\t",
  header = TRUE,
  stringsAsFactors = FALSE
)

colnames(group) <- c("SampleID", "Group")

# 3. 合并数据
alpha_combined <- merge(
  alpha_res,
  group,
  by.x = "X",
  by.y = "SampleID"
)

# 设置分组顺序
alpha_combined$Group <- factor(
  alpha_combined$Group,
  levels = c("H", "V", "Z")
)

# 检查各组样本数量
print(table(alpha_combined$Group))

# 4. 转换成长格式
alpha_long <- melt(
  alpha_combined,
  id.vars = "Group",
  measure.vars = c(
    "observed_species",
    "ACE",
    "Chao1",
    "Shannon",
    "Gini_simpson",
    "goods_coverage"
  ),
  variable.name = "index",
  value.name = "value"
)


######################## BH校正统计分析 ########################

# 设置两两比较组
comparisons <- list(
  c("H", "V"),
  c("H", "Z"),
  c("V", "Z")
)

# 每个指标分别进行 Wilcoxon 两两比较
# 使用 Benjamini-Hochberg 方法校正 P 值

alpha_stats <- alpha_long %>%
  group_by(index) %>%
  group_modify(~ {
    
    compare_means(
      value ~ Group,
      data = .x,
      comparisons = comparisons,
      method = "wilcox.test",
      p.adjust.method = "BH"
    )
    
  }) %>%
  ungroup()

alpha_stats <- alpha_stats %>%
  mutate(
    p.adj.signif = case_when(
      p.adj < 0.0001 ~ "****",
      p.adj < 0.001  ~ "***",
      p.adj < 0.01   ~ "**",
      p.adj < 0.05   ~ "*",
      TRUE           ~ "ns"
    )
  )

# 查看结果
print(alpha_stats)

# 重新导出结果
write.csv(
  alpha_stats,
  "D:/microbiome/毕设/data/α多样性/alpha_diversity_pairwise_BH.csv",
  row.names = FALSE
)

######################## 上排：Richness ########################

# 提取 Richness 指标
richness <- subset(
  alpha_long,
  index %in% c(
    "observed_species",
    "ACE",
    "Chao1"
  )
)

# 修改指标名称
richness$index <- factor(
  richness$index,
  levels = c(
    "observed_species",
    "ACE",
    "Chao1"
  ),
  labels = c(
    "Observed species",
    "ACE",
    "Chao1"
  )
)

# 绘制 Richness 箱线图
p_top <- ggplot(
  richness,
  aes(
    x = Group,
    y = value,
    fill = Group
  )
) +
  
  geom_boxplot(width = 0.6) +
  
  facet_wrap(
    ~ index,
    scales = "free_y",
    nrow = 1
  ) +
  
  # log10纵坐标
  scale_y_log10() +
  
  scale_fill_manual(values = c(
    H = "#59A14F",
    V = "#F28E2B",
    Z = "#E15759"
  )) +
  
  labs(
    x = NULL,
    y = "Richness index"
  ) +
  
  theme_classic(base_size = 13) +
  
  theme(
    legend.position = "none",
    strip.background = element_blank(),
    strip.text = element_text(
      face = "bold",
      size = 12
    ),
    axis.title.y = element_text(face = "bold"),
    axis.text = element_text(color = "black")
  )

# 显示图形
print(p_top)

# 保存 PDF
ggsave(
  "D:/microbiome/毕设/data/α多样性/Figure21_Richness_log_BH.pdf",
  p_top,
  width = 9,
  height = 4,
  dpi = 600
)


######################## 下排：Diversity ########################

# 提取 Diversity 指标
diversity <- subset(
  alpha_long,
  index %in% c(
    "Shannon",
    "Gini_simpson",
    "goods_coverage"
  )
)

# 修改指标名称
diversity$index <- factor(
  diversity$index,
  levels = c(
    "Shannon",
    "Gini_simpson",
    "goods_coverage"
  ),
  labels = c(
    "Shannon",
    "Gini-Simpson",
    "Good's coverage"
  )
)

# 绘制 Diversity 箱线图
p_bottom <- ggplot(
  diversity,
  aes(
    x = Group,
    y = value,
    fill = Group
  )
) +
  
  geom_boxplot(width = 0.6) +
  
  facet_wrap(
    ~ index,
    scales = "free_y",
    nrow = 1
  ) +
  
  scale_fill_manual(values = c(
    H = "#59A14F",
    V = "#F28E2B",
    Z = "#E15759"
  )) +
  
  labs(
    x = NULL,
    y = "Diversity index"
  ) +
  
  theme_classic(base_size = 13) +
  
  theme(
    legend.position = "none",
    strip.background = element_blank(),
    strip.text = element_text(
      face = "bold",
      size = 12
    ),
    axis.title.y = element_text(face = "bold"),
    axis.text = element_text(color = "black")
  )

# 显示图形
print(p_bottom)

# 保存 PDF
ggsave(
  "D:/microbiome/毕设/data/α多样性/Figure22_Diversity_BH.pdf",
  p_bottom,
  width = 9,
  height = 4,
  dpi = 600
)
