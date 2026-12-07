library(phyloseq)
library(BiocManager)
library(MicrobiotaProcess)
library(vegan)
library(picante)
library(ggplot2)
library(ggpubr)
library(multcomp)
library(patchwork)
library(dplyr)
library(ggtext)

packageVersion("ggplot2")
# 1️⃣ 读取物种丰度表（行名是物种）
abund_mat <- read.csv(
  "D:/microbiome/毕设/data/贝塔多样性/merged_reads_species all.csv",
  row.names = 1,
  check.names = FALSE
)

# 2️⃣ 读取要筛选的样本列表
sample_df <- read.csv("D:/microbiome/毕设/data/贝塔多样性/sample_filtered.csv")

# 提取样本名向量
samples_keep <- sample_df$sample

# 3️⃣ 检查哪些样本在丰度表中存在（防止拼写/缺失问题）
samples_keep <- intersect(samples_keep, colnames(abund_mat))

# 4️⃣ 挑选对应样本的物种丰度数据
abund_mat_filtered <- abund_mat[, samples_keep, drop = FALSE]

# 5️⃣ 查看结果
dim(abund_mat_filtered)
head(abund_mat_filtered[, 1:min(5, ncol(abund_mat_filtered))])

write.csv(abund_mat_filtered, "D:/microbiome/毕设/data/贝塔多样性/merged_reads_species sample_filtered.csv")

# Load your data
data <- read.csv("D:/microbiome/毕设/data/贝塔多样性/merged_reads_species sample_filtered.csv" ,header=T,row.names = 1,sep = ",",check.names = FALSE)

data <- t(data) %>% data.frame()
group <- substr(rownames(data), 1,1) %>%as.data.frame()
rownames(group) <- rownames(data)
names(group) <- "group"

# Apply Hellinger transformation
data.h <- decostand(data, method = "hellinger")

# Calculate Bray-Curtis distance and check for NA values
#有样本不存在所有细菌/真菌/病毒时
empty_rows <- which(rowSums(data.h) == 0)
empty_rows  # 显示空行的行号
#如果有空行
#data.h <- data.h + 1e-10  # 极小值避免零
# Calculate Bray-Curtis distance and check for NA values
distance_matrix <- vegdist(data.h, method = "bray")
pcoa <- pcoa(distance_matrix, correction = "none", rn = NULL)
PC1 = pcoa$vectors[,1]
PC2 = pcoa$vectors[,2]
pcoadata <- data.frame(rownames(pcoa$vectors),
                       PC1,PC2,group["group"])
colnames(pcoadata) <-c("sample","PC1","PC2","group")

pcoadata$group <- factor(pcoadata$group)
str(pcoadata)
yf <- pcoadata
yd1 <- yf %>% group_by(group) %>% summarise(Max = max(PC1))
yd2 <- yf %>% group_by(group) %>% summarise(Max = max(PC2))
yd1$Max <- yd1$Max + max(yd1$Max)*0.1
yd2$Max <- yd2$Max + max(yd2$Max)*0.1

res1 <- aov(PC1~group,data = pcoadata) %>% 
  glht(linfct=mcp(group="Tukey")) %>% cld(alpah=0.05)
res2 <- aov(PC2~group,data = pcoadata) %>% 
  glht(linfct=mcp(group="Tukey")) %>% cld(alpah=0.05)

test <- data.frame(PC1 = res1$mcletters$Letters,PC2 = res2$mcletters$Letters,
                   yd1 = yd1$Max,yd2 = yd2$Max,group = yd1$group)
test$group <- as.factor(test$group)
##p1 <- ggplot(pcoadata, aes(PC1, PC2)) +
##geom_point(aes(colour=group),size=2.5)+
##stat_ellipse(aes(colour=group),level=0.95,show.legend=F,linetype="dotted")+
##labs(x=(floor(pcoa$values$Relative_eig[1]*100)) %>% 
##       paste0("PCo1 ( ", ., "%", " )"),
##     y=(floor(pcoa$values$Relative_eig[2]*100)) %>% 
##       paste0("PCo2 ( ", ., "%", " )")) +
##theme(text=element_text(size=12))+
##geom_vline(aes(xintercept = 0),linetype="dotted")+
##geom_hline(aes(yintercept = 0),linetype="dotted")+
##scale_fill_manual(values = c("H" = "#a3d393", "V" = "#db6968"))+
##theme(panel.background = element_rect(fill='white', colour='black'),
##      axis.title.x=element_text(colour='black', size=12),
##      axis.title.y=element_text(colour='black', size=12),
##      axis.text=element_text(colour='black',size=12),
##      legend.title=element_blank(),
##      legend.key.height=unit(0.6,"cm"),
##      legend.position = c(0.75, 0.95),legend.direction = "horizontal")+
##geom_text(aes(label = sample))####显示标签
##p1


#BEBBD5，lightblue，#F0CDB4
p1 <- ggplot(pcoadata, aes(PC1, PC2)) +
  geom_point(aes(colour = group),size = 2.8)+
  stat_ellipse(aes(colour = group),level = 0.95,show.legend = F,linetype = "dotted")+
  labs(x=(floor(pcoa$values$Relative_eig[1]*100)) %>% 
         paste0("PCo1 ( ",., "%", " )"),
       y=(floor(pcoa$values$Relative_eig[2]*100)) %>% 
         paste0("PCo2 ( ",., "%", " )")
       #title = "Eukaryotes"
       )+
  theme(text = element_text(size = 12))+
  geom_vline(aes(xintercept = 0),linetype = "dotted")+
  geom_hline(aes(yintercept = 0),linetype = "dotted")+
  scale_fill_manual(values = c("H" = "#59A14F","V" = "#F28E2B", "Z" = "#E15759","S" = "#FEC44F", "C" = "#4EB3D3"))+
  theme(panel.background = element_rect(fill='white', colour='black'),
        axis.title.x = element_text(colour='black', size = 12, face = "bold"),
        axis.title.y = element_text(colour='black', size = 12, face = "bold"),
        axis.text = element_text(colour='black',size = 12),
        legend.title = element_blank(),
        legend.key.height = unit(0.6,"cm"),
        legend.position = c(0.85, 0.1),legend.direction = "horizontal") + #+geom_text(aes(label = sample)) +
  scale_colour_manual(values = c("H" = "#59A14F","V" = "#F28E2B", "Z" = "#E15759","S" = "#FEC44F", "C" = "#4EB3D3"))
p1




p2 <- ggplot(pcoadata,aes(group,PC1)) +
  geom_boxplot(aes(fill = group))+
  scale_fill_manual(values = c("H" = "#59A14F","V" = "#F28E2B", "Z" = "#E15759","S" = "#FEC44F", "C" = "#4EB3D3"))+
  geom_jitter(shape=16,size=1.5,position=position_jitter(0.2))+
  geom_text(data = test,aes(x = group,y = yd1,label = PC1),
            size = 5,color = "black",fontface = "plain")+
  theme(panel.background = element_rect(fill='white',
                                        colour='black'))+
  theme(axis.ticks.length = unit(0.4,"lines"), 
        axis.ticks = element_line(color='black'),
        axis.line = element_line(colour = "black"), 
        axis.title.x=element_blank(),
        axis.title.y=element_blank(),
        axis.text.y=element_text(colour='black',size=12,face = "plain"),
        axis.text.x=element_blank(),
        legend.position = "none")+coord_flip()
p3 <- ggplot(pcoadata,aes(group,PC2)) +
  geom_boxplot(aes(fill = group)) +
  scale_fill_manual(values = c("H" = "#59A14F","V" = "#F28E2B", "Z" = "#E15759","S" = "#FEC44F", "C" = "#4EB3D3"))+
  geom_jitter(shape=16,size=1.5,position=position_jitter(0.2))+
  geom_text(data = test,aes(x = group,y = yd2,label = PC2),
            size = 5,color = "black",fontface = "plain")+
  theme(panel.background = element_rect(fill='white',
                                        colour='black'))+
  theme(axis.ticks.length = unit(0.4,"lines"), 
        axis.ticks = element_line(color='black'),
        axis.line = element_line(colour = "black"), 
        axis.title.x=element_blank(),
        axis.title.y=element_blank(),
        axis.text.x=element_text(colour='black',size=12,angle = 35,
                                 vjust = 1,hjust = 0.5,face = "plain"),
        axis.text.y=element_blank(),
        legend.position = "none")

set.seed(1234)
otu.adonis=adonis2(distance_matrix~group,data = pcoadata)
p4 <- ggplot(pcoadata,
             aes(PC1, PC2))+
  geom_text(aes(x = -0.5,
                y = 0.6,
                label = paste("PERMANOVA:\ndf = ",
                              otu.adonis$Df[1],"\nR2 = ",
                              round(otu.adonis$R2[1],4),
                              "\np-value = ",
                              otu.adonis$`Pr(>F)`[1],
                              sep = "")),size = 4) +theme_bw() +
  scale_fill_manual(values = c("H" = "#59A14F","V" = "#F28E2B", "Z" = "#E15759","S" = "#FEC44F", "C" = "#4EB3D3"))+
  xlab(NULL) + ylab(NULL) +
  theme(panel.grid=element_blank(), 
        axis.title = element_blank(),
        axis.line = element_blank(),
        axis.ticks = element_blank(),
        axis.text = element_blank())

betaplot <- p2+p4+p1+p3 + 
  plot_layout(heights = c(1,4),widths = c(4,1),ncol = 2,nrow = 2)



betaplot + 
  annotate("text", 
           x = -0.5, y = 0.8, 
           label = paste("PERMANOVA p-value:", format(otu.adonis$`Pr(>F)`[1], digits = 4)), 
           size = 4, color = "black", 
           inherit.aes = FALSE)

####betaplot显示图片

# 保存图形到本地为 PDF 格式
ggsave("D:/microbiome/毕设/data/贝塔多样性/β多样性new1.pdf", 
       width = 12, height = 8.5)  # 保存为PDF文件，设置宽高
