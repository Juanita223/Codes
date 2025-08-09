library(tidyverse)
library(readxl)
library(ggplot2)
library(stringr)
library(dplyr)
library(ggplot2)
library(ggpubr)
library(Rmisc)
data <- read_excel("D:/DEAK/R/fuxian/code/MEXPRESS.xlsx")
data <- data[-(1:2),]
rownames(data) <- data$`# region type = gene`
colnames(data) <- data[1,]
f1 <- data[c(10,11,12,13,62),]
f1 <- as.data.frame(f1)
rownames(f1) <- f1$data_type
f1 <- f1[,-1]
f1 <- as.data.frame(t(f1))
f1$Group1 <- ifelse(f1$subtype=="basal-like","basal-like",
                   ifelse(f1$subtype=="her2-enriched","her2-enriched",
                          ifelse(f1$subtype=="luminal a","luminal a",
                                 ifelse(f1$subtype=="luminal b","luminal b","null"))))
f1$Group2 <- ifelse(substring(rownames(f1), 14, 15)=="11","Normal","Tumor")
f1[, 1:4] <- lapply(f1[, 1:4], as.numeric)

table(f1$Group2)
mean(f1$`cg19427472(CPG85)`)
f1[, 1:4] <- lapply(f1[, 1:4], function(x) {
  x[x %in% c("NULL", "null")] <- NA
  return(x)
})

f1 <- f1[complete.cases(f1), ]
cpg_sites <- grep("^cg", colnames(f1), value = TRUE)

groups <- unique(f1$Group2)

result_matrix <- matrix(  
  nrow = length(cpg_sites),  
  ncol = length(groups),  
  dimnames = list(cpg_sites, groups)  
)

for (site in cpg_sites) {          # 遍历每个CpG位点  
  for (group in groups) {          # 遍历每个组别    
    # 计算当前组在当前位点的平均值（忽略缺失值）    
    result_matrix[site, group] <- median(      
      f1[f1$Group2 == group, site],  # 筛选组+位点的数据      
      na.rm = TRUE                   # 忽略缺失值
    )
  }
}

result_df2<- as.data.frame(result_matrix)

result_df3<- cbind(result_df,result_df2,by=rownames(result_df))
result_df3 <- result_df3[,-c(1,8)]%>%select(2,3,4,1,5,6)
print(result_df3)
mean(f1[f1$Group2 == "Normal", "cg13431205"], na.rm = TRUE)
rownames(result_df3)[1] <- "cg19427472"
CpG_Site = c("cg19427472", "cg13431205", "cg03085377", "cg18481241")
library(tidyverse)

df <- tribble(
  ~Group,             ~cg19427472, ~cg13431205, ~cg03085377, ~cg18481241,
  "basal-like",       0.8120,      0.6720,      0.6905,      0.6420,
  "her2-enriched",    0.8625,      0.7230,      0.7920,      0.7275,
  "luminal a",        0.8775,      0.7545,      0.8240,      0.7840,
  "luminal b",        0.8635,      0.7475,      0.8165,      0.7815,
  "Tumor",            0.8380,      0.7160,      0.7700,      0.7395,
  "Normal",           0.792,       0.633,       0.734,       0.682
) %>% 
  pivot_longer(cols = -Group,
               names_to  = "CpG",
               values_to = "Beta") %>% 
  mutate(CpG = factor(CpG,
                      levels = c("cg19427472",
                                 "cg13431205",
                                 "cg03085377",
                                 "cg18481241")))
ggplot(df, aes(x = CpG, y = Beta,
               colour = Group, group = Group)) +
  geom_line(size = 1) +
  geom_point(size = 3) +
  scale_color_brewer(palette = "Set1") +
  labs(x = NULL,
       y = "Methylation_Level",
       colour = "Group") +
  theme_bw(base_size = 14) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
RB <- as.data.frame(t(data[63,]))
colnames(RB) <- "Rb"
RB <- RB[-1,,drop=F]
RB <- RB[rownames(f1),,drop=F]
f1 <- cbind(RB,f1)
f2 <- f1
f2 <- lapply(f2, as.numeric)
f2 <- f2[f2$Group1!="null",]
f2[, 1] <-  as.numeric(f2[, 1])
f2 <- na.omit(f2)
ggplot(f2, aes_string(x = "Rb", y = "cg18481241", color = "Group1")) +
  geom_point(size = 3, alpha = 0.7) +  # 散点
  geom_smooth(method = "lm", se = TRUE, color = "blue",) +  # 拟合线+置信区间
  stat_cor( aes_string(x = "Rb", y = "cg18481241"),method = "spearman", label.x.npc = "left", label.y.npc = "top",
            inherit.aes = FALSE) + # Spearman
  labs(
    x = "Rb Expression",
    y = "cg18481241",
    color = "Group",)
     +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14),
    legend.position = "right"
  )
#repeat#