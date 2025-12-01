setwd("D:/lqy/红细胞叶酸")
library(readxl)
mydata_no_outlier<-read.csv("data/datatotal0728_analysis_lqy.csv")
rownames(mydata_no_outlier)<-mydata_no_outlier$subject_ID
mydata_no_outlier<-mydata_no_outlier[,-1]
var<-read_excel("data/variable.xlsx")

num_nona<-function(x){sum(!is.na(x))}
lapply(mydata_no_outlier[,450:506],num_nona)
lapply(mydata_no_outlier[,450:506],num_nona)

# 加载必要的包
library(tidyverse)
library(ggplot2)
library(lm.beta)

n_phenotypes <- nrow(var)
phenotype_names <- var$var
phenotype_types <- var$type

# 2. 计算叶酸与每个表型的相关性p值 -----------------------------------------
# 存储结果的向量
p_values <- numeric(n_phenotypes)
beta_coefs <- numeric(n_phenotypes)
names(p_values) <- phenotype_names
names(beta_coefs) <- phenotype_names

# 对每个表型运行线性回归
for (i in 14:506) {
  model <- lm(mydata_no_outlier[, i] ~ folate_MOP0+chsex_new+deltatime, data = mydata_no_outlier)
  p_values[i-13] <- summary(model)$coefficients[2, 4]  # 提取Folate系数的p值
  beta_coefs[i-13] <- lm.beta(model)$standardized.coefficients[2]  # 提取Folate系数的beta值
}

# 创建结果数据框
results_df <- data.frame(
  Phenotype = phenotype_names,
  Type = phenotype_types,
  P_value = p_values,
  Beta = beta_coefs,
  stringsAsFactors = FALSE
)
results_df<-results_df[is.finite(results_df$P_value),]

age<-read_excel("data/yqyzdc_zqlN.xlsx")
age<-age[,1:4]
age$yqyzdc_visdat <- sub("^(\\S+).*", "\\1", age$yqyzdc_visdat)
age$yqyzdc_visdat <- as.Date(age$yqyzdc_visdat)
age$yqyzdc_brthdat <- as.Date(age$yqyzdc_brthdat)
library(lubridate)
# 计算两个日期之间的间隔年数并向下取整
age$age_mon <- floor(interval(age$yqyzdc_brthdat , age$yqyzdc_visdat) / years(1))
mydata_no_outlier1<-mydata_no_outlier
mydata_no_outlier1<-cbind(mydata_no_outlier1,age[match(rownames(mydata_no_outlier),age$ID),5])

p_values <- numeric(n_phenotypes)
beta_coefs <- numeric(n_phenotypes)
names(p_values) <- phenotype_names
names(beta_coefs) <- phenotype_names

# 对每个表型运行线性回归
for (i in 14:506) {
  model <- lm(mydata_no_outlier1[, i] ~ folate_MOP0+chsex_new+deltatime+age_mon, data = mydata_no_outlier1)
  p_values[i-13] <- summary(model)$coefficients[2, 4]  # 提取Folate系数的p值
  beta_coefs[i-13] <- lm.beta(model)$standardized.coefficients[2]  # 提取Folate系数的beta值
}

# 创建结果数据框
results_df <- data.frame(
  Phenotype = phenotype_names,
  Type = phenotype_types,
  P_value = p_values,
  Beta = beta_coefs,
  stringsAsFactors = FALSE
)
results_df<-results_df[is.finite(results_df$P_value),]


# 1. 主效应火山图（模型1）
# 准备数据
results_df$Type1<-as.factor(results_df$Type)
volcano_data <- results_df %>%
  tibble::rownames_to_column("variable") %>%
  mutate(
    significant = ifelse(P_value < 0.05, "p < 0.05", "NS"),
    log_p = -log10(P_value),
    Type1 = as.factor(Type1)  # 确保Type1是因子变量
  )

volcano_data1 <- volcano_data[is.finite(volcano_data$Beta), ]

# 绘制火山图
library(ggrepel)
p <- ggplot(volcano_data1, aes(x = Beta, y = log_p, color = Type1)) +
  geom_point(alpha = 0.7, size = 2.5) +
  scale_color_brewer(palette = "Set1") +
  
  # 标注显著点（使用ggrepel避免重叠）
  geom_text_repel(
    data = subset(volcano_data1, P_value < 0.05),
    aes(label = variable),
    size = 3,
    max.overlaps = 40,  # 控制最大标注数量
    box.padding = 0.5,
    segment.color = "grey50",
    color = "black"
  ) +
  
  # 参考线
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "red") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "blue") +
  
  # 标签和主题
  labs(title = "Main Effect of Erythrocyte Folate on Neurocognitive Variables",
       subtitle = "Model: Neurocognitive ~ Folate + Sex + Time",
       x = "Standardized Beta Coefficient",
       y = "-log10(p-value)",
       color = "Type1") +
  theme_minimal() +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5),
    legend.position = "bottom"
  )
p <- ggplot(volcano_data1, aes(x = Beta, y = log_p, color = Type1)) +
  geom_point(alpha = 0.7, size = 2.5) +
  scale_color_brewer(palette = "Set1") +
  
  # 标注显著点（使用ggrepel避免重叠）
  geom_text_repel(
    data = subset(volcano_data1, P_value < 0.05),
    aes(label = variable),
    size = 3,
    max.overlaps = 40,  # 控制最大标注数量
    box.padding = 0.5,
    segment.color = "grey50",
    color = "black"
  ) +
  
  # 参考线
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "red") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "blue") +
  
  # 标签和主题
  labs(title = "Main Effect of Erythrocyte Folate on Neurocognitive Variables",
       subtitle = "Model: Neurocognitive ~ Folate + Sex + Time",
       x = "Standardized Beta Coefficient",
       y = "-log10(p-value)",
       color = "Type1") +
  theme_minimal() +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5),
    legend.position = "bottom"
  )

p1 <- ggplot(volcano_data1[volcano_data1$log_p<4,], aes(x = Beta, y = log_p, color = Type1)) +
  geom_point(alpha = 0.7, size = 2.5) +
  scale_color_brewer(palette = "Set1") +
  
  # 标注显著点（使用ggrepel避免重叠）
  # geom_text_repel(
  #   data = subset(volcano_data1, P_value < 0.05),
  #   aes(label = variable),
  #   size = 3,
  #   max.overlaps = 40,  # 控制最大标注数量
  #   box.padding = 0.5,
  #   segment.color = "grey50",
  #   color = "black"
  # ) +
  
  # 参考线
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "red") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "blue") +
  
  # 标签和主题
  labs(title = "Main Effect of Erythrocyte Folate on Neurocognitive Variables",
       #subtitle = "Model: Neurocognitive ~ Folate + Sex + Time",
       x = "Standardized Beta Coefficient",
       y = "-log10(p-value)",
       color = "Type1") +
  theme_minimal() +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5),
    legend.position = "bottom"
  )

# 显示图形
print(p1)


# 加载必要的库
library(ggplot2)
library(ggrepel)
library(fgsea)

# 创建排序指标 (使用负对数p值乘以beta系数的符号)
ranking_metric <- -log10(results_df$P_value) * sign(results_df$Beta)
names(ranking_metric) <- results_df$Phenotype

# 按排序指标排序
sorted_metric <- sort(ranking_metric, decreasing = TRUE)

# 定义多个基因集 (修正了原代码中的错误)
gene_sets <- list(
  Cognitive = results_df$Phenotype[results_df$Type %in% c("Cognition")],
  Behavior = results_df$Phenotype[results_df$Type %in% c("Behavior")],
  Brain = results_df$Phenotype[results_df$Type %in% c("Brain")],
  Growth = results_df$Phenotype[results_df$Type %in% c("Growth")]
)

# 处理平局数据
# 添加一个小的随机扰动
set.seed(123)  # 确保结果可重复
sorted_metric <- sorted_metric + runif(length(sorted_metric), min = -1e-6, max = 1e-6)

# 运行GSEA分析 (使用所有基因集)
gsea_results <- fgsea(
  pathways = gene_sets,
  stats = sorted_metric,
  minSize = 5,      # 最小基因集大小
  maxSize = 500    # 最大基因集大小
)

# 打印GSEA结果
cat("GSEA分析结果:\n")
print(gsea_results)

# 提取GSEA结果用于绘图
gsea_df <- as.data.frame(gsea_results)

# 添加富集方向列用于颜色标注
gsea_df$Direction <- ifelse(gsea_df$NES > 0, "Positive", "Negative")

# 绘制富集气泡图
p <- ggplot(gsea_df, aes(x = reorder(pathway, NES), y = NES, 
                         size = -log10(padj), color = Direction)) +
  geom_point(alpha = 0.7) +
  scale_size(range = c(3, 10), name = "-log10(Adj.P)") +
  scale_color_manual(values = c("Positive" = "red", "Negative" = "blue")) +
  labs(title = "Gene Set Enrichment Analysis (GSEA) Results",
       x = "Pathway",
       y = "Normalized Enrichment Score (NES)") +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
    axis.text.y = element_text(size = 12),
    axis.title = element_text(size = 14, face = "bold"),
    plot.title = element_text(face = "bold", hjust = 0.5, size = 16),
    legend.position = "right",
    panel.grid.major = element_line(color = "grey80", linewidth = 0.2),
    panel.grid.minor = element_blank()
  ) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  coord_flip()  # 翻转坐标轴使路径名称水平显示

# 显示图形
print(p)

library(ggpubr)
ggarrange(p1,p,nrow = 2,ncol = 1)

plot_polar_chart <- function(data,
                             center_text ="OS",        # 中心显示文本 / Center text
                             center_color ="pink",     # 中心圆颜色 / Center circle color
                             palette ="Set3"){       # 颜色调色板 / Color palette
  
  # 数据校验：必须包含category和value列 / Data validation: Must contain required columns
  if(!all(c("category","value")%in% colnames(data))){
    stop("数据框必须包含 'category' 和 'value' 列。/ Dataframe must contain 'category' and 'value' columns.")
  }
  p <- ggplot(data, aes(x = category, y = value, fill = category))+
  # 柱状图设置：白色边框，宽度为1 / Bar settings: white border, width 1
    geom_bar(stat ="identity", width =1, color ="white")+
  # 转换为极坐标系 / Convert to polar coordinates
    coord_polar()+
  # 使用极简主题 / Apply minimal theme
    theme_minimal()+
  # 主题细节调整 / Theme customization
    theme(
      axis.text.x = element_text(size =10, face ="bold"),# X轴文本加粗 / Bold x-axis labels
      axis.ticks = element_blank(),                         # 隐藏刻度线 / Hide axis ticks
      panel.grid = element_blank(),                         # 隐藏网格线 / Remove grid lines
      axis.title = element_blank()                          # 隐藏坐标轴标题 / Remove axis titles
    )+
  # 使用ColorBrewer调色板 / Apply ColorBrewer palette
    scale_fill_brewer(palette = palette)+
  # 添加中心彩色圆环 / Add colored circle in center
    annotate("point", x =0, y =0,
            size =20, shape =21,
            color = center_color, fill = center_color)+
  # 添加中心文本 / Add center text
    annotate("text", x =0, y =0,
            label = center_text, size =6,
            fontface ="bold", color ="black")
  return(p)# 返回图表对象 / Return plot object
}
example_data <- data.frame(
  category =c("Cognitive","Language","Motor","Social Emotion","Adaptive Behavior"),
  value = -log(results_df[c(4,6,8,10,12),3])
)
p1 <- plot_polar_chart(
  data = example_data,     # 使用示例数据 / Use example data
  center_text = "Bayley",      # 设置中心文字为"OS" / Set center text
  center_color = "pink",   # 设置中心颜色为粉色 / Set center color
  palette = "Set3"         # 使用Set3调色板 / Use Set3 palette
)
print(p1)

example_data <- data.frame(
  category =c("Verbal Comprehension","Visual Spatial","Fluid Reasoning","Working Memory","Processing Speed"),
  value = -log(results_df[c(39,42,45,48,51),3])
)
p2 <- plot_polar_chart(
  data = example_data,     # 使用示例数据 / Use example data
  center_text = "WISC",      # 设置中心文字为"OS" / Set center text
  center_color = "pink",   # 设置中心颜色为粉色 / Set center color
  palette = "Set3"         # 使用Set3调色板 / Use Set3 palette
)
print(p2)

example_data <- data.frame(
  category =c("Cognitive flexibility","Visual memory","processing speed","Sustained Attention","Spatial Working Memory"),
  value = -log(results_df[c(90,105,114,130,139),3])
)
p3 <- plot_polar_chart(
  data = example_data,     # 使用示例数据 / Use example data
  center_text = "CANTAB",      # 设置中心文字为"OS" / Set center text
  center_color = "pink",   # 设置中心颜色为粉色 / Set center color
  palette = "Set3"         # 使用Set3调色板 / Use Set3 palette
)
print(p3)

example_data <- data.frame(
  category =c("Inhibit","Shift","Emotional Control","Initiate","Working Memory","Plan","Org_of_materials","Monitor"),
  value = -log(results_df[c(178:185)-1,3])
)
example_data$category<-factor(example_data$category,levels = c("Initiate","Working Memory","Plan","Org_of_materials","Monitor","Inhibit","Shift","Emotional Control"))
p4 <- plot_polar_chart(
  data = example_data,     # 使用示例数据 / Use example data
  center_text = "BRIEF",      # 设置中心文字为"OS" / Set center text
  center_color = "pink",   # 设置中心颜色为粉色 / Set center color
  palette = "Set3"         # 使用Set3调色板 / Use Set3 palette
)
print(p4)
library(ggpubr)
ggarrange(p1,p2,p3,p4,nrow = 2,ncol = 2)

ch7_data<-cbind(rownames(mydata_no_outlier),mydata_no_outlier[,c("folate_MOP0","ch7_4y","ch7_8y")])
colnames(ch7_data)[1]<-"subject"
ch7_data<-ch7_data %>%
  pivot_longer(cols = contains("ch"),names_to = "age",values_to = "ch7") 
ch7_data$age<-gsub("ch7_","",ch7_data$age)
ch7_data$age<-gsub("y","",ch7_data$age)
ch7_data$age<-as.numeric(ch7_data$age)
ch7_diff <- ch7_data %>%
  pivot_wider(names_from = age, values_from = ch7) %>%
  mutate(diff = `8` - `4`)
cor_test <- cor.test(ch7_diff$diff, ch7_diff$folate_MOP0)
print(paste("相关性系数:", round(cor_test$estimate, 3)))
print(paste("P值:", round(cor_test$p.value, 4)))

# Load required packages
library(ggplot2)
library(dplyr)
library(patchwork)

# Remove missing values
ch7_data_clean <- ch7_data %>%
  filter(!is.na(ch7) & !is.na(folate_MOP0))

# Calculate difference for each subject
ch7_diff <- ch7_data_clean %>%
  pivot_wider(names_from = age, values_from = ch7) %>%
  mutate(diff = `8` - `4`) %>%
  filter(!is.na(diff))  # Remove subjects with missing difference

# Create folate groups (low, medium, high)
ch7_data_with_folate <- ch7_data_clean %>%
  filter(!is.na(folate_MOP0)) %>%  # Remove subjects with missing folate
  mutate(
    folate_group = cut(folate_MOP0,
                       breaks = quantile(folate_MOP0, probs = c(0, 0.33, 0.67, 1), na.rm = TRUE),
                       labels = c("Low Folate", "Medium Folate", "High Folate"),
                       include.lowest = TRUE)
  ) %>%
  filter(!is.na(folate_group))  # Remove subjects that couldn't be grouped

# Calculate correlation for subtitle
cor_result <- cor.test(ch7_diff$diff, ch7_diff$folate_MOP0)
cor_text <- paste("Correlation: R =", round(cor_result$estimate, 3),
                  "p =", format.pval(cor_result$p.value, digits = 2))

# Create the plot
ggplot(ch7_data_with_folate, aes(x = factor(age), y = ch7, 
                                 group = subject, color = folate_group)) +
  geom_line(alpha = 0.2,size = 0.5) +
  geom_point(alpha = 0.2,size = 0.5) +
  stat_summary(aes(group = folate_group), fun = mean, geom = "line", 
               size = 1.5) +
  stat_summary(aes(group = folate_group), fun = mean, geom = "point", 
               size = 3) +
  scale_color_manual(values = c("Low Folate" = "blue", 
                                "Medium Folate" = "purple", 
                                "High Folate" = "red")) +
  labs(title = "Channel 7: Developmental Trajectories by Folate Level",
       subtitle = cor_text,
       x = "Age (years)", 
       y = "fNIRS Signal Value", 
       color = "Folate Level") +
  theme_bw() +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(face = "italic", size = 10),
    axis.title = element_text(size = 12),
    legend.position = "bottom"
  )



fit<-lm(mydata_no_outlier$ch7_4y ~ folate_MOP0+chsex_new+deltatime, data = mydata_no_outlier)
p<- summary(fit)$coefficients[2, 4] 
beta <- lm.beta(fit)$standardized.coefficients[2] 

cor_label <- paste0("beta = ", round(beta, 2),
                    ", p = ", format.pval(p, digits=2))
replace_outliers_with_NA <- function(data, multiplier = 4) {
  # 计算均值和标准差
  mean_val <- mean(data, na.rm = TRUE)
  sd_val <- sd(data, na.rm = TRUE)
  
  # 计算上下界
  lower_bound <- mean_val - multiplier * sd_val
  upper_bound <- mean_val + multiplier * sd_val
  
  # 将超过上下界的值替换为NA
  data[data < lower_bound | data > upper_bound] <- NA
  
  return(data)
}

p1 <- ggplot(mydata_no_outlier, aes(x = folate_MOP0, y = ch7_4y)) +
  geom_point(size = 3, alpha = 0.7, color = "steelblue") + 
  # size: 点的大小; alpha: 透明度; color: 颜色
  geom_smooth(method = "lm", se = TRUE, color = "darkred", fill = "pink") +
  # method="lm": 线性回归线; se: 是否显示置信区间
  stat_cor(method = "pearson", label.x = 3, label.y = 2) + 
  # 来自ggpubr库，自动添加相关系数和p值
  # label.x 和 label.y 控制标签位置
  labs(title = NULL,
       x = "Folate",
       y = "channel 7 (4 year)") + 
  # title: 主标题; subtitle: 副标题; caption: 右下角小字说明
  theme_bw() + 
  # 使用一个经典的白色背景主题
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"), 
    # 标题居中并加粗
    plot.subtitle = element_text(hjust = 0.5), 
    # 副标题居中
    panel.grid.major = element_line(colour = "grey90")
    # 调整网格线颜色
  )

print(p1)

p2 <- ggplot(mydata_no_outlier, aes(x = folate_MOP0, y = ch7_8y)) +
  geom_point(size = 3, alpha = 0.7, color = "steelblue") + 
  # size: 点的大小; alpha: 透明度; color: 颜色
  geom_smooth(method = "lm", se = TRUE, color = "darkred", fill = "pink") +
  # method="lm": 线性回归线; se: 是否显示置信区间
  stat_cor(method = "pearson", label.x = 3, label.y = 2) + 
  # 来自ggpubr库，自动添加相关系数和p值
  # label.x 和 label.y 控制标签位置
  labs(title = NULL,
       x = "Folate",
       y = "channel 7 (8 year)") + 
  # title: 主标题; subtitle: 副标题; caption: 右下角小字说明
  theme_bw() + 
  # 使用一个经典的白色背景主题
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"), 
    # 标题居中并加粗
    plot.subtitle = element_text(hjust = 0.5), 
    # 副标题居中
    panel.grid.major = element_line(colour = "grey90")
    # 调整网格线颜色
  )

print(p2)

p3 <- ggplot(mydata_no_outlier, aes(x = folate_MOP0, y = delta_ch7)) +
  geom_point(size = 3, alpha = 0.7, color = "steelblue") + 
  # size: 点的大小; alpha: 透明度; color: 颜色
  geom_smooth(method = "lm", se = TRUE, color = "darkred", fill = "pink") +
  # method="lm": 线性回归线; se: 是否显示置信区间
  stat_cor(method = "pearson", label.x = 3, label.y = 2) + 
  # 来自ggpubr库，自动添加相关系数和p值
  # label.x 和 label.y 控制标签位置
  labs(title = NULL,
       x = "Folate",
       y = "channel 7 (delta)") + 
  # title: 主标题; subtitle: 副标题; caption: 右下角小字说明
  theme_bw() + 
  # 使用一个经典的白色背景主题
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"), 
    # 标题居中并加粗
    plot.subtitle = element_text(hjust = 0.5), 
    # 副标题居中
    panel.grid.major = element_line(colour = "grey90")
    # 调整网格线颜色
  )

print(p3)
ggarrange(p1,p2,p3,nrow = 1,ncol = 3)




ch7<-read.csv("data/correlation_masked_new_data_ch7_filtered.csv")
ch7_4y<-ch7[ch7$year==4,]
ch7_8y<-ch7[ch7$year==8,]

mydata<-cbind(mydata_no_outlier[,c(1,5,6)],ch7_4y[match(rownames(mydata_no_outlier),ch7_4y$subject_id),-1:-3])
p_values <- numeric(79)
beta_coefs <- numeric(79)
names(p_values) <- colnames(mydata)[4:82]
names(beta_coefs) <- colnames(mydata)[4:82]
mydata[,4:82]<-lapply(mydata[,4:82],as.numeric)

for (i in 4:82) {
  model <- lm(mydata[, i] ~ folate_MOP0+chsex_new+deltatime, data = mydata)
  p_values[i-13] <- summary(model)$coefficients[2, 4]  # 提取Folate系数的p值
  beta_coefs[i-13] <- lm.beta(model)$standardized.coefficients[2]  # 提取Folate系数的beta值
}

# 创建结果数据框
results_fnirs_4y <- data.frame(
  Phenotype = colnames(mydata)[4:82],
  P_value = p_values,
  Beta = beta_coefs,
  stringsAsFactors = FALSE
)

mydata<-cbind(mydata_no_outlier[,c(1,5,6)],ch7_8y[match(rownames(mydata_no_outlier),ch7_8y$subject_id),-1:-3])
p_values <- numeric(79)
beta_coefs <- numeric(79)
names(p_values) <- colnames(mydata)[4:82]
names(beta_coefs) <- colnames(mydata)[4:82]
mydata[,4:82]<-lapply(mydata[,4:82],as.numeric)

for (i in 4:82) {
  model <- lm(mydata[, i] ~ folate_MOP0+chsex_new+deltatime, data = mydata)
  p_values[i-13] <- summary(model)$coefficients[2, 4]  # 提取Folate系数的p值
  beta_coefs[i-13] <- lm.beta(model)$standardized.coefficients[2]  # 提取Folate系数的beta值
}

# 创建结果数据框
results_fnirs_8y <- data.frame(
  Phenotype = colnames(mydata)[4:82],
  P_value = p_values,
  Beta = beta_coefs,
  stringsAsFactors = FALSE
)
write.csv(results_fnirs_4y,"results_fnirs_4y.csv",quote = F)
write.csv(results_fnirs_8y,"results_fnirs_8y.csv",quote = F)

ch7_delta<-merge(ch7_4y,ch7_8y,by = "subject_id")



# 设置最佳参数
n <- 0.04
k <- 0.7

# 步骤1: 去除首尾n%的个体
lower_bound <- quantile(mydata_no_outlier$folate_MOP0, probs = n, na.rm = TRUE)
upper_bound <- quantile(mydata_no_outlier$folate_MOP0, probs = 1 - n, na.rm = TRUE)

mydata_trimmed <- mydata_no_outlier %>%
  filter(folate_MOP0 > lower_bound & folate_MOP0 < upper_bound)

# 步骤2: 在剩余个体中设置分组阈值
low_threshold <- quantile(mydata_trimmed$antibody_value, probs = k, na.rm = TRUE)  # 75%分位数
high_threshold <- quantile(mydata_trimmed$antibody_value, probs = k, na.rm = TRUE)     # 75%分位数

# 创建二分组变量
mydata_best <- mydata_trimmed %>%
  mutate(
    antibody_group = case_when(
      antibody_value <= low_threshold ~ "Low",
      antibody_value >= high_threshold ~ "High",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(antibody_group)) %>%
  mutate(antibody_group = factor(antibody_group, levels = c("Low", "High")))

# 检查分组比例
print(table(mydata_best$antibody_group))

folate_sifvar<-results_df[results_df$P_value<0.05,]$Phenotype
# 初始化结果数据框
betap_binary <- data.frame(matrix(ncol = 8, nrow = length(folate_sifvar)))
rownames(betap_binary) <- folate_sifvar
colnames(betap_binary) <- c("m1_b", "m1_p", "m2_b", "m2_p", "m3_b", "m3_p", "int_b", "int_p")

# 循环拟合模型
for(i in folate_sifvar) {
  col_name <- i
  
  # 构建公式
  base_formula <- as.formula(paste0(col_name, " ~ folate_MOP0 + chsex_new + deltatime"))
  mod2_formula <- update(base_formula, . ~ . + antibody_group)
  mod3_formula <- update(base_formula, . ~ folate_MOP0 * antibody_group + chsex_new + deltatime)
  
  # 拟合模型
  fit1 <- lm(base_formula, data = mydata_best)
  fit2 <- lm(mod2_formula, data = mydata_best)
  fit3 <- lm(mod3_formula, data = mydata_best)
  
  # 提取结果
  betap_binary[col_name, 1:2] <- c(lm.beta(fit1)$standardized.coefficients["folate_MOP0"],
                                   summary(fit1)$coefficients["folate_MOP0", 4])
  
  betap_binary[col_name, 3:4] <- c(lm.beta(fit2)$standardized.coefficients["folate_MOP0"],
                                   summary(fit2)$coefficients["folate_MOP0", 4])
  
  betap_binary[col_name, 5:6] <- c(lm.beta(fit3)$standardized.coefficients["folate_MOP0"],
                                   summary(fit3)$coefficients["folate_MOP0", 4])
  
  # 提取交互项
  int_term <- "folate_MOP0:antibody_groupHigh"
  if(int_term %in% names(coef(fit3))) {
    betap_binary[col_name, 7:8] <- c(lm.beta(fit3)$standardized.coefficients[int_term],
                                     summary(fit3)$coefficients[int_term, 4])
  }
}

# 筛选显著交互效应
significant_vars <- betap_binary %>%
  tibble::rownames_to_column("variable") %>%
  filter(variable %in% folate_sifvar) %>%
  filter(!is.na(int_p) & int_p < 0.21 & m1_b * int_b < 0) %>%
  pull(variable)

# 可视化显著交互效应
s<-1
p<-list()
if(length(significant_vars) == 0) {
  message("在主效应显著的变量中，没有发现显著的交互效应")
} else {
  message(sprintf("发现 %d 个变量既有显著主效应又有显著交互效应", length(significant_vars)))
  
  # 为每个显著变量绘制交互效应图
  for (var in significant_vars) {
    # 创建预测数据框架
    newdata <- expand.grid(
      folate_MOP0 = seq(min(mydata_best$folate_MOP0, na.rm = TRUE), 
                        max(mydata_best$folate_MOP0, na.rm = TRUE),
                        length.out = 100),
      antibody_group = levels(mydata_best$antibody_group),
      chsex_new = median(mydata_best$chsex_new, na.rm = TRUE),
      deltatime = median(mydata_best$deltatime, na.rm = TRUE)
    )
    
    # 拟合模型
    model_formula <- as.formula(paste0(var, " ~ folate_MOP0 * antibody_group + chsex_new + deltatime"))
    model <- lm(model_formula, data = mydata_best)
    
    # 添加预测值
    pred <- predict(model, newdata = newdata, se.fit = TRUE)
    newdata$predicted <- pred$fit
    newdata$se <- pred$se.fit
    newdata$lower <- newdata$predicted - 1.96 * newdata$se
    newdata$upper <- newdata$predicted + 1.96 * newdata$se
    
    # 获取主效应和交互效应统计结果
    model_summary <- summary(model)
    main_beta <- model_summary$coefficients["folate_MOP0", "Estimate"]
    main_p <- model_summary$coefficients["folate_MOP0", "Pr(>|t|)"]
    int_term <- "folate_MOP0:antibody_groupHigh"
    int_beta <- ifelse(int_term %in% rownames(model_summary$coefficients),
                       model_summary$coefficients[int_term, "Estimate"],
                       NA)
    int_p <- ifelse(int_term %in% rownames(model_summary$coefficients),
                    model_summary$coefficients[int_term, "Pr(>|t|)"],
                    NA)
    
    # 创建图标题
    plot_title <- paste("Interaction Effect:", var)
    plot_subtitle <- sprintf(
      "Main Effect: β = %.2f, p = %.3f\nInteraction: β = %.2f, p = %.3f\nThresholds: Low ≤ %.1f, High ≥ %.1f (n=%.2f, k=%.2f)", 
      main_beta, main_p, int_beta, int_p, low_threshold, high_threshold, n, k
    )
    
    # 绘制交互效应图
    p[[s]] <- ggplot(newdata, aes(x = folate_MOP0, y = predicted, 
                                  color = antibody_group, fill = antibody_group)) +
      geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.2, color = NA) +
      geom_line(size = 1.2) +
      #geom_point(data = mydata_best, 
      #           aes_string(x = "folate_MOP0", y = var, color = "antibody_group"),
      #           alpha = 0.5, size = 1.5) +
      labs(title = plot_title,
           subtitle = plot_subtitle,
           x = "Erythrocyte Folate (folate_MOP0)",
           y = "Neurocognitive Score",
           color = "Antibody Group",
           fill = "Antibody Group") +
      theme_minimal() +
      theme(
        plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
        plot.subtitle = element_text(size = 10, hjust = 0.5),
        legend.position = "bottom",
        panel.grid.major = element_line(color = "grey90"),
        panel.grid.minor = element_blank()
      ) +
      scale_color_manual(values = c("Low" = "#E41A1C", "High" = "#377EB8")) +
      scale_fill_manual(values = c("Low" = "#E41A1C", "High" = "#377EB8"))
    
    # 显示图形
    print(p[[s]])
    
    # 保存图形
    ggsave(paste0("interaction_plot_best_", var, ".png"), 
           plot = p[[s]], width = 8, height = 7, dpi = 300)
    s<-s+1
  }
  
  # 创建交互效应火山图（仅显示主效应显著的变量）
  interaction_data_binary <- betap_binary %>%
    tibble::rownames_to_column("variable") %>%
    filter(variable %in% folate_sifvar) %>%
    mutate(
      significant = ifelse(!is.na(int_p) & int_p < 0.05, "p < 0.05", "NS"),
      log_p = -log10(int_p)
    )
  
  # 添加变量标签（仅标记交互效应显著的）
  interaction_data_binary$label <- ifelse(
    interaction_data_binary$significant == "p < 0.05", 
    interaction_data_binary$variable, 
    ""
  )
  
  # 创建火山图
  volcano_plot <- ggplot(interaction_data_binary, aes(x = int_b, y = log_p, color = significant)) +
    geom_point(alpha = 0.7, size = 2.5) +
    scale_color_manual(values = c("p < 0.05" = "purple", "NS" = "gray60")) +
    
    # 标注显著点
    geom_text_repel(
      aes(label = label),
      size = 3,
      max.overlaps = 20,
      box.padding = 0.5,
      segment.color = "grey50",
      color = "black"
    ) +
    
    # 参考线
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "darkred") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "blue") +
    
    # 标签和主题
    labs(title = "Interaction Effect in Variables with Significant Main Effect",
         subtitle = sprintf("Folate × Antibody Group (n=%.2f, k=%.2f)", n, k),
         x = "Standardized Beta Coefficient for Interaction",
         y = "-log10(p-value)",
         color = "Significance") +
    theme_minimal() +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5),
      plot.subtitle = element_text(hjust = 0.5),
      legend.position = "bottom"
    ) +
    # 添加阈值信息
    annotate("text", x = min(interaction_data_binary$int_b, na.rm = TRUE), 
             y = max(interaction_data_binary$log_p, na.rm = TRUE) * 0.95,
             label = sprintf("Thresholds: Low ≤ %.1f, High ≥ %.1f", 
                             low_threshold, high_threshold),
             hjust = 0, size = 3, color = "darkgreen")
  
  # 显示火山图
  print(volcano_plot)
  
  # 保存火山图
  ggsave("interaction_volcano_best.png", 
         plot = volcano_plot, width = 10, height = 8, dpi = 300)
}
p1<-ggarrange(p[[1]],p[[3]],nrow = 1,ncol = 2)
p1
save.image("result0926.RData")

metal<-read_excel("merged_metal_metabolism_dataset_no_outlier.xlsx")
metal<-metal[,c(1,28:57)]
metal$ID<-paste("31-",metal$ID,sep = "")
mydata_best1<-cbind(mydata_best,metal[match(rownames(mydata_best),metal$ID),-1])

library(interactions)
library(ggplot2)
library(patchwork)
library(dplyr)

# 数据准备
df_clean <- mydata_best1 %>%
  select(folate_MOP0, antibody_value,antibody_group, chsex_new, deltatime, 
         m24_bayley6, Cd, batch) %>%
  #drop_na() %>%
  rename(cognition = m24_bayley6,
         metal = Cd) %>%
  mutate(
    antibody_cont = ifelse(antibody_group == "High", 1, 0),
    antibody_group = factor(antibody_group)
  )

# 标准化连续变量（不包括分组变量）
df_clean_scaled <- df_clean %>%
  mutate(across(c(folate_MOP0, cognition, deltatime,metal), scale))

mod_folate <- lm(folate_MOP0 ~  antibody_cont* metal + batch+chsex_new + deltatime, 
                 data = df_clean_scaled)
model_summary <- summary(mod_folate)
int_term <- "antibody_cont:metal"
int_beta <- ifelse(int_term %in% rownames(model_summary$coefficients),model_summary$coefficients[int_term, "Estimate"],NA)
int_p <- ifelse(int_term %in% rownames(model_summary$coefficients),model_summary$coefficients[int_term, "Pr(>|t|)"],NA)
plot_subtitle <- sprintf("Interaction: β = %.2f, p = %.3f", int_beta, int_p)

p_folate1 <- interact_plot(mod_folate, 
                           pred = antibody_cont, 
                           modx = metal,
                           interval = TRUE,
                           x.label = "Folate Antibody",
                           y.label = "Folate",
                           legend.main = "Grouped by Cd exposure",
                           colors = c("#E69F00", "#56B4E9", "#009E73")) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray") +
  labs(title = "Interaction Effect : Cd x Folate Antibody",
       subtitle = plot_subtitle) +
  theme_minimal(base_size = 14) +
  theme(legend.position = "top") +
  scale_x_continuous(breaks = c(0, 1), labels = c("Low", "High"))
p_folate1

## 整合分析：三重调节系统

### 使用VD分组的三重交互模型
mod_integrated <- lm(cognition ~ folate_MOP0 * antibody_cont * metal + 
                       chsex_new + deltatime, 
                     data = df_clean_scaled)

# 结果摘要
summary_mod_integrated <- summary(mod_integrated)
cat("\n=== 整合模型：叶酸×抗体×VD分组对认知的影响 ===\n")
print(summary_mod_integrated)
model_summary <- summary_mod_integrated
int_term <- "folate_MOP0:antibody_cont:metal"
int_beta <- ifelse(int_term %in% rownames(model_summary$coefficients),model_summary$coefficients[int_term, "Estimate"],NA)
int_p <- ifelse(int_term %in% rownames(model_summary$coefficients),model_summary$coefficients[int_term, "Pr(>|t|)"],NA)
plot_subtitle <- sprintf("Interaction: β = %.2f, p = %.3f", int_beta, int_p)

# 三重交互可视化
p_integrated1 <- interact_plot(mod_integrated, 
                              pred = folate_MOP0, 
                              modx = antibody_cont,
                              mod2 = metal,
                              interval = TRUE,
                              x.label = "Folate",
                              y.label = "Bayley Languge",
                              legend.main = "Folate Antibody",
                              colors = c("#6BAED6", "#FFA07A")) +
  facet_wrap(~ metal) +
  labs(title = "Interaction Effect : Cd x Folate Antibody x Folate",
       subtitle = plot_subtitle) +
  theme_minimal(base_size = 12) +
  theme(strip.background = element_rect(fill = "gray90"),
        strip.text = element_text(face = "bold"))
p_integrated1

food<-read_excel("yzazt_lqy.xlsx")
food<-food[,c(43,2:42)]
mydata_best2<-cbind(mydata_best,food[match(rownames(mydata_best),food$ID),-1])


# 数据准备
df_clean <- mydata_best2 %>%
  select(folate_MOP0, antibody_value,antibody_group, chsex_new, deltatime, 
         m24_bayley4, yzazt_DIEH1) %>%
  #drop_na() %>%
  rename(cognition = m24_bayley4,
         metal = yzazt_DIEH1) %>%
  mutate(
    antibody_cont = ifelse(antibody_group == "High", 1, 0),
    metal = factor(metal),
    antibody_group = factor(antibody_group)
    
  )
#df_clean[!is.na(df_clean$metal)&df_clean$metal!=0,]$metal<-1
#df_clean$metal<-as.factor(df_clean$metal)

# 标准化连续变量（不包括分组变量）
df_clean_scaled <- df_clean %>%
  mutate(across(c(folate_MOP0, cognition, deltatime), scale))

mod_folate <- lm(folate_MOP0 ~  antibody_cont* metal +chsex_new + deltatime, 
                 data = df_clean_scaled)
model_summary <- summary(mod_folate)
model_summary
int_term <- "antibody_cont:metal3"
int_beta <- ifelse(int_term %in% rownames(model_summary$coefficients),model_summary$coefficients[int_term, "Estimate"],NA)
int_p <- ifelse(int_term %in% rownames(model_summary$coefficients),model_summary$coefficients[int_term, "Pr(>|t|)"],NA)
plot_subtitle <- sprintf("Interaction: β = %.2f, p = %.3f", int_beta, int_p)

p_folate2 <- interact_plot(mod_folate, 
                           pred = antibody_cont, 
                           modx = metal,
                           interval = TRUE,
                           x.label = "Folate Antibody",
                           y.label = "Folate",
                           legend.main = "Grouped by intake of milk or yogurt",
                           colors = c("#1E90FF", "#32CD32", "#FFD700", "#FF6347", "#8B4513")) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray") +
  labs(title = "Interaction Effect : Intake of milk or yogurt x Folate Antibody",
       subtitle = plot_subtitle) +
  theme_minimal(base_size = 14) +
  theme(legend.position = "top") +
  scale_x_continuous(breaks = c(0, 1), labels = c("Low", "High"))
p_folate2
table(df_clean_scaled$metal)

## 整合分析：三重调节系统

### 使用VD分组的三重交互模型
mod_integrated <- lm(cognition ~ folate_MOP0 * antibody_cont * as.numeric(metal) + 
                       chsex_new + deltatime, 
                     data = df_clean_scaled)

# 结果摘要
summary_mod_integrated <- summary(mod_integrated)
cat("\n=== 整合模型：叶酸×抗体×VD分组对认知的影响 ===\n")
print(summary_mod_integrated)
model_summary <- summary_mod_integrated
int_term <- "folate_MOP0:antibody_cont:as.numeric(metal)"
int_beta <- ifelse(int_term %in% rownames(model_summary$coefficients),model_summary$coefficients[int_term, "Estimate"],NA)
int_p <- ifelse(int_term %in% rownames(model_summary$coefficients),model_summary$coefficients[int_term, "Pr(>|t|)"],NA)
plot_subtitle <- sprintf("Interaction: β = %.2f, p = %.3f", int_beta, int_p)

# 三重交互可视化
p_integrated2 <- interact_plot(mod_integrated, 
                               pred = folate_MOP0, 
                               modx = antibody_cont,
                               mod2 = metal,
                               interval = TRUE,
                               plot.points = TRUE,  # 添加这个参数                              
                               point.alpha = 0.5,   # 点的透明度
                               x.label = "Folate",
                               y.label = "Bayley Cognitive",
                               legend.main = "Folate Antibody",
                               colors = c("#6BAED6", "#FFA07A")) +
  facet_wrap(~ metal, nrow = 1) +
  labs(title = "Interaction Effect : Intake of milk or yogurt x Folate Antibody x Folate",
       subtitle = plot_subtitle) +
  theme_minimal(base_size = 12) +
  theme(strip.background = element_rect(fill = "gray90"),
        strip.text = element_text(face = "bold"))
p_integrated2
table(df_clean_scaled$metal,df_clean_scaled$antibody_group)

(p1 +( p_folate1+p_folate2)) / (p_integrated1+p_integrated2) +
  plot_layout(heights = c(1, 1.5)) +
  plot_annotation(title = "Comprehensive Analysis of Folate Metabolic Regulation Effects",
                  theme = theme(plot.title = element_text(size = 20, hjust = 0.5)))

p1
(p_folate1+p_folate2)
(p_integrated1+p_integrated2)







# 数据准备
df_clean <- mydata_best2 %>%
  select(folate_MOP0, antibody_value,antibody_group, chsex_new, deltatime, 
         m24_bayley4, yzazt_DIEH1) %>%
  #drop_na() %>%
  rename(cognition = m24_bayley4,
         metal = yzazt_DIEH1) %>%
  mutate(
    antibody_cont = ifelse(antibody_group == "High", 1, 0),
    #metal = factor(metal),
    antibody_group = factor(antibody_group)
    
  )
df_clean[!is.na(df_clean$metal)&df_clean$metal!=0,]$metal<-1
df_clean$metal<-as.factor(df_clean$metal)

# 标准化连续变量（不包括分组变量）
df_clean_scaled <- df_clean %>%
  mutate(across(c(folate_MOP0, cognition, deltatime), scale))

mod_folate <- lm(folate_MOP0 ~  antibody_cont* metal +chsex_new + deltatime, 
                 data = df_clean_scaled)
model_summary <- summary(mod_folate)
model_summary
int_term <- "antibody_cont:metal1"
int_beta <- ifelse(int_term %in% rownames(model_summary$coefficients),model_summary$coefficients[int_term, "Estimate"],NA)
int_p <- ifelse(int_term %in% rownames(model_summary$coefficients),model_summary$coefficients[int_term, "Pr(>|t|)"],NA)
plot_subtitle <- sprintf("Interaction: β = %.2f, p = %.3f", int_beta, int_p)

p_folate2 <- interact_plot(mod_folate, 
                           pred = antibody_cont, 
                           modx = metal,
                           interval = TRUE,
                           x.label = "Folate Antibody",
                           y.label = "Folate",
                           legend.main = "Grouped by intake of milk or yogurt",
                           colors = c("#1E90FF", "#32CD32", "#FFD700", "#FF6347", "#8B4513")) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray") +
  labs(title = "Interaction Effect : Intake of milk or yogurt x Folate Antibody",
       subtitle = plot_subtitle) +
  theme_minimal(base_size = 14) +
  theme(legend.position = "top") +
  scale_x_continuous(breaks = c(0, 1), labels = c("Low", "High"))
p_folate2
table(df_clean_scaled$metal)

## 整合分析：三重调节系统

### 使用VD分组的三重交互模型
mod_integrated <- lm(cognition ~ folate_MOP0 * antibody_cont * as.numeric(metal) + 
                       chsex_new + deltatime, 
                     data = df_clean_scaled)

# 结果摘要
summary_mod_integrated <- summary(mod_integrated)
cat("\n=== 整合模型：叶酸×抗体×VD分组对认知的影响 ===\n")
print(summary_mod_integrated)
model_summary <- summary_mod_integrated
int_term <- "folate_MOP0:antibody_cont:as.numeric(metal)"
int_beta <- ifelse(int_term %in% rownames(model_summary$coefficients),model_summary$coefficients[int_term, "Estimate"],NA)
int_p <- ifelse(int_term %in% rownames(model_summary$coefficients),model_summary$coefficients[int_term, "Pr(>|t|)"],NA)
plot_subtitle <- sprintf("Interaction: β = %.2f, p = %.3f", int_beta, int_p)

# 三重交互可视化
p_integrated2 <- interact_plot(mod_integrated, 
                               pred = folate_MOP0, 
                               modx = antibody_cont,
                               mod2 = metal,
                               interval = TRUE,
                               x.label = "Folate",
                               y.label = "Bayley Cognitive",
                               legend.main = "Folate Antibody",
                               colors = c("#6BAED6", "#FFA07A")) +
  facet_wrap(~ metal, nrow = 1) +
  labs(title = "Interaction Effect : Intake of milk or yogurt x Folate Antibody x Folate",
       subtitle = plot_subtitle) +
  theme_minimal(base_size = 12) +
  theme(strip.background = element_rect(fill = "gray90"),
        strip.text = element_text(face = "bold"))

p_integrated2
chisq.test(table(df_clean_scaled$metal,df_clean_scaled$antibody_group))

table(df_clean_scaled$metal,df_clean_scaled$antibody_group)

meanna<-function(x){mean(x,na.rm=T)}
aggregate(as.numeric(metal) ~ antibody_group, data = df_clean_scaled, meanna)
aggregate(antibody_value ~ metal, data = df_clean_scaled[df_clean_scaled$antibody_group=="Low",], meanna)



# 获取模型预测值
pred_data <- ggpredict(mod_integrated, terms = c("folate_MOP0", "antibody_cont", "metal"))

# 创建基础图形
p_manual <- ggplot() +
  # 添加置信区间
  geom_ribbon(data = pred_data, 
              aes(x = x, ymin = conf.low, ymax = conf.high, group = group, fill = group),
              alpha = 0.2) +
  # 添加预测线
  geom_line(data = pred_data, 
            aes(x = x, y = predicted, color = group, group = group)) +
  # 添加数据点 - 只显示高抗体组
  geom_point(data = high_ab_data, 
             aes(x = folate_MOP0, y = cognition),
             color = "#FFA07A",
             alpha = 0.5,
             size = 1.5,
             position = position_jitter(width = 0.1, height = 0.1)) +
  # 分面
  facet_wrap(~ facet, nrow = 1) +
  # 颜色和填充比例
  scale_color_manual(values = c("#6BAED6", "#FFA07A"), name = "Folate Antibody") +
  scale_fill_manual(values = c("#6BAED6", "#FFA07A"), guide = "none") +
  # 标签和主题
  labs(
    title = "Interaction Effect : Intake of milk or yogurt x Folate Antibody x Folate",
    subtitle = plot_subtitle,
    x = "Folate",
    y = "Bayley Cognitive"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    strip.background = element_rect(fill = "gray90"),
    strip.text = element_text(face = "bold")
  )

# 显示图形
print(p_manual)














df_clean <- mydata_best2 %>%
  select(folate_MOP0, antibody_value,antibody_group, chsex_new, deltatime, 
         m24_bayley4, yzazt_DIEH1) %>%
  #drop_na() %>%
  rename(cognition = m24_bayley4,
         metal = yzazt_DIEH1) %>%
  mutate(
    antibody_cont = ifelse(antibody_group == "High", 1, 0),
    metal = factor(metal),
    antibody_group = factor(antibody_group)
    
  )
table(df_clean$metal)


df<-df_clean
colnames(df)[c(1,7)]<-c("folate_RBC","dairy_intake")
# 假设你的数据框名为 df
# 1. 建立线性模型，用乳制品预测抗体水平
model_antibody <- lm(antibody_value ~ dairy_intake, data = df,na.action=na.exclude)

# 2. 计算每个个体的残差
df$antibody_residual <- residuals(model_antibody)

# 3. 根据残差的中位数或三分位数进行分组（这里用中位数分成两组）
df$immune_response_type <- ifelse(df$antibody_residual > median(df$antibody_residual, na.rm = TRUE),
                                  "High-Responder", 
                                  "Low-Responder")
# 将分组变量转为因子，固定比较的顺序
df$immune_response_type <- factor(df$immune_response_type, levels = c("Low-Responder", "High-Responder"))
# 运行调节效应模型
mod <- lm(cognition ~ folate_RBC * immune_response_type + 
            chsex_new + deltatime, # 请替换或添加必要的协变量，如母亲年龄、孕周、儿童测试年龄等
          data = df)

# 查看模型摘要，重点关注交互项的显著性
summary(mod)

# 使用sjPlot包优雅地展示结果
library(sjPlot)
tab_model(mod, show.p = TRUE, show.stat = TRUE, show.se = TRUE)

# 使用interactions包进行简单斜率分析
library(interactions)
sim_slopes(mod, pred = folate_RBC, modx = immune_response_type, johnson_neyman = FALSE)
library(ggplot2)
library(ggeffects)

# 计算模型的预测值
predicted_data <- ggpredict(mod, terms = c("folate_RBC", "immune_response_type"))

# 绘制交互效应图
ggplot(predicted_data, aes(x = x, y = predicted, color = group)) +
  geom_line(linewidth = 1) +
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high, fill = group), alpha = 0.2) +
  labs(
    title = "Moderation Effect of Immune Response Type",
    subtitle = "Association between Maternal RBC Folate and Child Cognition",
    x = "Red Blood Cell Folate Level",
    y = "Predicted Cognitive Score",
    color = "Immune Response Type",
    fill = "Immune Response Type"
  ) +
  theme_minimal()





# 加载必要的包
library(interactions)
library(ggplot2)

# 初始化结果存储数据框
results_df <- data.frame(threshold = numeric(),
                         p_value = numeric(),
                         beta_interaction = numeric(),
                         stringsAsFactors = FALSE)

# 定义要测试的阈值范围（从10%到90%分位数）
threshold_range <- quantile(df$antibody_residual, probs = seq(0.1, 0.9, by = 0.05), na.rm = TRUE)

# 循环不同的阈值
for (threshold in threshold_range) {
  # 创建免疫应答类型分组
  df$immune_response_type_temp <- ifelse(df$antibody_residual > threshold,
                                         "High-Responder", 
                                         "Low-Responder")
  
  # 确保分组变量是因子类型
  df$immune_response_type_temp <- factor(df$immune_response_type_temp, 
                                         levels = c("Low-Responder", "High-Responder"))
  
  # 运行调节效应模型
  mod_temp <- lm(cognition ~ folate_RBC * immune_response_type_temp + 
                   chsex_new + deltatime, # 替换为您的协变量
                 data = df)
  
  # 提取交互项的p值和系数
  mod_summary <- summary(mod_temp)
  interaction_term <- "folate_RBC:immune_response_type_tempHigh-Responder"
  
  # 检查交互项是否存在（可能在完全共线性时不存在）
  if (interaction_term %in% rownames(mod_summary$coefficients)) {
    p_val <- mod_summary$coefficients[interaction_term, 4]
    beta_val <- mod_summary$coefficients[interaction_term, 1]
    
    # 存储结果
    results_df <- rbind(results_df, 
                        data.frame(threshold = threshold,
                                   p_value = p_val,
                                   beta_interaction = beta_val))
  }
}

# 找到最显著的阈值
min_p_idx <- which.min(results_df$p_value)
best_threshold <- results_df$threshold[min_p_idx]
best_p_value <- results_df$p_value[min_p_idx]
best_beta <- results_df$beta_interaction[min_p_idx]

# 输出最佳结果
cat(sprintf("最佳阈值: %.4f\n", best_threshold))
cat(sprintf("交互项p值: %.4f\n", best_p_value))
cat(sprintf("交互项系数: %.4f\n", best_beta))

# 使用最佳阈值创建最终分组
df$immune_response_type <- ifelse(df$antibody_residual > best_threshold,
                                  "High-Responder", 
                                  "Low-Responder")
df$immune_response_type <- factor(df$immune_response_type, 
                                  levels = c("Low-Responder", "High-Responder"))

# 绘制p值随阈值变化图
ggplot(results_df, aes(x = threshold, y = -log10(p_value))) +
  geom_line() +
  geom_point() +
  geom_vline(xintercept = best_threshold, linetype = "dashed", color = "red") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "blue") +
  annotate("text", x = best_threshold, y = max(-log10(results_df$p_value)), 
           label = sprintf("最佳阈值: %.3f\np = %.4f", best_threshold, best_p_value),
           hjust = -0.1) +
  labs(title = "不同阈值下交互项的显著性",
       x = "残差阈值",
       y = "-log10(p值)") +
  theme_minimal()

# 使用最佳阈值运行最终模型
final_mod <- lm(cognition ~ folate_RBC * immune_response_type + 
                  chsex_new + deltatime, # 替换为您的协变量
                data = df)

# 查看最终模型摘要
summary(final_mod)

# 绘制交互效应图
interact_plot(final_mod, 
              pred = folate_RBC, 
              modx = immune_response_type,
              interval = TRUE,
              x.label = "红细胞叶酸",
              y.label = "认知得分",
              legend.main = "免疫应答类型",
              colors = c("blue", "red")) +
  labs(title = sprintf("红细胞叶酸与认知的关系受免疫应答类型调节\n(阈值 = %.3f)", best_threshold)) +
  theme_minimal()




# 加载必要的包
library(ggplot2)
library(dplyr)
library(patchwork) # 用于组合多个图表

# 1. 首先使用40%分位数作为阈值创建免疫应答类型分组
threshold_40 <- quantile(df$antibody_residual, probs = 0.4, na.rm = TRUE)
df$immune_response_type <- ifelse(df$antibody_residual > threshold_40,
                                  "High-Responder", 
                                  "Low-Responder")
df$immune_response_type <- factor(df$immune_response_type, 
                                  levels = c("Low-Responder", "High-Responder"))

# 2. 创建乳制品摄入的标签变量（将数值转换为有意义的标签）
df$dairy_label <- factor(df$dairy_intake,
                         levels = c(0, 1, 2, 3, 4),
                         labels = c("Never", "<1 time/week", "1-3 times/week", "4-7 times/week", "≥2 times/day"))

# 3. 创建抗体水平的分类变量（基于原始值）
#df$antibody_group <- ifelse(df$antibody_value >= 163.9, "High", "Low")

# 4. 绘制四个相关图表

# 图1: 乳制品摄入 vs 抗体水平，按免疫应答类型着色
df1<-df[complete.cases(df$dairy_label),]
# 图1: 乳制品摄入与抗体水平关系
p1 <- ggplot(df1, aes(x = dairy_label, y = antibody_value, color = immune_response_type)) +
  geom_boxplot(alpha = 0.7) +
  #geom_jitter(width = 0.1, alpha = 0.5) +
  scale_color_manual(values = c("Low-Responder" = "blue", "High-Responder" = "red")) +
  labs(title = "Dairy Intake and Antibody Levels",
       x = "Dairy Intake Frequency",
       y = "Folate Antibody Levels",
       color = "Immune Response Type") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# 图2: 叶酸水平 vs 认知得分，按免疫应答类型着色
p2 <- ggplot(df1, aes(x = folate_RBC, y = cognition, color = immune_response_type)) +
  geom_point(alpha = 0.7) +
  geom_smooth(method = "lm", se = FALSE) +
  scale_color_manual(values = c("Low-Responder" = "blue", "High-Responder" = "red")) +
  labs(title = "Folate Levels and Cognitive Scores",
       x = "Red Blood Cell Folate Levels",
       y = "Cognitive Scores",
       color = "Immune Response Type") +
  theme_minimal()

# 图3: 乳制品摄入 vs 认知得分，按免疫应答类型着色
p3 <- ggplot(df1, aes(x = dairy_label, y = cognition, fill = immune_response_type)) +
  geom_boxplot(alpha = 0.7) +
  scale_fill_manual(values = c("Low-Responder" = "blue", "High-Responder" = "red")) +
  labs(title = "Dairy Intake and Cognitive Scores",
       x = "Dairy Intake Frequency",
       y = "Cognitive Scores",
       fill = "Immune Response Type") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# 图4: 叶酸水平 vs 抗体水平，按免疫应答类型着色
p4 <- ggplot(df1, aes(x = folate_RBC, y = antibody_value, color = immune_response_type)) +
  geom_point(alpha = 0.7) +
  geom_smooth(method = "lm", se = FALSE) +
  scale_color_manual(values = c("Low-Responder" = "blue", "High-Responder" = "red")) +
  labs(title = "Folate Levels and Antibody Levels",
       x = "Red Blood Cell Folate Levels",
       y = "Folate Antibody Levels",
       color = "Immune Response Type") +
  theme_minimal()

# 组合所有图表
combined_plot <- (p1 + p2) / (p3 + p4) +
  plot_annotation(title = "Impact of Immune Response Type on Folate-Antibody-Dairy-Cognition Relationships",
                  subtitle = paste("Based on 40th Percentile Threshold (", round(threshold_40, 2), ") to Distinguish High/Low Responders", sep = ""),
                  theme = theme(plot.title = element_text(size = 16, face = "bold")))

# 显示组合图表
print(combined_plot)

# 5. 创建三维关系图（使用颜色和形状表示不同维度）
p_complex <- ggplot(df1, aes(x = folate_RBC, y = cognition)) +
  geom_point(aes(color = antibody_value, shape = immune_response_type, size = dairy_intake), alpha = 0.7) +
  scale_color_gradient(low = "blue", high = "red", name = "Antibody Levels") +
  scale_shape_manual(values = c(16, 17), name = "Immune Response Type") +
  scale_size_manual(values = c(2, 4, 6, 8, 10), name = "Dairy Intake", 
                        labels = c("Never", "<1 time/week", "1-3 times/week", "4-7 times/week", "≥2 times/day")) +
  labs(title = "Composite Impact of Folate-Antibody-Dairy on Cognition",
       x = "Red Blood Cell Folate Levels",
       y = "Cognitive Scores") +
  theme_minimal() +
  theme(legend.box = "vertical")

# 显示复合图表
print(p_complex)

# 6. 分面图表：按免疫应答类型和乳制品摄入分组展示叶酸与认知的关系
p_faceted <- ggplot(df1, aes(x = folate_RBC, y = cognition)) +
  geom_point(aes(color = antibody_value), alpha = 0.7) +
  geom_smooth(method = "lm", se = FALSE, color = "black") +
  scale_color_gradient(low = "blue", high = "red", name = "Antibody Levels") +
  facet_grid(immune_response_type ~ dairy_label) +
  labs(title = "Folate and Cognition Relationship: Grouped by Immune Response Type and Dairy Intake",
       x = "Red Blood Cell Folate Levels",
       y = "Cognitive Scores") +
  theme_minimal()

# 显示分面图表
print(p_faceted)

# 7. 统计分析：在不同免疫应答组中检验叶酸与认知的关系
# 低应答者组
low_responders <- df %>% filter(immune_response_type == "Low-Responder")
mod_low <- lm(cognition ~ folate_RBC + antibody_value + dairy_intake, data = low_responders)
summary(mod_low)

# 高应答者组
high_responders <- df %>% filter(immune_response_type == "High-Responder")
mod_high <- lm(cognition ~ folate_RBC + antibody_value + dairy_intake, data = high_responders)
summary(mod_high)

# 比较两组模型的系数
cat("低应答者组中叶酸对认知的影响:\n")
print(summary(mod_low)$coefficients["folate_RBC", ])

cat("\n高应答者组中叶酸对认知的影响:\n")
print(summary(mod_high)$coefficients["folate_RBC", ])



# 模型A: 检验乳制品 -> 抗体
model_A <- lm(antibody_value ~ as.numeric(dairy_intake) + chsex_new + deltatime, data = df) # 控制混淆因素
summary(model_A) # 查看dairy_intake的系数和显著性

# 模型B: 检验抗体 -> 乳制品 (这个模型在生物学上较难解释)
model_B <- lm(as.numeric(dairy_intake) ~ antibody_value + chsex_new + deltatime, data = df)
summary(model_B) # 查看antibody_value的系数和显著性

# 比较：如果模型A中dairy_intake显著而模型B中antibody_value不显著，
# 则更强地支持“乳制品摄入影响抗体”的方向。







metal<-read_excel("data/metal250901.xlsx")
metal$ID<-paste("31-",metal$ID,sep = "")
metal[,2:4]<-lapply(metal[,2:4],replace_outliers_with_NA)
mydata_best1<-cbind(mydata_best,metal[match(rownames(mydata_best),metal$ID),2:4])

library(interactions)
library(ggplot2)
library(patchwork)
library(dplyr)

# 数据准备
df_clean <- mydata_best1 %>%
  select(folate_MOP0, antibody_value,antibody_group, chsex_new, deltatime, 
         m24_bayley6, Pb,Cd,As) %>%
  #drop_na() %>%
  rename(cognition = m24_bayley6) %>%
  mutate(
    antibody_cont = ifelse(antibody_group == "High", 1, 0),
    antibody_group = factor(antibody_group)
  )



# ------------------------
# 环境设置与包安装
# ------------------------

# 安装必要的包（如果尚未安装）
install.packages("glmnet")
install.packages("bkmr")
install.packages("qgcomp")
install.packages("ggplot2")
install.packages("mgcv") # 用于分段回归或样条分析

# 加载包
library(glmnet)
library(bkmr)
library(qgcomp)
library(ggplot2)
library(mgcv)

# ------------------------
# 数据模拟（示例：请替换为你的实际数据）
# ------------------------

set.seed(123) # 为了可重复性
# 创建数据框
df <- df_clean
colnames(df) <- c("RBC_folate", "antibody", "antibody_group","chsex_new","deltatime","cognitive_score","Pb", "Cd", "As", "antibody_cont")

# ------------------------
# 第一步：单变量模型（Single-Metal Model）
# ------------------------

# 定义协变量矩阵
covariates <- c("chsex_new", "deltatime")

# 对每个重金属运行模型
metals <- c("Pb", "Cd", "As")
results_single <- list()

for (metal in metals) {
  formula <- as.formula(paste("cognitive_score ~ RBC_folate + antibody_cont +", 
                              metal, "+ RBC_folate:antibody_cont +", 
                              paste(covariates, collapse = " + ")))
  model <- lm(formula, data = df)
  results_single[[metal]] <- summary(model)
}

# 查看结果（重点关注交互项RBC_folate:antibody_group的系数和p值）
results_single$Cd

# ------------------------
# 第二步：混合效应模型（识别主导重金属）
# ------------------------

# 准备数据：排除缺失值，选择需要的变量
df_complete <- df[complete.cases(df[, c("cognitive_score", "Pb", "Cd", "As", covariates)]), ]

# 1. 弹性网络回归 (Elastic Net Regression)
X <- as.matrix(df_complete[, c("Pb", "Cd", "As")]) # 暴露矩阵
Y <- df_complete$cognitive_score # 结局变量
cov_df <- as.matrix(df_complete[, covariates]) # 协变量矩阵

# 将协变量纳入模型矩阵（不对协变量进行惩罚）
X_full <- cbind(X, cov_df)

# 运行弹性网络
set.seed(123)
cv_fit <- cv.glmnet(X_full, Y, alpha = 0.5) # alpha=0.5是弹性网络混合参数
plot(cv_fit)

# 查看被选择的变量（系数非零的变量）
coef(cv_fit, s = "lambda.min")
# 2. 贝叶斯核机器回归 (BKMR) - 修正版本
# 注意：BKMR运行较慢，迭代次数减少为1000次用于演示
# 启用变量选择功能 (varsel = TRUE)
set.seed(123)
fit_bkmr <- kmbayes(y = Y, Z = X, X = cov_df, iter = 1000, 
                    varsel = TRUE,  # 启用变量选择
                    verbose = TRUE) # 显示进度

# 计算后验包含概率（PIP）
pip <- ExtractPIPs(fit_bkmr)
print(pip)

# 可视化PIP结果
if(nrow(pip) > 0) {
  ggplot(pip, aes(x = reorder(variable, PIP), y = PIP)) +
    geom_bar(stat = "identity") +
    coord_flip() +
    labs(x = "Metal", y = "Posterior Inclusion Probability (PIP)",
         title = "Variable Importance in BKMR Model") +
    theme_minimal()
} else {
  message("No variables were selected in the BKMR model.")
}

# 绘制暴露-反应曲线
# 固定其他金属为其中位数，查看单个金属的影响
pred.resp.univar <- PredictorResponseUnivar(fit = fit_bkmr)
ggplot(pred.resp.univar, aes(x = z, y = est)) +
  geom_line() +
  facet_wrap(~ variable) +
  labs(x = "Exposure", y = "h(z)") +
  theme_bw()

# 绘制双变量暴露-反应曲面（可选，计算量较大）
# pred.resp.bivar <- PredictorResponseBivar(fit = fit_bkmr, min.plot.dist = 1)
# ggplot(pred.resp.bivar, aes(x = z1, y = z2, fill = est)) +
#   geom_tile() +
#   facet_grid(variable2 ~ variable1) +
#   scale_fill_gradientn(colors = terrain.colors(10)) +
#   theme_bw()

# 3. 分位数g计算 (qgcomp)
# 1. 使用贝叶斯qgcomp作为主要分析
set.seed(123)
fit_qgcomp <- qgcomp.boot(
  cognitive_score ~ Pb + Cd + As + chsex_new + deltatime,
  data = df_complete, 
  q = 4,
  bayes = TRUE,
  B = 1000,  # 增加Bootstrap次数以获得更稳定结果
  seed = 123
)

# 2. 查看结果
summary(fit_qgcomp)

# 3. 可视化
# 整体混合物效应
plot(fit_qgcomp)

# 各成分的权重（贡献度）
library(ggplot2)
weights_df <- data.frame(
  metal = names(fit_qgcomp$weights),
  weight = fit_qgcomp$weights
)

ggplot(weights_df, aes(x = reorder(metal, weight), y = weight)) +
  geom_bar(stat = "identity") +
  coord_flip() +
  labs(x = "Metal", y = "Weight in Mixture", 
       title = "Contribution of Each Metal to Overall Mixture Effect") +
  theme_minimal()

# 4. 敏感性分析：尝试不同的分位数数量
fit_qgcomp_q5 <- qgcomp.boot(
  cognitive_score ~ Pb + Cd + As + chsex_new + deltatime,
  data = df_complete, 
  q = 5,
  bayes = TRUE,
  B = 500,
  seed = 123
)

# 比较不同分位数设置的结果是否一致
cat("Q=4 result:", fit_qgcomp$psi, "\n")
cat("Q=5 result:", fit_qgcomp_q5$psi, "\n")

# ------------------------
# 第三步：效应修饰作用分析（假设Cd是主导重金属）
# ------------------------

# 1. 构建三阶交互项模型
model_3way <- lm(cognitive_score ~ RBC_folate * antibody * Cd +  chsex_new + deltatime, 
                 data = df)
summary(model_3way) # 查看三阶交互项RBC_folate:antibody:Cd的显著性:RBC_folate:antibody:Cd -4.424e-04  1.877e-04  -2.357  0.01876 *

# 2. 按Cd中位数分层分析
median_Cd <- median(df$Cd, na.rm = TRUE)
df$Cd_group <- ifelse(df$Cd > median_Cd, "High Cd", "Low Cd")

# 在高/低Cd组中分别运行模型
model_low <- lm(cognitive_score ~ RBC_folate * antibody +chsex_new + deltatime, 
                data = df[df$Cd_group == "Low Cd", ])
model_high <- lm(cognitive_score ~ RBC_folate * antibody + chsex_new + deltatime, 
                 data = df[df$Cd_group == "High Cd", ])

summary(model_low)
summary(model_high)

# 3. 可视化分层效应
# 创建预测数据框
pred_data <- expand.grid(
  RBC_folate = mean(df$RBC_folate),
  antibody = seq(min(df$antibody), max(df$antibody), length.out = 100),
  Cd_group = c("Low Cd", "High Cd"),
  chsex_new = mean(df$chsex_new,na.rm=T),
  deltatime = mean(df$deltatime,na.rm=T)
)

# 添加预测值
pred_data$pred_low <- predict(model_low, newdata = pred_data[pred_data$Cd_group == "Low Cd", ])
pred_data$pred_high <- predict(model_high, newdata = pred_data[pred_data$Cd_group == "High Cd", ])

# 绘制图形
ggplot(pred_data, aes(x = antibody, color = Cd_group)) +
  geom_line(aes(y = pred_low), data = pred_data[pred_data$Cd_group == "Low Cd", ]) +
  geom_line(aes(y = pred_high), data = pred_data[pred_data$Cd_group == "High Cd", ]) +
  labs(x = "Antibody Level", y = "Predicted Cognitive Score", 
       color = "Cadmium Group") +
  theme_minimal()

# 4. 阈值迁移分析（使用分段回归）
# 在高Cd组中寻找抗体阈值的拐点
df_high_Cd <- df[df$Cd_group == "High Cd", ]

# 使用分段回归寻找最优拐点
# 这里使用简单的两段分段回归
library(segmented)
segmented_model <- segmented(
  lm(cognitive_score ~ antibody + chsex_new + deltatime, data = df_high_Cd),
  seg.Z = ~antibody,
  psi = 170 # 初始猜测值
)

summary(segmented_model)
plot(segmented_model)

# 获取估计的拐点
threshold_high_Cd <- segmented_model$psi[2]

# 在低Cd组中做同样的分析
df_low_Cd <- df[df$Cd_group == "Low Cd", ]
segmented_model_low <- segmented(
  lm(cognitive_score ~ antibody + chsex_new + deltatime, data = df_low_Cd),
  seg.Z = ~antibody,
  psi = 170
)
threshold_low_Cd <- segmented_model_low$psi[2]

# 输出结果
cat("Estimated threshold in High Cd group:", threshold_high_Cd, "\n")
cat("Estimated threshold in Low Cd group:", threshold_low_Cd, "\n")
